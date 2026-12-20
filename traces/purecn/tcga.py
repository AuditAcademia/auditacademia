"""Apply the two changes to public TCGA inputs. Publish aggregate counts only."""

import gzip
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from rules import RULES, power, threshold

root = Path(sys.argv[1])
p = pd.read_csv(root / "pcas.json", sep="\t").dropna(subset=["purity", "ploidy"])
p = p[p["call status"] == "called"]
barcodes = p["sample"].tolist()
assert not p["sample"].str[:16].duplicated().any()
# Mastercalls contains a different coverage field. Always derive power independently.
u, v = p.purity.to_numpy(), p.ploidy.to_numpy()
f = u / (u * v + 2 * (1 - u))
assert np.all((0 < f) & (f < 1))
ix = {s[:16]: i for i, s in enumerate(p["sample"])}
depth = np.arange(2, 1001)
tab = {}
for name, (tail, boundary) in RULES.items():
    k, d = threshold(depth, tail)
    tab[name] = np.vstack(
        [power(depth, k, d, y[:, None], boundary) >= 0.8 for y in np.array_split(f, 8)]
    ).reshape(len(f), -1)
    assert tab[name][:, -1].all()
# Include each distinct (depth, fraction) pair that changes.
ii, jj = np.where(
    (tab["original"] != tab["fixed"]) | (tab["original"] != tab["boundary"])
)
pairs = pd.DataFrame(
    dict(label="grid", depth=depth[jj], f=f[ii], error=0.001)
).drop_duplicates()
pairs.to_csv("grid_checks.csv", index=False)
# Variants stand in only for observed depths, never for an exome of callable bases.
tested = Counter()
rows = 0
with gzip.open(root / "mc3.gz", "rb") as stream:
    hdr = next(l for l in stream if not l.startswith(b"#")).strip().split(b"\t")
    assert [hdr[j] for j in (9, 15, 39, 108)] == [
        b"Variant_Type",
        b"Tumor_Sample_Barcode",
        b"t_depth",
        b"FILTER",
    ]
    for l in stream:
        rows += 1
        cols = l.split(b"\t")
        if cols[9] != b"SNP" or cols[108] != b"PASS" or not cols[39].isdigit():
            continue
        n = int(cols[39])
        if n < 2 or n > 1000:
            continue
        barcode = cols[15].decode("ascii")
        if barcode[:16] in ix:
            i = ix[barcode[:16]]
            tested[(i, n, barcode == barcodes[i])] += 1

print("MC3 total", rows, "parameter rows", len(f))
i, n, exact, weight = np.asarray([(*key, ct) for key, ct in tested.items()]).T
masks = {"sample_and_vial": np.ones(len(i), bool), "exact_aliquot": exact == 1}
out = []
for label, mask in masks.items():
    for alternative in ("boundary", "fixed"):
        before = tab["original"][i, n - 2]
        after = tab[alternative][i, n - 2]
        group = {
            "all": mask,
            "old_pass": mask & before,
            "new_pass": mask & after,
            "lost": mask & before & ~after,
            "gained": mask & ~before & after,
        }
        for what, keep in group.items():
            out.append(
                [label, alternative, what, weight[keep].sum(), len(set(i[keep]))]
            )
for alternative in ("boundary", "fixed"):
    a, b = tab["original"], tab[alternative]
    for what, flag in [
        ("all", np.ones_like(a)),
        ("changed", a != b),
        ("lost", a & ~b),
        ("gained", b & ~a),
        ("old_pass", a),
        ("new_pass", b),
    ]:
        out.append(
            ["depth_grid", alternative, what, flag.sum(), flag.any(axis=1).sum()]
        )
    first = lambda x: depth[np.argmax(x, axis=1)]
    diff = first(b) - first(a)
    print(alternative, "first-depth differences", np.unique(diff, return_counts=True))
summary = pd.DataFrame(
    out, columns=["test", "alternative", "status", "records", "samples"]
)
print(summary.to_string(index=False))
summary.to_csv("tcga.csv", index=False)
