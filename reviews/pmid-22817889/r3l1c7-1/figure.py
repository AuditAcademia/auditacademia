"""Read both panels of Figure 7 from the vector artwork, then test an overlap explanation."""

import csv
import sys
from collections import Counter
from pathlib import Path

import pymupdf

from audit import inputs, save

doc = pymupdf.open(
    inputs(
        sys.argv[1], "6c26c5f28b08a79ea911c4b127688702e4c68d1a4bbaf5331489b47ae2997729"
    )
)
maf = inputs(
    sys.argv[2], "8de11e3573dda36db0c97d435e33d2aa773a536e6dc75091b9e587036a8e7841"
)
out = Path(sys.argv[3])
page = doc[9]
# Labels sit just left of each bar. Each row has five contiguous paths in legend order.
bars = [{}, {}]
for panel, (left, right) in enumerate(((53, 85), (200, 232))):
    labels = [
        w
        for w in page.get_text("words")
        if left < w[0] < right and 122 < w[1] < 265 and w[2] < right + 7
    ]
    assert len(labels) == 22
    for x, y, xx, yy, name, *_ in labels:
        paths = [
            d
            for d in page.get_drawings()
            if d["fill"]
            and abs(d["rect"].height - 6.49) < 0.02
            and abs(d["rect"].y0 - y) < 2
            and (d["rect"].x0 > 210) == bool(panel)
        ]
        assert len(paths) == 5 and len({p["fill"] for p in paths}) == 5
        assert all(
            abs(p["rect"].x1 - q["rect"].x0) < 0.01 for p, q in zip(paths, paths[1:])
        )
        bars[panel][name] = [p["rect"].width for p in paths]
a, b = bars
assert len(a) == 22 and a.keys() == b.keys()
unit = sum(a["BRAF"]) / 80  # independently counted in match.py
rows = []
max_err = diff = 0
for gene, segments in a.items():
    counts = [round(w / unit) for w in segments]
    max_err = max([max_err] + [abs(w / unit - z) for w, z in zip(segments, counts)])
    diff = max(
        [diff]
        + [
            100 * abs(z / sum(counts) - w / sum(b[gene]))
            for z, w in zip(counts, b[gene])
        ]
    )
    rows.append([gene, *counts, sum(counts)])
assert max_err < 0.004 and diff < 0.009
save(out, "bars", "label CT GT partial_C partial_G other total", rows)
print("max deviations (events, percentage points)", max_err, diff)
summaries = []
for exclude in [set(), {"BRAF", "NRAS"}]:
    totals = [sum(v) for v in zip(*(r[1:] for r in rows if r[0] not in exclude))]
    print("excluding", sorted(exclude), totals)
    summaries.append(totals)
print("text fraction", 103 / 150 * 100)
txs = ["uc003zpk.2", "uc003zpl.2"]
effects = {
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Nonsense_Mutation",
    "Missense_Mutation",
    "Splice_Site",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Nonstop_Mutation",
    "Translation_Start_Site",
}
overlap = []
with maf.open(encoding="utf-8") as f:
    for i, r in enumerate(csv.reader(f, delimiter="\t"), 1):
        if i < 3 or r[0] != "CDKN2A":
            continue
        tx = {r[17]: r[6]}
        for item in r[24].split("|"):
            if item.startswith("CDKN2A_"):
                _, name, consequence = item.split("_", 2)
                tx[name] = consequence.split("_p.")[0]
        flags = [int(tx.get(t) in effects) for t in txs]
        if any(flags):
            pair = r[8] + r[10]
            color = (
                "CT"
                if pair in ["CT", "GA"]
                else "GT"
                if pair in ["GT", "CA"]
                else "other"
            )
            overlap.append([i, r[7], *flags, color])
save(out, "overlap", "line type uc003zpk_nonsilent uc003zpl_nonsilent SNV_bin", overlap)
shared = Counter(row[-1] for row in overlap if row[2] and row[3])
print(
    "two transcripts",
    sum(r[2] for r in overlap),
    sum(r[3] for r in overlap),
    "both",
    shared,
)
print(
    "shared SNVs in first two bins",
    shared["CT"] + shared["GT"],
    "required reduction",
    sum(summaries[1][:2]) - 103,
)
