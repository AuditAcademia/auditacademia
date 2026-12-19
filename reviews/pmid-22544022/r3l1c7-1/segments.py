"""Reconcile the sample and segment tables. Do not infer a second fitted karyotype."""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from power import crossing, first, read_samples, write

s1, s2, out = map(Path, sys.argv[1:])
read_samples(s1)
assert (
    hashlib.sha256(s2.read_bytes()).hexdigest()
    == "226441823193a0e7e532bf6f6deb6f9fdef9eccc6ac7fdb3f1192b6b5ea772e7"
)
a, b = (pd.read_csv(f, sep="\t") for f in (s1, s2))
out.mkdir(exist_ok=True, parents=True)
a["line"] = a.index + 2
a["status"] = a["call status"]
a["numeric"] = a.purity.notna()
a["linked"] = a.ARRAY.isin(b.Sample)
a["doubled"] = a.sample_WGD.gt(0)
assert a.SAMPLE_NAME.is_unique and b.Sample.isin(a.ARRAY).all()
assert (a.numeric == a.sample_WGD.notna()).all()
assert len(b) == 219538
a.groupby(
    ["PLATFORM", "GROUP", "TUMOR_TYPE", "status", "numeric", "linked"], as_index=False
).agg(n=("line", "size"), doubled=("doubled", "sum")).to_csv(
    out / "flow.csv", index=False, lineterminator="\n"
)
x = a[a.numeric & a.linked].copy()
p = x[x.TUMOR_TYPE == "Primary"]
print(len(a), a.numeric.sum(), a.linked.sum(), len(x), len(p), x.doubled.sum())
print(p.groupby("status").doubled.agg(["size", "sum"]))
groups = []
for g, u in p.groupby("GROUP"):
    v = u[u.status == "called"]
    w = a[a.numeric & (a.TUMOR_TYPE == "Primary") & (a.GROUP == g)]
    groups.append(
        [
            g,
            len(u),
            u.doubled.sum(),
            len(v),
            v.doubled.sum(),
            len(w),
            w.doubled.sum(),
            (u.sample_WGD == 2).sum(),
        ]
    )
write(
    out / "groups.csv",
    "group n doubled called_n called_doubled all_numeric_primary_n all_numeric_primary_doubled at_least_two",
    groups,
)

b["E"] = b.expected_A1 + b.expected_A2
b["M"] = b.modal_A1 + b.modal_A2
b["odd"] = ((b.modal_A1 % 2 != 0) | (b.modal_A2 % 2 != 0)).astype(int)
for weight in ["W", "length"]:
    for val in ["E", "M"]:
        b[weight + val] = b[weight] * b[val]
s = b.groupby("Sample")
q = s[["W", "length", "WE", "WM", "lengthE", "lengthM", "odd"]].sum()
q["segments"] = s.size()
q["twice_WE"] = 2 * q.WE
for name in ["WE", "WM", "lengthE", "lengthM"]:
    q[name] = q[name] / q[name[:-1]]
x = x.join(q, on="ARRAY", validate="one_to_one")
x["gap"] = (x.ploidy - x.WE).abs()
print(len(q), x.segments.sum(), x.gap.median(), (x.gap < 0.05).sum())
print(
    x.loc[
        x.gap > 1,
        [
            "line",
            "GROUP",
            "ploidy",
            "WE",
            "WM",
            "lengthE",
            "lengthM",
            "twice_WE",
            "segments",
            "sample_WGD",
        ],
    ]
)
x[
    [
        "line",
        "segments",
        "ploidy",
        "W",
        "WE",
        "WM",
        "lengthE",
        "lengthM",
        "twice_WE",
        "gap",
        "odd",
        "sample_WGD",
    ]
].sort_values("line").to_csv(
    out / "reconcile.csv", index=False, float_format="%.10g", lineterminator="\n"
)
even = x[x.doubled & (x.odd == 0)]
assert list(even.SAMPLE_NAME) == ["MFH4"]


def signals(p, t, i, j, m):
    d = 2 * (1 - p) + p * t
    l = 2 * (1 - p) + p * (i + j)
    valid = l > 0
    return [
        p * t / d,
        l / d,
        2 * (1 - p + p * i) / d,
        2 * (1 - p + p * j) / d,
        ((1 - p + p * i)[valid] / l[valid]),
        (p * m)[valid] / l[valid],
    ]


def scale_test(z, c):
    p, t, i, j = z[["purity", "ploidy", "modal_A1", "modal_A2"]].to_numpy().T
    m = np.where(i + j > 0, 1 / c if c < 1 else 1, 0)
    p2 = p / (c + (1 - c) * p)
    old = signals(p, t, i, j, m)
    new = signals(p2, t * c, i * c, j * c, m * c)
    gaps = [float(np.abs(u - v).max()) for u, v in zip(old, new)]
    assert max(gaps) < 1e-12
    print("scale", len(z), c, gaps)
    return [len(z), c, *gaps]


z = b.merge(
    x[["ARRAY", "purity", "ploidy", "SAMPLE_NAME"]],
    left_on="Sample",
    right_on="ARRAY",
    validate="many_to_one",
)
u = z[z.SAMPLE_NAME == "MFH4"]
write(
    out / "scale.csv",
    "segments scale max_DNA_gap max_total_gap max_a_gap max_b_gap max_allele_gap max_mutant_gap",
    [scale_test(z, 2), scale_test(u, 0.5)],
)
i, j = np.sort(u[["modal_A1", "modal_A2"]].to_numpy(), axis=1).T
states, counts = np.unique(np.array([i, j]).T, axis=0, return_counts=True)
s7 = crossing(0.001 / 3, 5e-7, "boundary")
alt = crossing(0.001, 1e-7, "boundary")
p, t = even.iloc[0][["purity", "ploidy"]]
table = []
for c in [1, 0.5]:
    y = p / (c + (1 - c) * p)
    d = 2 * (1 - y) + y * t * c
    f = y / d
    for (i, j), n in zip(states, counts):
        a1, a2 = c * i, c * j
        h = 2 * (1 - y) + y * (a1 + a2)
        table.append(
            [
                c,
                n,
                y,
                t * c,
                y * t * c / d,
                a1,
                a2,
                h / d,
                (1 - y + y * a1) / h,
                2 * c * y / h if j else "",
                f,
                first(s7, f),
                first(alt, f),
            ]
        )
write(
    out / "mfh4.csv",
    "scale n purity ploidy cancer_DNA a b relative_total allele_share scaled_mutant_share new_single_copy_f depth_stated depth_alternative",
    table,
)
