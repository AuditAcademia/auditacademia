"""Check every R test result after sandbox exit. No loading or execution of R."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

workspace, out = map(Path, sys.argv[1:])
labels = ["original", "boundary", "tail", "fixed"]
all_rows = []
for i, v in enumerate(labels):
    a = pd.read_csv(workspace / (v + ".out"), float_precision="round_trip")
    assert len(a) == 2649 and (a.version == v).all()
    fields = a[["panel", "depth", "purity", "f"]]
    if not i:
        joint = fields.copy()
        joint["absolute"] = a.absolute
    assert fields.equals(joint[fields.columns])
    assert (a.absolute == joint.absolute).all()
    joint[v + "_k"] = a.k
    joint[v] = a.power
# Direct binomial tail and mass at every integer threshold up to the chosen k.
n, f = joint.depth.to_numpy(), joint.f.to_numpy()
q = 0.001 / 3
A = 5e-7
for i, v in enumerate(labels):
    k = joint[v + "_k"].to_numpy()

    def null(m):
        return binom.pmf(m, n, q) if i < 2 else binom.sf(m - 1, n, q)

    assert np.all(null(k) < A) and np.all(null(k - 1) >= A)
    d = (A - null(k)) / (null(k - 1) - null(k))
    assert np.all((d >= 0) & (d <= 1))
    pred = binom.sf(k - 1, n, f) + d * binom.pmf(k - (i % 2), n, f)
    gap = np.abs(pred - joint[v]).max()
    print(v, gap)
    assert gap < 2e-12
delta = np.abs(joint.fixed - joint.absolute)
print("later reference max gap", delta.max())
assert delta.max() < 1e-8
docs = joint[joint.panel != "example"]
expect = pd.read_csv(out / "documentation.csv")
for _, r in expect.iterrows():
    m = docs[(docs.panel == r.panel) & (docs.purity == r.purity)]
    assert len(m) == r.n
    assert sum(m.original > 1 + 1e-10) == r.above_one
    assert sum((m.original > 0.8) != (m.fixed > 0.8)) == r.different_decisions
assert len(docs) == 2639
print("over 1", sum(docs.original > 1 + 1e-10), "fixed", sum(docs.fixed > 1 + 1e-10))
print("0.80 decisions", sum((docs.original > 0.8) != (docs.fixed > 0.8)))
for l in labels:
    w = docs[docs[l] > 1 + 1e-10]
    print(l, len(w), docs[l].max(), sum((docs[l] > 0.8) != (docs.original > 0.8)))
joint.to_csv(
    out / "sandbox.csv", index=False, lineterminator="\n", float_format="%.16g"
)
