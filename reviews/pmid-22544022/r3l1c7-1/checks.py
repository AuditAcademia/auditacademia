"""Other checks conditional on sample selection and analysis settings."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t

from power import SPEC, cutoff, limits, prob, read_samples, write

s1, out = map(Path, sys.argv[1:])
rows = read_samples(s1)
cases = [r for r in rows if r["purity"] != "NA"]
p, tau, f, r = np.array(
    [
        [
            float(rec[key])
            for key in ["purity", "ploidy", "Delta", "Cancer DNA fraction"]
        ]
        for rec in cases
    ]
).T
lo, hi, _, _ = limits(p, tau, f, r)
mid = 1 / (2 / p - 2 + tau)
results = []
for tag, q, a, rule in SPEC:
    k, d = cutoff(100, q, a)
    x = brentq(lambda v: prob(v, 100, k, d, rule) - 0.80, 0, 1)
    results.append(
        [tag, x, *[(v * 0.2 > x).sum() for v in [lo, mid, hi]], (mid < x).sum()]
    )
write(
    out / "subclonal.csv",
    "method required_f n_min n_point n_max point_cannot_reach_even_clonal",
    results,
)


# S7f. The conventional overall F test equals a two-sided test of slope.
def test(n, r2):
    return t.sf((r2 * (n - 2) / (1 - r2)) ** 0.5, n - 2) * 2


values = [[n, *[test(n, r2) for r2 in [0.235, 0.24, 0.245]]] for n in range(3, 215)]
ok = [n for n, upper, point, lower in values if lower < 2.75e-13 and upper >= 2.65e-13]
print("OLS if 214", values[-1], min(ok), max(ok))
write(out / "regression.csv", "sample_count p_at_0.235 p_at_0.24 p_at_0.245", values)
# Labels transcribed from the two panels of Fig 3. A blank means off panel.
labels = {
    "Medulloblastoma": (79, ""),
    "ALL": (191, 191),
    "TCGA - HGS-OvCa": (469, 469),
    "TCGA - GBM": (182, 182),
    "Colorectal Cancer": (104, 104),
    "HCC": (94, ""),
    "RCC": (84, 84),
    "Breast Cancer": (91, 91),
    "Esophageal adeno": (52, 52),
    "Lung adeno": (317, 317),
    "Cell lines": ("", 317),
    "Prostate Cancer": ("", 46),
}
groups = Counter(r["GROUP"] for r in rows)
called = Counter(
    r["GROUP"]
    for r in rows
    if r["call status"] in ("called", "high entropy", "high non-clonal")
)
numeric = Counter(r["GROUP"] for r in cases)
assert sum(called.values()) == 2419
print("median", np.median([called[g] / groups[g] for g in groups]))
write(
    out / "calls.csv",
    "group n broad_call numeric fig3b fig3c",
    [
        [g, groups[g], called[g], numeric[g], *labels.get(g, ("", ""))]
        for g in sorted(groups)
    ],
)
