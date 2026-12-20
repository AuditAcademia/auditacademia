"""Check all 387 Pitt power estimates. Report spreadsheet rows, no patient identifiers."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog, minimize_scalar

from rules import ALPHA, RULES, evaluate, power, threshold

root = Path(sys.argv[1])
data = pd.read_excel(root / "pitt5.xlsx", sheet_name="a", header=1)
data["row"] = data.index + 3
data = data[data.TISSUE == "Tumor"]
groups = pd.read_excel(root / "pitt4.xlsx", sheet_name="a", header=1)
groups = groups.loc[groups.Race == "Nigerian", ["ID", "Subtype"]]
t = data.merge(groups, on="ID", validate="one_to_one")
assert len(t) == len(data) == len(groups) == 129
assert t.columns[45] == "Power detect somatic mutations"
assert t.columns[42:44].tolist() == ["Purity", "Ploidy"]
u, v = t.Purity.to_numpy(), t.Ploidy.to_numpy()
mu = t.MEAN_TARGET_COVERAGE.to_numpy()
n = np.rint(mu).astype(int)
bait = np.rint(t.MEAN_BAIT_COVERAGE).to_numpy(dtype=int)
print("Mean bait and target depths", t.MEAN_BAIT_COVERAGE.mean(), mu.mean())
g = t.Subtype.fillna("Unclassified")
breaks = [2, 10, 20, 30, 40, 50, 100]
coverage = t[["PCT_TARGET_BASES_" + str(d) + "X" for d in breaks]].to_numpy()
assert (np.diff(coverage, axis=1) <= 0).all()
ns = np.arange(2, 3001)
k, d = threshold(ns, True)
depths = np.arange(3002)
binstarts = np.array([0] + breaks)
tol = 1e-6


def ceiling(f, tails, mean):
    # Power at 0 and 1 read under randomized level-alpha testing. The last
    # point treats every depth >=3001 as 3001 with power 1, favoring detection.
    prob = np.r_[ALPHA, ALPHA * 3000 * f, power(ns, k, d, f, True), 1.0]

    def bound(lam):
        # For every n in a bin, p(n) <= lam*n + max_bin(p-lam*n).
        offsets = np.maximum.reduceat(prob - lam * depths, binstarts)
        delta = np.diff(offsets)
        return lam * (mean + tol) + offsets[0] + tails @ delta + tol * abs(delta).sum()

    res = minimize_scalar(
        bound, bounds=(0, 0.05), method="bounded", options={"xatol": 1e-12}
    )
    limit = min(bound(0), res.fun)
    # The optional LP independently maximizes over a superset of compatible depth profiles.
    if "--lp" in sys.argv:
        a = (depths[None, :] >= np.array(breaks)[:, None]).astype(float)
        lp = linprog(
            -prob,
            A_ub=np.vstack([a, -a, depths]),
            b_ub=np.r_[tails + tol, -tails + tol, mean + tol],
            A_eq=np.ones((1, len(depths))),
            b_eq=[1.0],
            method="highs",
        )
        assert lp.success and -lp.fun <= limit + 1e-7
        assert (-lp.fun > 0.8) == (limit > 0.8)
    return min(1, limit), min(1, bound(0))


rows = []
for j, ccf in enumerate([1, 0.5, 0.2]):
    y = t.iloc[:, 45 + j].to_numpy(dtype=float)
    f = ccf * u / (u * v + 2 * (1 - u))
    results = {r: evaluate(n, f, r) for r in RULES}
    diff = abs(results["original"] - y)
    assert max(diff) < 1e-12
    upper, free = zip(*(ceiling(z, w, m) for z, w, m in zip(f, coverage, mu)))
    block = pd.DataFrame(
        dict(
            cell=["AT AU AV".split()[j] + str(x) for x in t.row],
            subtype=g,
            ccf=ccf,
            published=y,
            **results,
            bait_original=evaluate(bait, f, "original"),
            upper=upper,
            bins_only=free,
        )
    )
    block["above_one"] = y > 1
    block["loss"] = (y > 0.8) & (results["fixed"] <= 0.8)
    print(
        ccf,
        "max absolute difference",
        max(diff),
        "above one",
        sum(y > 1),
        "above 1.000001",
        sum(y > 1.000001),
        "bait matches",
        sum(abs(block.bait_original - y) < 1e-12),
    )
    rows.append(block)
df = pd.concat(rows, ignore_index=True)
df.to_csv("pitt.csv", index=False, float_format="%.16g")
assert df.loc[df.loss, "cell"].tolist() == ["AU105", "AV75", "AV145"]
print(df.loc[df.loss].round(7).to_string(index=False))
out = []
for ccf in [1, 0.5, 0.2]:
    for label in ["All", "HER2+", "HR+/HER2-", "HR-/HER2-", "Unclassified"]:
        x = df.loc[(df.ccf == ccf) & ((label == "All") | (df.subtype == label))]
        out.append(
            [label, ccf, len(x)]
            + [
                sum(x[col] > 0.8)
                for col in [
                    "published",
                    "original",
                    "boundary",
                    "fixed",
                    "upper",
                    "bins_only",
                ]
            ]
        )
summary = pd.DataFrame(
    out,
    columns=[
        "group",
        "ccf",
        "total",
        "published",
        "original",
        "boundary",
        "fixed",
        "ceiling",
        "bins_only_ceiling",
    ],
)
print(summary.to_string(index=False))
summary.to_csv("strata.csv", index=False)
