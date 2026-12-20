"""Prepare a minimal isolated rerun. Never execute R on the host."""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from rules import RULES, evaluate, threshold

folder = Path(sys.argv[1])
f = folder / "R" / "powerDetectSomatic.R"
s = f.read_bytes()
assert (
    hashlib.sha256(s).hexdigest()
    == "c8a3adca94d0d497fda32d05360b372a2256d497848e3e0c7819deec9c3c26f9"
)
dst = Path("proof")
dst.mkdir(exist_ok=False)
x = b"dbinom(m, size = coverage, prob = error / 3)"
y = b"pbinom(m - 1, size = coverage, prob = error / 3, lower.tail = FALSE)"
a = b".d(k) * dbinom(k, size"
b = b".d(k) * dbinom(k - 1, size"
assert s.count(x) == 2 and s.count(a) == 1
for n, code in [
    ("original", s),
    ("boundary", s.replace(a, b)),
    ("fixed", s.replace(a, b).replace(x, y)),
]:
    (dst / (n + ".R")).write_bytes(code)
(dst / "verify.R").write_bytes(Path("verify.R").read_bytes())

# Power adjustments can affect the low-frequency variant screen even when the read cutoff does not change.
nn = np.arange(2, 5001)
tests = {"depth": nn}
for rule in RULES:
    tests[rule] = np.clip(evaluate(nn, 0.0075, rule) * 0.5, 0.02, 0.2)
sweep = pd.DataFrame(tests)
diff = (sweep.original - sweep.fixed).abs() > 1e-10
print(sweep[diff].agg(["min", "max", "count"]))
print(sweep[(sweep.original >= 0.1) != (sweep.fixed >= 0.1)].round(5).head())
sweep[diff].to_csv("contamination.csv", index=False, float_format="%.10f")
# Reference table for the newer quality-by-depth branch. Only compare k, which the boundary edit cannot affect.
q, n = np.meshgrid(np.arange(24, 50), 2 ** np.arange(2, 14))
n, q = n.flatten(), q.flatten()
error = 10.0 ** (-q / 10)
k, _ = threshold(n, error=error)
h, _ = threshold(n, tail=True, error=error)
cut = pd.DataFrame(dict(effective_BQ=q, depth=n, original=k, fixed=h))
cut.to_csv("cutoffs.csv", index=False)
print(cut[k != h].to_string(index=False))
data = pd.read_csv("anchors.csv")
data["error"] = 0.001
cases = [
    data,
    pd.DataFrame(dict(label="screen", depth=nn[diff], f=0.0075, error=0.001)),
    pd.DataFrame(dict(label="filter", depth=n, f=0.01, error=error)),
    pd.read_csv("grid_checks.csv"),
]
df = pd.concat(cases, ignore_index=True)
for key, (tail, bd) in RULES.items():
    df[key] = evaluate(df.depth.to_numpy(), df.f.to_numpy(), key, df.error.to_numpy())
    df["k_" + key] = threshold(df.depth.to_numpy(), tail, df.error.to_numpy())[0]
print(df.groupby("label").size())
df.to_csv(dst / "input.csv", index=False)

import subprocess

historic = subprocess.check_output(
    [
        "git",
        "-C",
        sys.argv[2],
        "show",
        "87eda072881ded6b7ce272cf973f944ed84cd42e:R/powerDetectSomatic.R",
    ]
)
assert (
    hashlib.sha256(historic).hexdigest()
    == "ead7eb59fd7e11b2d7392f2e3586eefd2a3f1422745453e379b00824c544fc41"
)
oldnull = b"dbinom(m, size=coverage, prob=error/3)"
assert historic.count(oldnull) == 1 and historic.count(a) == 1
for label, data in [
    ("original", historic),
    ("boundary", historic.replace(a, b)),
    ("fixed", historic.replace(a, b).replace(oldnull, y)),
]:
    (dst / ("historic_" + label + ".R")).write_bytes(data)
# Re-run the historical calculation from unrounded workbook inputs directly, including its own round().
data = pd.read_excel(Path(sys.argv[3]) / "pitt5.xlsx", sheet_name="a", header=1)
data = data[data.TISSUE == "Tumor"]
checks = pd.read_csv("pitt.csv")
b = []
for j, c in enumerate([1, 0.5, 0.2]):
    block = checks.loc[checks.ccf == c].copy()
    block["reported"] = data.iloc[:, 45 + j].to_numpy(float)
    block["coverage"] = data.MEAN_TARGET_COVERAGE.to_numpy()
    block["purity"] = data.Purity.to_numpy()
    block["ploidy"] = data.Ploidy.to_numpy()
    b.append(block)
pd.concat(b).to_csv(dst / "table.csv", index=False)
