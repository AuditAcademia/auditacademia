"""Numerical recheck of the public workbooks from the replication project. No macros are executed."""

import csv, math, hashlib, sys, json
from itertools import combinations
from pathlib import Path
import openpyxl as xl
from scipy.stats import ttest_ind, mannwhitneyu
from statistics import mean, stdev, pstdev

data, out = map(Path, sys.argv[1:3])
out.mkdir(exist_ok=True, parents=True)


def read(file, sheet, formulas=False):
    return xl.load_workbook(data / file, read_only=True, data_only=not formulas)[sheet]


def group(x, y):
    a = ttest_ind(x, y)
    b = ttest_ind(x, y, equal_var=False)
    d = (mean(x) - mean(y)) / math.sqrt((stdev(x) ** 2 + stdev(y) ** 2) / 2)
    pool = x + y
    n = len(x)
    delta = mean(x) - mean(y)
    extreme = sum(
        abs(2 * sum(q) - sum(pool)) >= abs(sum(x) - sum(y))
        for q in combinations(pool, n)
    )
    nperm = math.comb(2 * n, n)
    p = mannwhitneyu(x, y, alternative="two-sided", method="exact").pvalue
    ci = a.confidence_interval()
    return dict(
        N=n,
        difference=delta,
        ratio=mean(x) / mean(y),
        means=[mean(x), mean(y)],
        sample_SD=[stdev(x), stdev(y)],
        population_SD=[pstdev(x), pstdev(y)],
        d=d,
        t=float(a.statistic),
        df=int(a.df),
        p=float(a.pvalue),
        CI95=[float(ci.low), float(ci.high)],
        welch_p=float(b.pvalue),
        orderings=nperm,
        as_extreme=extreme,
        p_permutation=extreme / nperm,
        exact_MWU=float(p),
    )


p = read("power.xlsx", "Protocol 3")
original = group([p[k].value for k in ["B6", "C6"]], [p[k].value for k in ["B5", "C5"]])
s = read("counts.xlsx", "Sheet3")
rep = group(
    [s["C" + str(i)].value for i in (6, 7, 8)],
    [s["D" + str(i)].value for i in (6, 7, 8)],
)
q = read("counts.xlsx", "Sheet3", True)
assert all(q[z + "10"].value.startswith("=STDEVP(") for z in "CD")
assert all(
    math.isclose(s[z + "10"].value, r) for z, r in zip("CD", rep["population_SD"])
)
assert (
    round(rep["t"], 2) == 5.29
    and round(rep["p"], 4) == 0.0061
    and rep["exact_MWU"] == 0.1
)
meta = list(csv.DictReader((data / "meta.csv").read_text("utf8").splitlines()))
assert math.isclose(rep["d"], float(meta[1]["Effect.size"]), abs_tol=1e-10)
r = dict(
    input_sha256={
        k: hashlib.sha256((data / k).read_bytes()).hexdigest()
        for k in ["power.xlsx", "counts.xlsx", "meta.csv", "service.pdf"]
    },
    unpaired_original=original,
    unpaired_replication=rep,
    normal_parent_WMW_power=p["G30"].value,
    group_sizes=[p["G31"].value, p["G32"].value],
    rank_limit=2 / math.comb(6, 3),
    stored_SD_formula="STDEVP",
    replication_d_from_meta=float(meta[1]["Effect.size"]),
)
(out / "colony_check.json").write_text(
    json.dumps(r, sort_keys=True, indent=2) + "\n", encoding="utf8", newline="\n"
)
