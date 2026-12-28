"""Gulen et al. 2023, DOI 10.1038/s41586-023-06373-1.
Run: python late_panels.py SOURCE_DIRECTORY [article.pdf]
Use original PMC names 41586_2023_6373_MOESM{11,12,18,19,20,21}_ESM.xlsx.
Source base: https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/
Requires openpyxl, NumPy, SciPy >=1.11. Optional PyMuPDF for the uploaded PDF.
The output compares printed results with alternative tests of the same observations.
"""
from pathlib import Path
from itertools import combinations
from math import comb
import sys
import numpy as np
from openpyxl import load_workbook
from scipy import stats

root = Path(sys.argv[1])
books = {i: load_workbook(root / f"41586_2023_6373_MOESM{i}_ESM.xlsx", data_only=True)
         for i in (11, 12, 18, 19, 20, 21)}


def sheet(panel):
    n = {"3": 11, "4": 12, "6": 18, "7": 19, "8": 20, "10": 21}[panel[:-1]]
    return books[n][("Ext. " if n >= 18 else "") + "Fig. " + panel]


def data(panel, cells):
    return np.array([[np.nan if c.value in (None, "n.a.", "outlier") else float(c.value)
                      for c in row] for row in sheet(panel)[cells]])


def finite(row):
    return row[np.isfinite(row)]


def permutation(a, b):
    """Two-sided absolute mean difference, each permutation preserves whole mice."""
    x = np.r_[a, b]
    count = 0
    for indices in combinations(range(len(x)), len(a)):
        subtotal = x[list(indices)].sum()
        delta = subtotal / len(a) - (x.sum() - subtotal) / len(b)
        count += abs(delta) >= abs(a.mean() - b.mean()) - 1e-9
    return count, comb(len(x), len(a))


def maze(name, x, y):
    """Rows are mice. Columns are days. Study contrast is first minus second."""
    days = x.shape[1]
    assert days == y.shape[1] and np.isfinite(np.vstack((x, y))).all()
    # Separate two-group ordinary two-way ANOVAs with day and interaction.
    df = (len(x) + len(y) - 2) * days
    mse = sum(((a - a.mean(axis=0))**2).sum() for a in (x, y)) / df
    difference = x.mean() - y.mean()
    f = difference**2 * days / (mse * (1 / len(x) + 1 / len(y)))
    ordinary = stats.f.sf(f, 1, df)
    a, b = x.mean(axis=1), y.mean(axis=1)
    # Between-mouse group test for equally weighted days, complete trajectories.
    pooled = stats.ttest_ind(a, b)
    ci = pooled.confidence_interval()
    welch = stats.ttest_ind(a, b, equal_var=False)
    count, total = permutation(a, b)
    print(name, "n", len(a), len(b), "means", round(a.mean(), 5), round(b.mean(), 5))
    print("day differences", np.round(x.mean(axis=0) - y.mean(axis=0), 5))
    print(f"ordinary ANOVA F(1,{df})={f:.7f} p={ordinary:.9g}")
    print(f"mouse mean difference={difference:.5f} pooled 95% CI [{ci.low:.5f}, {ci.high:.5f}]")
    print(f"pooled p={pooled.pvalue:.8f} Welch p={welch.pvalue:.8f} permutation {count}/{total}={count/total:.8f}")
    print("day 4 only (exploratory)", round(stats.ttest_ind(x[:, -1], y[:, -1]).pvalue, 7))


m = data("10e", "C9:X12").T
main = data("4h", "C9:S12").T
assert np.array_equal(m[:17], np.round(main, 4))
print("All 68 shared observations agree to ED10e precision (four decimals).")
wt, variant, treated = m[:6], m[6:17], m[17:]
maze("4h variant minus WT", main[6:], main[:6])
maze("ED10e variant minus WT", variant, wt)
maze("ED10e treated minus WT", treated, wt)
maze("ED10e treated minus untreated variant", treated, variant)
print("ED10e three-group Tukey, mouse means")
print(np.round(stats.tukey_hsd(*(z.mean(axis=1) for z in (wt, variant, treated))).pvalue, 7))

print("ED8j: published four mice vs sensitivity with #3 omitted, two-sided Tukey-Kramer")
for r in (*range(9, 15), *range(24, 28)):
    values = data("8j", f"C{r}:N{r}")[0]
    assert values[4] == values[6]  # G and I, labelled mutant mice #1 and #3
    p = [stats.tukey_hsd(values[:4], group, values[8:]).pvalue[1, 2]
         for group in (values[4:8], values[[4, 5, 7]])]
    print(r, sheet("8j")[f"B{r}"].value, values[4], np.round(p, 7))

print("ED10a: one-sided pooled t vs a one-sided test of the three within-mouse ratios")
a = data("10a", "D12:I20")
assert np.all(a[:, :3] == 1)
ratios = a[:, 3:]
# Same t statistic but the independent-arm test gives four, not two, residual df.
t = (ratios.mean(axis=1) - 1) / (ratios.std(axis=1, ddof=1) / np.sqrt(3))
for df in (4, 2):
    p = stats.t.sf(t, df)
    print("df", df, "n below .05", int((p < .05).sum()), "p", np.round(p, 7))

print("Two-sided pooled t, workbook order")
for panel, cells, split in (("3b", "C10:I20", 3), ("3f", "D12:K14", 4),
                            ("4d", "C9:M17", 5), ("4g", "C9:H13", 3), ("8i", "D10:K20", 4)):
    p = [stats.ttest_ind(finite(x[:split]), finite(x[split:])).pvalue
         for x in data(panel, cells)]
    print(panel, np.round(p, 7))

for panel, cells in (("3e", "C9:D21"), ("3g", "C7:D18"), ("4b", "C7:D11"),
                     ("4i", "C8:D12"), ("6c", "D9:E11"), ("8h", "D7:E11"), ("10b", "D10:E14")):
    a, b = map(finite, data(panel, cells).T)
    p = stats.ttest_ind(a, b).pvalue
    print(f"{panel} n={len(a)},{len(b)} means {a.mean():.5f}, {b.mean():.5f} p={p:.8g}")
print("3e and 3g use cells, with no cell-to-mouse assignment in the tables.")
print("3c Tukey", np.round(stats.tukey_hsd(*data("3c", "B7:E10").T).pvalue, 6))
for panel, cells, k in (("3d", "D10:M16", 5), ("6e", "C11:H17", 3)):
    z = data(panel, cells)
    assert np.all(z[:, :k] == 1)
    t = stats.ttest_1samp(z[:, k:], 1, axis=1).statistic
    for df in (2*k-2, k-1):
        print(panel, "df", df, "p", np.round(2*stats.t.sf(abs(t), df), 7))

print("Tukey-Kramer comparisons in panel order except ED10i (0-1,0-2,1-2)")
for panel, cells, transpose in (("4j", "C12:F17", True), ("4k", "C12:F14", True),
                                ("10h", "C10:I13", False), ("10i", "D13:F18", True)):
    z = data(panel, cells)
    groups = list(map(finite, z.T if transpose else z))
    matrix = stats.tukey_hsd(*groups).pvalue
    edges = [(0, 1), (0, 2), (1, 2)] if panel == "10i" else [(0, 1), (1, 2), (1, 3)]
    print(panel, "n", list(map(len, groups)), "p", [f"{matrix[i,j]:.8g}" for i,j in edges])

print("ED7d row 10", [sheet("7d")[cell].value for cell in ("C10", "G10", "K10")])
for panel, cells, k in (("7a", "H10:Q11", 5), ("7d", "G8:N15", 4), ("7f", "G8:N13", 4),
                        ("7j", "F12:K16", 3)):
    z = data(panel, cells)
    assert np.array_equal(np.isnan(z[:, :k]), np.isnan(z[:, k:]))
    p = [stats.ttest_1samp(np.log(finite(x[:k]) / finite(x[k:])), 0).pvalue for x in z]
    print(panel, "paired ratio p", np.round(p, 7))
    if panel == "7f":
        t = stats.ttest_1samp(z[:, k:], 1, axis=1).statistic
        print(panel, "pooled p", np.round(2*stats.t.sf(abs(t), 2*k-2), 7))

if len(sys.argv) > 2:
    import fitz
    with fitz.open(sys.argv[2]) as pdf:
        page = pdf[4]  # printed page 378
        labels = [(word[4], (word[1] + word[3]) / 2) for word in page.get_text("words")
                  if 238 < word[0] < 246 and 428 < word[1] < 482 and word[4].isdigit()]
        labels.sort(key=lambda x: -x[1])
        print("4i ticks, label and PDF y in points", labels)
        assert [x[0] for x in labels] == ["0", "10", "15", "20", "25"]
        bars = sorted((d["rect"].x0, d["rect"].y0) for d in page.get_drawings()
                      if 252 < d["rect"].x0 < 266 and 440 < d["rect"].y0 < 462
                      and d["rect"].height > 20 and d["items"][0][0] == "re")
        assert len(bars) == 2
        y10, y25 = labels[1][1], labels[4][1]
        print("4i means inferred from labels 10 through 25",
              [round(10 + 15*(y10-y)/(y10-y25), 2) for _, y in bars])
        print("4i source maximum", data("4i", "C8:D12").max())
