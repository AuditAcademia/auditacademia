"""Gulen et al., Nature (2023) first two figures and related source checks.
Run python early.py DIRECTORY containing 41586_2023_6373_MOESM{9,10,15,16,17}_ESM.xlsx.
Public files: https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/
Dependencies: numpy, scipy (including tukey_hsd), openpyxl. No network needed.
"""
from itertools import combinations
from math import comb
from pathlib import Path
import sys

import numpy as np
import openpyxl
from scipy import stats


def workbook(i):
    name = f"41586_2023_6373_MOESM{i}_ESM.xlsx"
    return openpyxl.load_workbook(Path(sys.argv[1]) / name, data_only=True)


def block(sheet, span):
    return np.array([[c.value if isinstance(c.value, (int, float)) else np.nan
                      for c in row] for row in sheet[span]])


def report(label, x, y, *more):
    groups = [g[np.isfinite(g)] for g in (x, y, *more)]
    print(label, "counts", [len(g) for g in groups], "means", np.round([g.mean() for g in groups], 6))
    if more:
        print("Tukey, vehicle vs young and treated", stats.tukey_hsd(*groups).pvalue[1, [0, 2]])
    else:
        print("two-sided Student p", stats.ttest_ind(*groups).pvalue)


f1, f2, ed3, ed4, ed5 = [workbook(i) for i in (9, 10, 15, 16, 17)]
kidney, brain, related = [ed4['Ext. Fig. 4' + s] for s in 'agh']
k = block(kidney, "C14:N15")
b = block(brain, "C12:N13")
assert kidney['B12'].value == 'Cxcl9' and brain['B10'].value == related['C14'].value == 'Isg15'
assert kidney['F14'].value == 'outlier' and brain['F12'].value is None
print("ED4a/g equal numeric cells", (k == b).sum(), "of", np.isfinite(b).sum())
assert np.array_equal(k, b, equal_nan=True) and (k == b).sum() == 23
groups = [g[np.isfinite(g)] for g in b.reshape(6, 4)]
print("ED4g means in source order (young, vehicle, H-151) x 2 ages", [g.mean() for g in groups])
p = stats.tukey_hsd(*groups).pvalue
print("ED4a/g Tukey, all six groups in one family", p[[1, 1, 4, 4], [0, 2, 3, 5]])
h = block(related, 'D14:O14')[0]
rescaled = np.array([float(f"{v:.3g}") for v in h / h[:4].mean()])
print("ED4h rescaled to young mean, 3 significant digits", rescaled)
assert np.array_equal(rescaled, b[1])

# Figure 1. Ratio t test = test the paired log ratios against zero.
a = block(f1['Fig. 1a'], 'O9:Z13')
print("1a paired log ratios", stats.ttest_1samp(np.log(a[:, 6:] / a[:, :6]), 0, axis=1).pvalue)
for letter, span, split in [('d', 'C11:R20', [4, 10]), ('e', 'C11:O20', [3, 7])]:
    rows = np.split(block(f1['Fig. 1' + letter], span), split, axis=1)
    print("1" + letter, "mean of aged reference", rows[1].mean(axis=1))
    print("1" + letter, "Tukey", [round(stats.tukey_hsd(*g).pvalue[1, 2], 7) for g in zip(*rows)])
for letter, span in [('f', 'E9:F15'), ('g', 'D11:E17'), ('h', 'C25:D35')]:
    report("1" + letter + " " + span, *block(f1['Fig. 1' + letter], span).T)

# Within each group, columns #1 through #11 identify mice across four days.
m = block(f1['Fig. 1h'], 'C14:X17').T.reshape(2, 11, 4)
grand = m.mean()
mouse = m.mean(axis=2)
group = mouse.mean(axis=1)
interaction = m.mean(axis=1) - group[:, None] - m.mean(axis=(0, 1)) + grand
ss_g = 44 * ((group - grand)**2).sum()
ss_int = 11 * (interaction**2).sum()
resid = m - m.mean(axis=1, keepdims=True)
ms_ordinary = (resid**2).sum() / 80
ms_rm = ((resid - resid.mean(axis=2, keepdims=True))**2).sum() / 60
print("1h ordinary between-group F(1,80), p", ss_g/ms_ordinary, stats.f.sf(ss_g/ms_ordinary, 1, 80))
print("1h interaction ordinary, repeated (uncorrected)",
      stats.f.sf(ss_int/3/ms_ordinary, 3, 80), stats.f.sf(ss_int/3/ms_rm, 3, 60))
test = stats.ttest_ind(*mouse)
print("1h four-day mouse means, difference, t(20), p, 95% CI",
      group, group[0]-group[1], test.statistic, test.pvalue, test.confidence_interval())
print("1h last minus first day sensitivity, p", stats.ttest_ind(*(m[:, :, -1]-m[:, :, 0])).pvalue)
# All label reassignments conditional on exchangeability. No inference about actual allocation.
values = mouse.ravel()
extreme = sum(abs(2 * sum(subset) - values.sum()) >= abs(group[0]-group[1])*11 - 1e-8
              for subset in combinations(values, 11))
print("1h exact two-sided absolute mean difference", extreme, comb(22,11), extreme/comb(22,11))

for name, span in [('a', 'C6:E13'), ('b', 'C6:E13'), ('c', 'C6:E13'), ('e', 'C7:D15')]:
    report("2" + name, *block(f2["Fig. 2" + name], span).T)

# ED3. Only complete pairs per endpoint. Scenario p values are illustrative,
# not valid inference about the missing records or a correction for selection.
for panel, spans in [('b', ['E8:G18', 'K8:M18', 'Q8:S13']),
                     ('c', ['C7:E12', 'I7:K12', 'O7:Q12', 'U7:W12']),
                     ('d', ['C9:E14', 'I9:K14', 'O9:Q14'])]:
    for span in spans:
        ref, h151, dq = block(ed3['Ext. Fig. 3' + panel], span).T
        for label, active in [('H-151', h151), ('D+Q', dq)]:
            lr = np.log(active/ref)
            lr = lr[np.isfinite(lr)]
            print("ED3" + panel, span, label, "lower, n, geometric ratio, p",
                  int((lr < 0).sum()), len(lr), np.exp(lr.mean()), stats.ttest_1samp(lr, 0).pvalue)
            if len(lr) == 11 and label == 'H-151':
                for ratio in [1, 1.1]:
                    scenario = np.append(lr, np.full(7, np.log(ratio)))
                    print(" plus seven hypothetical ratios of", ratio, "geometric ratio and p",
                          np.exp(scenario.mean()), stats.ttest_1samp(scenario, 0).pvalue)
                print(" missing-seven geometric ratio cancelling observed log-sum", np.exp(-lr.sum()/7))

for name, span in [('a', 'C7:E14'), ('b', 'D7:F17'), ('c', 'C8:D13'), ('d', 'C9:D14')]:
    report("ED5" + name, *block(ed5["Ext. Fig. 5" + name], span).T)
a, b = block(ed5['Ext. Fig. 5c'], 'C8:D13').T
print("ED5c omitting each WT in turn", [round(stats.ttest_ind(np.delete(a, i), b).pvalue, 7) for i in range(len(a))])
# Fast six-to-five decimal rounding screen for ED5b candidate subsets.
# Tukey-Kramer, 9 young, 10 vehicle, 10 treated, 3 groups, 26 residual df.
young, vehicle, treated = block(ed5['Ext. Fig. 5b'], 'D7:F17').T
young = young[:9]
bounds = stats.studentized_range.isf([.000045, .000035, .00015, .00005], 3, 26)
for i, j in np.ndindex(11, 11):
    v, t = np.delete(vehicle, i), np.delete(treated, j)
    var = sum(((g-g.mean())**2).sum() for g in [young, v, t]) / 26
    q1 = abs(v.mean() - young.mean()) / np.sqrt(var * (1/9 + 1/10)/2)
    q2 = abs(v.mean() - t.mean()) / np.sqrt(var / 10)
    if bounds[0] < q1 <= bounds[1] and bounds[2] < q2 <= bounds[3]:
        print("ED5b compatible omissions, not verified", f"E{i+7}", f"F{j+7}",
              stats.tukey_hsd(young, v, t).pvalue[1, [0,2]])
