"""Exploratory trajectory checks for Gulen et al. ED10e. Supply the source data directory."""
from pathlib import Path
from itertools import combinations
from math import comb
import sys
import numpy as np
from openpyxl import load_workbook
from scipy.stats import ttest_ind

f = Path(sys.argv[1]) / '41586_2023_6373_MOESM21_ESM.xlsx'
s = load_workbook(f, data_only=True)['Ext. Fig. 10e']
z = np.array([[c.value for c in row] for row in s['C9:X12']], float).T
wt, variant, treated = z[:6], z[6:17], z[17:]


def statistic_permutation(x, y):
    """Sum of squared group differences across days, raw and mouse-centered."""
    pool = np.vstack([x, y])
    total = pool.sum(axis=0)
    p, q = len(x), len(y)
    d = []
    for ix in combinations(range(len(pool)), p):
        group = pool[list(ix)].sum(axis=0)
        d.append(group / p - (total - group) / q)
    d = np.array(d)
    assert len(d) == comb(len(pool), p)
    for name, diff in [('raw', d), ('centered', d - d.mean(axis=1, keepdims=True))]:
        values = (diff ** 2).sum(axis=1)
        count = int((values >= values[0] - 1e-8).sum())
        print(name, count, len(values), count / len(values))


for label, a, b in [('treated vs variant', treated, variant), ('variant vs WT', variant, wt)]:
    print(label)
    statistic_permutation(a, b)
    p = [ttest_ind(np.delete(x.mean(axis=1), i), y.mean(axis=1)).pvalue
         for x, y in [(a, b), (b, a)] for i in range(len(x))]
    print('Pooled p range omitting one mouse at a time', min(p), max(p))
    print('Individual days, exploratory Welch p', ttest_ind(a, b, axis=0, equal_var=False).pvalue)
