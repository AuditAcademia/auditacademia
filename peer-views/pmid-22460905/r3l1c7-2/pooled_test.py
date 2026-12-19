"""Extra test (not in the report): does each printed S11 paclitaxel curve equal a single plate group's medians
or the median pooled across run days? Supplementary Methods p. 11 says, for activity area, 'the median of all
replicate activity values was used regardless of cell line run day'.
Usage: python pooled_test.py november.xls wells.txt
"""
import sys
from collections import defaultdict, Counter
from statistics import median
import xlrd

sh = xlrd.open_workbook(sys.argv[1]).sheet_by_name('Table S11')
s11 = {}
for r in range(3, sh.nrows):
    v = sh.row_values(r)
    if v[2] == 'Paclitaxel':
        s11[str(v[1])] = ([float(x) for x in str(v[4]).split(',')], [-float(x) for x in str(v[5]).split(',')], v[9])
obs = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
with open(sys.argv[2], encoding='utf-16') as f:
    f.readline()
    for line in f:
        p = line.rstrip('\r\n').split('\t')
        if p[9] == 'NVP-LEE850-NX-1' and p[6] == 'SA' and p[5] == 'OUTPUT' and p[0] in s11:
            grid = s11[p[0]][0]
            c = float(p[10])
            m = [d for d in grid if abs(c - d) / d <= 0.025]
            if m:
                obs[p[0]][p[2]][m[0]].append(-float(p[11]))
res = Counter()
kms = None
for n, groups in obs.items():
    grid, inh, ic = s11[n]
    comp = {g: d for g, d in groups.items() if all(x in d for x in grid)}
    if len(comp) < 2:
        continue
    single = any(all(abs(median(d[x]) - inh[i]) <= 0.5 for i, x in enumerate(grid)) for d in comp.values())
    pooled = all(abs(median([v for d in comp.values() for v in d[x]]) - inh[i]) <= 0.5 for i, x in enumerate(grid))
    res[(single, pooled)] += 1
    if n == 'KMS-11':
        kms = [round(median([v for d in comp.values() for v in d[x]]), 3) for x in grid]
print('lines with >=2 complete groups: (matches one group, matches pooled median) ->', dict(res))
print('KMS-11 pooled medians across both groups', kms, 'printed', s11['KMS-11'][1])
