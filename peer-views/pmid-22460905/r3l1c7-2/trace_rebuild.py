"""Independent rebuild of the 2015 consortium trace (nature15736 Supplementary Data 1 and 2).
Written without reading the report's scripts.
Usage: python trace_rebuild.py march.xls november.xls data1.xlsx data2.xlsx wells.txt
"""
import sys, math
from collections import defaultdict
from statistics import median
import xlrd, openpyxl
from scipy import stats
import numpy as np

mar_p, nov_p, d1_p, d2_p, wells_p = sys.argv[1:6]


def s11(path, nov):
    sh = xlrd.open_workbook(path).sheet_by_name('Table S11')
    out = {}
    for r in range(3, sh.nrows):
        v = sh.row_values(r)
        if not v[1]:
            continue
        out[(str(v[0]), v[2])] = dict(name=str(v[1]), doses=[float(x) for x in str(v[4]).split(',')],
                                      inh=[-float(x) for x in str(v[5]).split(',')],
                                      ic50=v[9] if nov else v[10], area=v[15] if nov else v[12])
    return out


mar = s11(mar_p, False)
nov = s11(nov_p, True)
flag_all = {(k[1], d['name']) for k, d in nov.items() if d['ic50'] == 8 and all(x >= 50 for x in d['inh'])}
flag_pac = {n for c, n in flag_all if c == 'Paclitaxel'}

ws = openpyxl.load_workbook(d1_p, read_only=True, data_only=True)['All_Drug_response_data']
rows = []
for i, r in enumerate(ws.iter_rows(values_only=True), 1):
    if i == 1:
        continue
    rows.append(dict(row=i, A=r[0], B=r[1], C=r[2], D=r[3], E=r[4], F=r[5], G=r[6], H=r[7], I=r[8]))
num = lambda x: isinstance(x, (int, float))
pac = [r for r in rows if r['B'] == 'Paclitaxel']
print('paclitaxel rows in Data 1', len(pac), 'with CCLE G', sum(num(r['G']) for r in pac))

# match D (CCLE id) to S11 CCLE id; fallback A when D missing
mism_g = mism_e = matched = 0
unmatched = []
for r in pac:
    if not num(r['G']):
        continue
    key = r['D'] if r['D'] not in (None, 'NA') else r['A']
    k = (key, 'Paclitaxel')
    if k not in mar:
        unmatched.append((r['row'], r['A'], r['D']))
        continue
    matched += 1
    r['name'] = mar[k]['name']
    mism_g += abs(r['G'] - math.log(mar[k]['ic50'])) > 1e-9
    mism_e += abs(r['E'] - mar[k]['area']) > 1e-9
print('matched', matched, 'G != ln(IC50) beyond 1e-9:', mism_g, 'E != March area beyond 1e-9:', mism_e,
      'unmatched', unmatched, 'fallback-to-A rows', [(r['row'], r['A']) for r in pac if r['D'] in (None, 'NA') and num(r['G'])])
car = [r for r in pac if r.get('name') in flag_pac]
print('flagged paclitaxel present', len(car), 'all ln(8)', all(abs(r['G'] - math.log(8)) < 1e-9 for r in car))
for nm in ['KMS-11', 'KMS-12-BM']:
    print(' ', nm, [(r['row'], r['H'], r['I']) for r in pac if r.get('name') == nm])
paired8 = [r for r in car if num(r['I'])]
print('flagged with GDSC value', len(paired8), [(r['name'], r['row'], round(r['H'], 3), round(r['I'], 3)) for r in paired8])
print('  all below 0 on I (1 uM, natural log)', all(r['I'] < 0 for r in paired8), 'on H', all(r['H'] < 0 for r in paired8))
# other flagged drugs in Data 1
for c, n in sorted(flag_all - {('Paclitaxel', x) for x in flag_pac}):
    hits = [(r['row'], r['B'], r['G']) for r in rows if r['B'] and r['B'].replace('-', '') == c.replace('-', '')
            and (r['D'] or '').split('_')[0] == n.replace('-', '').upper()]
    print('  other flagged', c, n, hits)

# 1 uM split, Data 1
G = [r for r in pac if num(r['G'])]
print('CCLE split from G<0:', sum(r['G'] < 0 for r in G), sum(r['G'] >= 0 for r in G))
print('  resistant that are flagged', sum(r['G'] >= 0 and r.get('name') in flag_pac for r in G))
print('  moving 35 below cutoff:', sum(r['G'] < 0 for r in G) + len(car), sum(r['G'] >= 0 for r in G) - len(car))
for col in 'HI':
    v = [r[col] for r in pac if num(r[col])]
    print('GDSC split from', col, sum(x < 0 for x in v), sum(x >= 0 for x in v))
ws2 = openpyxl.load_workbook(d2_p, read_only=True, data_only=True)['Cell line counts']
print('Data 2 row 79', [r for i, r in enumerate(ws2.iter_rows(values_only=True), 1) if i == 79][0][:9])

# wells: group status for the eight paired flagged lines
eight = {r['name'] for r in paired8}
grp = defaultdict(list)
with open(wells_p, encoding='utf-16') as f:
    f.readline()
    for line in f:
        p = line.rstrip('\r\n').split('\t')
        if p[9] == 'NVP-LEE850-NX-1' and p[6] == 'SA' and p[5] == 'OUTPUT' and p[0] in eight:
            grp[(p[0], p[2])].append((float(p[10]), -float(p[11])))
pk = {d['name']: d for k, d in nov.items() if k[1] == 'Paclitaxel'}
status = {}
for n in sorted(eight):
    grid = pk[n]['doses']
    gs = []
    for (c, g), obs in grp.items():
        if c != n:
            continue
        bd = defaultdict(list)
        for x, v in obs:
            m = [d for d in grid if abs(x - d) / d <= 0.025]
            if m:
                bd[m[0]].append(v)
        if all(d in bd for d in grid):
            med = [median(bd[d]) for d in grid]
            gs.append((g, all(v >= 50 for v in med), all(abs(a - b) <= 0.5 for a, b in zip(med, pk[n]['inh']))))
    status[n] = gs
    print('  groups', n, gs)
three = {n for n, gs in status.items() if gs and all(x[1] for x in gs)}
six = {n for n, gs in status.items() if any(x[2] for x in gs)}
print('every complete group reaches 50:', sorted(three), '| has a matching group:', sorted(six))


def scen(sub, first, gcol='I', drop=False):
    x, y = [], []
    for r in pac:
        if not (num(r['G']) and num(r[gcol])):
            continue
        if drop and r.get('name') in eight:
            continue
        g = math.log(first) if r.get('name') in sub else r['G']
        x.append(g); y.append(r[gcol])
    x, y = np.array(x), np.array(y)
    same = int(np.sum((x < 0) == (y < 0)))
    return len(x), round(stats.pearsonr(x, y)[0], 4), round(stats.spearmanr(x, y)[0], 4), same


for first in (0.0025, 0.00254261401):
    print('first dose used', first)
    print('  supplied      ', scen(set(), first))
    print('  exclude eight ', scen(set(), first, drop=True))
    print('  three         ', scen(three, first))
    print('  six           ', scen(six, first))
    print('  all eight     ', scen(eight, first))
    print('  H supplied    ', scen(set(), first, 'H'), ' H all eight', scen(eight, first, 'H'))
