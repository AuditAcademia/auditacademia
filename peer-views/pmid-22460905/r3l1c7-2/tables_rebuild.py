"""Independent rebuild of S1, S3-S5, S7 and activity-area claims (r3l1c7-2 checks 6.1, 6.7, 6.8, 7.3, 7.6, 7.9, 9.18, 9.35)
plus the Pearson-threshold arithmetic for 6.3. Written without reading the report's scripts.
Usage: python tables_rebuild.py november.xls
"""
import sys, math
from collections import Counter, defaultdict
from statistics import median
import xlrd
from scipy import stats

b = xlrd.open_workbook(sys.argv[1])
s1 = b.sheet_by_name('Table S1')
S1 = [dict(row=r + 1, ccle=v[0], name=str(v[1]), site=v[4], ttype=v[7], blood=v[8], note=v[9], flag=v[15] == 1.0)
      for r, v in ((r, s1.row_values(r)) for r in range(3, s1.nrows))]
print('S1 lines', len(S1), 'distinct names', len({x['name'] for x in S1}), 'profiling flags', sum(x['flag'] for x in S1))
fl = [x for x in S1 if x['flag']]
notes = Counter(x['note'] for x in fl if x['note'].strip())
shared = {n: c for n, c in notes.items() if c > 1}
print('flagged entries sharing a nonempty note', sum(shared.values()), 'in groups', len(shared))
for r in (100, 120, 263):
    x = [y for y in S1 if y['row'] == r][0]
    print('  row', r, x['ccle'], x['ttype'], x['flag'], '|', x['note'])

s11 = b.sheet_by_name('Table S11')
R = []
for r in range(3, s11.nrows):
    v = s11.row_values(r)
    if v[1]:
        R.append(dict(ccle=v[0], name=str(v[1]), cpd=v[2], ic50=v[9], an=v[11], ar=v[15],
                      inh=[-float(x) for x in str(v[5]).split(',')], doses=[float(x) for x in str(v[4]).split(',')]))
names11 = {x['name'] for x in R}
byname = defaultdict(list)
for x in S1:
    byname[x['name']].append(x)
common = names11 & set(byname)
print('S11 primary names', len(names11), 'in common with S1 by primary name', len(common),
      'common with S1 flags', len(names11 & {x['name'] for x in fl}))
ccle11 = {x['ccle'] for x in R}
print('S11 CCLE ids absent from S1', sorted(ccle11 - {x['ccle'] for x in S1}))

# Activity-area contrasts restricted to S1 profiling flags, joined on primary name
flagname = {x['name']: x for x in fl}


def pairprob(a, b):
    w = sum((x > y) + 0.5 * (x == y) for x in a for y in b)
    return w / (len(a) * len(b))


drugs = sorted({x['cpd'] for x in R})
for key in ('an', 'ar'):
    mm, bs = {}, {}
    for d in drugs:
        rr = [x for x in R if x['cpd'] == d and x['name'] in flagname]
        my = [x[key] for x in rr if flagname[x['name']]['ttype'] == 'multiple_myeloma']
        ob = [x[key] for x in rr if flagname[x['name']]['blood'] == 'haematopoietic' and flagname[x['name']]['ttype'] != 'multiple_myeloma']
        bl = [x[key] for x in rr if flagname[x['name']]['blood'] == 'haematopoietic']
        so = [x[key] for x in rr if flagname[x['name']]['blood'] == 'solid']
        mm[d] = pairprob(my, ob) if my and ob else float('nan')
        bs[d] = pairprob(bl, so)
    rk = sorted(drugs, key=lambda d: -mm[d])
    rb = sorted(drugs, key=lambda d: -bs[d])
    print(key, 'AEW541 myeloma>other blood %.4f rank %d' % (mm['AEW541'], rk.index('AEW541') + 1),
          '| panobinostat blood>solid %.4f rank %d top3 %s' % (bs['Panobinostat'], rb.index('Panobinostat') + 1,
                                                              [(d, round(bs[d], 4)) for d in rb[:3]]))

# Paclitaxel blood vs solid, lower IC50 = more sensitive
pac = [x for x in R if x['cpd'] == 'Paclitaxel' and x['name'] in flagname]
flagged = {x['name'] for x in R if x['cpd'] == 'Paclitaxel' and x['ic50'] == 8 and all(v >= 50 for v in x['inh'])}
print('S1-flagged lines with paclitaxel', len(pac))
for lab, sel, sub in [('as printed', pac, False), ('omit flagged', [x for x in pac if x['name'] not in flagged], False),
                      ('first dose substitution', pac, True)]:
    v = lambda x: x['doses'][0] if (sub and x['name'] in flagged) else x['ic50']
    bl = [-v(x) for x in sel if flagname[x['name']]['blood'] == 'haematopoietic']
    so = [-v(x) for x in sel if flagname[x['name']]['blood'] == 'solid']
    u = stats.mannwhitneyu(bl, so, alternative='two-sided', use_continuity=True, method='asymptotic')
    print('  %-24s n=%d/%d p=%.6g P(blood lower)=%.4f' % (lab, len(bl), len(so), u.pvalue, u.statistic / (len(bl) * len(so))))

# S3-S5 diagonals
for t in ('Table S3', 'Table S4', 'Table S5'):
    s = b.sheet_by_name(t)
    cols = [str(c).strip().lower() for c in s.row_values(3)[2:]]
    diag, first, rows = [], 0, 0
    detail = []
    for r in range(4, s.nrows):
        v = s.row_values(r)
        lab = str(v[1]).strip().lower()
        vals = [float(x) for x in v[2:2 + len(cols)] if x != '']
        if lab not in cols:
            detail.append(('nomatch', lab))
            continue
        j = cols.index(lab)
        d = vals[j]
        diag.append(d); rows += 1
        best = max(range(len(vals)), key=lambda k: vals[k])
        first += best == j
        if best != j:
            detail.append((lab, round(d, 3), cols[best], round(vals[best], 3)))
    print(t, 'rows matched', rows, 'median diag %.3f' % median(diag), 'range %.3f..%.3f' % (min(diag), max(diag)),
          'matching tumour ranks first', first)
    if t == 'Table S5':
        for x in detail:
            print('   ', x)

# S7 bootstrapping thresholds
s7 = b.sheet_by_name('Table S7')
print('S7 col G', Counter(s7.row_values(r)[6] for r in range(3, 16)))

# Pearson r = .20 two-sided p
for n in (32, 76, 96, 97):
    r = 0.2
    t = r * math.sqrt((n - 2) / (1 - r * r))
    print('r=.2 n=%d t=%.4f p=%.4f' % (n, t, 2 * stats.t.sf(t, n - 2)))
