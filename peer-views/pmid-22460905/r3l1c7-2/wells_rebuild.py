"""Independent check of the 2019 addendum well data (Supplementary Data 1) against Table S11 paclitaxel.
Written without reading the report's scripts. Standard library + xlrd.
Usage: python wells_rebuild.py november.xls wells.txt
Assumes NVP-LEE850-NX-1 is paclitaxel (the report's mapping; tested below by agreement with S11 medians).
"""
import sys
from collections import defaultdict, Counter
from statistics import median
import xlrd

CODE = 'NVP-LEE850-NX-1'
sh = xlrd.open_workbook(sys.argv[1]).sheet_by_name('Table S11')
s11 = {}
for r in range(3, sh.nrows):
    v = sh.row_values(r)
    if v[2] == 'Paclitaxel':
        doses = [float(x) for x in str(v[4]).split(',')]
        inh = [-float(x) for x in str(v[5]).split(',')]
        s11[str(v[1])] = dict(doses=doses, inh=inh, ic50=v[9])
flagged = {n for n, d in s11.items() if d['ic50'] == 8 and all(x >= 50 for x in d['inh'])}
print('flagged paclitaxel names', len(flagged))

out = defaultdict(list)          # (line, group) -> [(conc, inh)]
kms = []                         # all KMS-11 rows on plates that carry the code
kms_plates = set()
with open(sys.argv[2], encoding='utf-16') as f:
    hdr = f.readline().rstrip('\r\n').split('\t')
    rows_kms = []
    for line in f:
        p = line.rstrip('\r\n').split('\t')
        if len(p) < 12:
            continue
        cell, master, group, plate, date, layer, wt, col, row, cpd, conc, val = p[:12]
        if cpd == CODE and wt == 'SA' and layer == 'OUTPUT':
            out[(cell, group)].append((float(conc), -float(val)))
        if cell == 'KMS-11':
            rows_kms.append(p[:12])
for p in rows_kms:
    if p[9] == CODE:
        kms_plates.add(p[3])
print('lines with code', len({k[0] for k in out}), 'groups', len(out))

offgrid = 0
offgrid_flag = 0
res = {}
for (cell, group), obs in out.items():
    if cell not in s11:
        continue
    grid = s11[cell]['doses']
    bydose = defaultdict(list)
    for c, v in obs:
        m = [g for g in grid if abs(c - g) / g <= 0.025]
        if not m:
            offgrid += 1
            offgrid_flag += cell in flagged
            continue
        bydose[m[0]].append(v)
    med = {g: median(bydose[g]) for g in bydose}
    res[(cell, group)] = (all(g in med for g in grid), med)
print('off-grid OUTPUT entries (for S11 lines)', offgrid, 'of them flagged names', offgrid_flag)
print('lines in wells not in S11 paclitaxel', sorted({c for c, g in out} - set(s11))[:10])

match = reach = mixed = 0
for n in sorted(flagged):
    grps = [(g, med) for (c, g), (comp, med) in res.items() if c == n and comp]
    grid = s11[n]['doses']
    m = any(all(abs(med[g] - s11[n]['inh'][i]) <= 0.5 for i, g in enumerate(grid)) for _, med in grps)
    rc = [all(med[g] >= 50 for g in grid) for _, med in grps]
    match += m
    reach += any(rc)
    mixed += any(rc) and not all(rc)
    if not m or not any(rc):
        print('  note', n, 'complete groups', len(grps), 'match', m, 'reach', rc)
print('flagged: match within 0.5 pt', match, 'reach>=50 throughout', reach, 'mixed across groups', mixed)

# whole-panel sanity check of the compound mapping
agree = tot = 0
for (c, g), (comp, med) in res.items():
    if comp:
        tot += 1
        agree += all(abs(med[d] - s11[c]['inh'][i]) <= 0.5 for i, d in enumerate(s11[c]['doses']))
print('complete groups matching S11 within 0.5 at every dose', agree, 'of', tot)

print('\nKMS-11 groups (median inhibition = -OUTPUT):')
for (c, g), (comp, med) in sorted(res.items()):
    if c == 'KMS-11':
        print(' ', g, 'complete', comp, {round(k, 5): round(v, 3) for k, v in sorted(med.items())})
        n = Counter()
for (c, g), obs in out.items():
    if c == 'KMS-11':
        print('  wells per dose', g, Counter(round(x, 6) for x, _ in obs))
# exact lowest concentration
print('  lowest conc', min(x for (c, g), obs in out.items() if c == 'KMS-11' for x, _ in obs))

print('\nKMS-11 plate controls (RAW layer):')
byplate = defaultdict(lambda: defaultdict(list))
raw_sa = defaultdict(list)
grp_of = {}
for p in rows_kms:
    cell, master, group, plate, date, layer, wt, col, row, cpd, conc, val = p
    if plate not in kms_plates or layer != 'RAW':
        continue
    grp_of[plate] = group
    byplate[plate][wt].append(float(val))
    if cpd == CODE and wt == 'SA':
        raw_sa[(group, plate)].append((float(conc), float(val), row, col))
for pl in sorted(byplate):
    d = byplate[pl]
    print(' ', pl, grp_of[pl], {wt: (len(v), round(median(v), 1)) for wt, v in d.items() if wt != 'SA'})
    print('    control compounds', Counter((p[6], p[9]) for p in rows_kms if p[3] == pl and p[5] == 'RAW' and p[6] != 'SA'))
lo = defaultdict(list)
for (group, plate), obs in raw_sa.items():
    nc = median(byplate[plate]['NC'])
    ac = median(byplate[plate]['AC']) if byplate[plate].get('AC') else None
    for c, v, r, cl in obs:
        if ac is not None:
            lo[(group, round(c, 6))].append(100 * (nc - v) / (nc - ac))
for g in sorted({k[0] for k in lo}):
    ds = sorted(k[1] for k in lo if k[0] == g)
    print('  rescaled', g, [(d, round(median(lo[(g, d)]), 2)) for d in ds])

