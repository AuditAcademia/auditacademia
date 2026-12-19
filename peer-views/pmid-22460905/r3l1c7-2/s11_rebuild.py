"""Independent rebuild of the Table S11 claims in reviews/pmid-22460905/r3l1c7-2.
Written without reading the report's scripts. Standard library + xlrd 2.0.2.
Usage: python s11_rebuild.py march.xls november.xls
Excel rows are reported 1-based (sheet row index + 1).
"""
import sys
from collections import Counter, defaultdict
import xlrd


def floats(s):
    return [float(x) for x in str(s).split(',') if str(x).strip() != '']


def load(path, nov):
    sh = xlrd.open_workbook(path).sheet_by_name('Table S11')
    recs = []
    for r in range(3, sh.nrows):
        v = sh.row_values(r)
        if not v[1]:
            continue
        d = dict(row=r + 1, ccle=v[0], name=str(v[1]), cpd=v[2], target=v[3],
                 doses=str(v[4]), act=floats(v[5]), sd=floats(v[6]))
        if nov:
            d.update(fit=v[7], ec50=v[8], ic50=v[9], amax=v[10], area_norm=v[11],
                     raw=floats(v[13]), mg132=v[14], area_raw=v[15])
        else:
            d.update(num=v[7], fit=v[8], ec50=v[9], ic50=v[10], amax=v[11], area_raw=v[12])
        recs.append(d)
    return recs


mar = load(sys.argv[1], False)
nov = load(sys.argv[2], True)
print('records march/nov', len(mar), len(nov))
km = Counter((r['name'], r['cpd']) for r in mar)
kn = Counter((r['name'], r['cpd']) for r in nov)
print('keys unique march/nov', max(km.values()) == 1, max(kn.values()) == 1, 'same keyset', set(km) == set(kn))
M = {(r['name'], r['cpd']): r for r in mar}
N = {(r['name'], r['cpd']): r for r in nov}
print('IC50 identical for all keys', sum(M[k]['ic50'] == N[k]['ic50'] for k in M), 'of', len(M))
print('March M (area) == Nov P (raw area)', sum(abs(M[k]['area_raw'] - N[k]['area_raw']) < 1e-12 for k in M))
print('Nov L != Nov P', sum(abs(N[k]['area_norm'] - N[k]['area_raw']) > 1e-12 for k in M))
print('activity vectors identical', sum(M[k]['act'] == N[k]['act'] for k in M))
tchg = Counter((M[k]['target'], N[k]['target'], k[1]) for k in M if M[k]['target'] != N[k]['target'])
print('target changes', tchg)
ccle_chg = [(N[k]['row'], M[k]['ccle'], N[k]['ccle'], k) for k in M if M[k]['ccle'] != N[k]['ccle']]
print('CCLE id changes', ccle_chg)
print('distinct CCLE ids nov', len({r['ccle'] for r in nov}), 'primary names nov', len({r['name'] for r in nov}),
      'march ids', len({r['ccle'] for r in mar}))
nd = Counter(len(floats(r['doses'])) for r in nov)
print('dose counts', nd)
mism = [(r['row'], r['name'], r['cpd'], len(floats(r['doses'])), len(r['raw'])) for r in nov
        if len(r['raw']) != len(floats(r['doses']))]
print('raw length != dose length', mism)
mism2 = [(r['row'], r['name']) for r in nov if len(r['act']) != len(floats(r['doses']))]
print('norm activity length != dose length', mism2)

ic8 = [r for r in nov if r['ic50'] == 8]
print('IC50 == 8 count', len(ic8))
allge = [r for r in nov if all(-a >= 50 for a in r['act'])]
print('records with >=50% inhibition at every dose', len(allge))
fl = [r for r in allge if r['ic50'] == 8]
print('of which IC50==8', len(fl), Counter(r['cpd'] for r in fl), Counter(r['fit'] for r in fl))
print('  strict >50', sum(all(-a > 50 for a in r['act']) for r in fl))
print('  >50 after subtracting one SD', sum(all(-a - s > 50 for a, s in zip(r['act'], r['sd'])) for r in fl))
print('  raw medians also >=50', sum(all(-a >= 50 for a in r['raw']) for r in fl))
print('  non-paclitaxel flagged', [(r['name'], r['cpd'], r['row']) for r in fl if r['cpd'] != 'Paclitaxel'])
flagged = {r['name'] for r in fl if r['cpd'] == 'Paclitaxel'}

pac8 = [r for r in nov if r['cpd'] == 'Paclitaxel' and r['ic50'] == 8]
cat = Counter('always' if all(-a >= 50 for a in r['act']) else 'never' if all(-a < 50 for a in r['act']) else 'mixed'
              for r in pac8)
print('paclitaxel at 8', len(pac8), cat)
print('paclitaxel flagged with !=8 doses', [(r['name'], len(floats(r['doses']))) for r in pac8
                                             if r['name'] in flagged and len(floats(r['doses'])) != 8])

for nm in ['KMS-11', 'KMS-12-BM']:
    a, b = M[(nm, 'Paclitaxel')], N[(nm, 'Paclitaxel')]
    print(nm, 'march row', a['row'], 'nov row', b['row'], 'doses', b['doses'], 'inh', [-x for x in b['act']],
          'ic50', b['ic50'], 'raw area', b['area_raw'], 'norm area', b['area_norm'], 'sd', b['sd'][:2])
print('ratio', N[('KMS-11', 'Paclitaxel')]['ic50'] / N[('KMS-12-BM', 'Paclitaxel')]['ic50'])

pac = [r for r in nov if r['cpd'] == 'Paclitaxel']
for key, lab in [('area_raw', 'raw'), ('area_norm', 'norm')]:
    v = N[('SIG-M5', 'Paclitaxel')][key]
    print('SIG-M5 rank', lab, 1 + sum(r[key] > v for r in pac), 'of', len(pac))


def pairs(recs, lead=0.0, excl=None):
    groups = defaultdict(list)
    for r in recs:
        if len(floats(r['doses'])) == 8 and len(r['act']) == 8:
            groups[r['doses']].append(r)
    P = T = R = R8 = Rf = 0
    for g in groups.values():
        for a in g:
            ia = [-x for x in a['act']]
            for b in g:
                if a is b:
                    continue
                if excl and (a['name'] in excl or b['name'] in excl):
                    continue
                ib = [-x for x in b['act']]
                if lead:
                    ok = all(x >= y + lead for x, y in zip(ia, ib))
                else:
                    ok = all(x >= y for x, y in zip(ia, ib)) and any(x > y for x, y in zip(ia, ib))
                if not ok:
                    continue
                P += 1
                if a['ic50'] == b['ic50']:
                    T += 1
                elif a['ic50'] > b['ic50']:
                    R += 1
                    R8 += a['ic50'] == 8
                    Rf += a['name'] in flagged
    return P, T, R, R8, Rf, len([r for g in groups.values() for r in g])


p = pairs(pac)
print('paclitaxel pairs/ties/rev/rev_strong8/rev_strongflag/curves', p, 'share %.4f' % (p[2] / p[0]))
p = pairs(pac, lead=10)
print('lead10', p, 'share %.4f' % (p[2] / p[0]))
p = pairs(pac, excl=flagged)
print('omit flagged', p)
tot = [0, 0, 0]
for c in sorted({r['cpd'] for r in nov} - {'Paclitaxel'}):
    q = pairs([r for r in nov if r['cpd'] == c])
    tot = [tot[0] + q[0], tot[1] + q[1], tot[2] + q[2]]
print('other drugs', tot, 'share %.4f' % (tot[2] / tot[0]))
