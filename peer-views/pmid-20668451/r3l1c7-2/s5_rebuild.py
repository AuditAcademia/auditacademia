"""Independent rebuild of the Supplementary Table 5 (S5) claims in reviews/pmid-20668451/r3l1c7-1.
Written without reading the report's audit.py / verify.py. Inputs: publisher workbook s.xls (SHA-256 710104e0...).
Usage: python s5_rebuild.py s.xls
Excel rows are 1-based (index + 1). Columns: D sample_count, E cgh_sample_count, F mut_count, G mut_sample_count,
H gain samples, I loss samples, M pval_mut, P pval_copy_altered, Q qscore_mut, R qscore_combined, S mut_sigificant,
T alter_sigificant.
"""
import sys, math
from collections import Counter, defaultdict
import xlrd
from scipy import stats, optimize

sh = xlrd.open_workbook(sys.argv[1]).sheet_by_name('S5-qscore')
rows = []
for r in range(2, sh.nrows):
    v = sh.row_values(r)
    if not v[2]:
        continue
    num = lambda x: float(x) if isinstance(x, float) else None   # text such as 'ND' -> None
    rows.append(dict(row=r + 1, sym=str(v[1]), grp=v[2], D=num(v[3]), E=num(v[4]), F=num(v[5]), G=num(v[6]),
                     H=num(v[7]), I=num(v[8]), M=num(v[12]), P=v[15], Q=num(v[16]), R=v[17], S=v[18], T=v[19]))
N = len(rows)
pos = [x for x in rows if x['F'] > 0]
print('rows %d (Excel %d..%d); groups %s' % (N, rows[0]['row'], rows[-1]['row'], dict(Counter(x['grp'] for x in rows))))
print('rows with >=1 protein-altering event: %d; zero-event rows: %d; zero rows all p=1: %s; zero rows min samples %d' % (
    len(pos), N - len(pos), all(x['M'] == 1 for x in rows if x['F'] == 0), min(x['D'] for x in rows if x['F'] == 0)))


def bh(ps, m=None):
    m = m or len(ps)
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    q = [0.0] * len(ps); run = 1.0
    for rank in range(len(ps), 0, -1):
        i = order[rank - 1]
        run = min(run, ps[i] * m / rank)
        q[i] = min(run, 1.0)
    return q


def score(q):
    return 16.0 if q <= 0 else min(16.0, round(-math.log10(q), 2))


qpos = bh([x['M'] for x in pos])
mism = sum(abs(score(q) - x['Q']) > 0.005 for q, x in zip(qpos, pos))
print('BH over the %d positive rows reproduces displayed Q in %d rows (mismatches %d); zero rows have Q=0: %s' % (
    len(pos), len(pos) - mism, mism, all(x['Q'] == 0 for x in rows if x['F'] == 0)))
flag77 = sorted({x['sym'] for x in rows if x['S'] == 'Y'})
q1 = {x['sym'] for x in rows if x['Q'] >= 1}
print('S flag genes %d; genes with Q>=1 %d (rows %d); identical sets: %s' % (
    len(flag77), len(q1), sum(x['Q'] >= 1 for x in rows), set(flag77) == q1))
p10 = [x for q, x in zip(qpos, pos) if q <= 0.10]
print('BH(3,311) q<=0.10 unrounded: rows %d, genes %d' % (len(p10), len({x['sym'] for x in p10})))
best = defaultdict(lambda: 1.0)
for q, x in zip(qpos, pos):
    best[x['sym']] = min(best[x['sym']], q)
print('genes lost to rounding:', sorted((g, round(best[g], 8)) for g in q1 if best[g] > 0.10))
qall = bh([x['M'] for x in rows])
pa = [x for q, x in zip(qall, rows) if q <= 0.10]
genes21 = sorted({x['sym'] for x in pa})
print('BH over all %d rows: rows %d, genes %d: %s' % (N, len(pa), len(genes21), genes21))
# IL1A example
il = [(i, x) for i, x in enumerate(rows) if x['sym'] == 'IL1A' and x['row'] == 16194]
if il:
    i, x = il[0]
    rank = 1 + sum(y['M'] < x['M'] for y in pos)
    jpos = pos.index(x)
    print('IL1A row 16194: F=%d D=%d p=%.10f rank among positives %d; BH(3311) %.5f, BH(all) %.5f' % (
        x['F'], x['D'], x['M'], rank, qpos[jpos], qall[i]))
print('ratio 17691/3311 = %.3f' % (N / len(pos)))
# padding to 13 x 1470
pad = [x['M'] for x in rows] + [1.0] * (13 * 1470 - N)
qp = bh(pad)
pr = [x for q, x in zip(qp, rows) if q <= 0.10]
print('padded to %d tests: rows %d genes %d' % (len(pad), len(pr), len({x['sym'] for x in pr})))


# Poisson conditional on >=1 hit
def lam_from_tail(k, p):
    if p >= 1:
        return 0.0
    f = lambda L: stats.poisson.sf(k - 1, L) - p
    hi = 1.0
    while f(hi) < 0:
        hi *= 2
    return optimize.brentq(f, 1e-15, hi, xtol=1e-14, rtol=1e-14)


cond = []
for x in pos:
    k, p = int(x['F']), x['M']
    if k == 1:
        cond.append(1.0)
    elif p == 0:
        cond.append(0.0)
    else:
        L = lam_from_tail(k, p)
        cond.append(min(1.0, p / (-math.expm1(-L))))
qc = bh(cond)
pc = [x for q, x in zip(qc, pos) if q <= 0.10]
print('Poisson conditional tails, BH(3311): rows %d genes %d; stored zero p among positives: %d' % (
    len(pc), len({x['sym'] for x in pc}), sum(x['M'] == 0 for x in pos)))
# Bonferroni within gene (13 groups), BH over genes
gmin = defaultdict(lambda: 1.0)
for x in rows:
    gmin[x['sym']] = min(gmin[x['sym']], x['M'])
gs = sorted(gmin)
qg = bh([min(1.0, 13 * gmin[g]) for g in gs])
print('per-gene Bonferroni x13 then BH over %d genes: %d pass' % (len(gs), sum(q <= 0.10 for q in qg)))
# reduced denominators
nominal = {g: max(x['D'] for x in rows if x['grp'] == g) for g in {x['grp'] for x in rows}}
red = [x for x in rows if x['D'] < nominal[x['grp']]]
print('rows with sample_count below the group maximum: %d' % len(red))
print('IID illustration: 1 - 0.995^1470 = %.4f' % (1 - 0.995 ** 1470))

# additional 35
def isnum(v):
    return isinstance(v, float)


for cut in (0.69, 0.70, 0.71):
    gq = defaultdict(float); gr = defaultdict(float)
    for x in rows:
        if isnum(x['R']):
            gq[x['sym']] = max(gq[x['sym']], x['Q'])
            gr[x['sym']] = max(gr[x['sym']], x['R'])
    extra = sorted(g for g in gq if gq[g] >= cut and gr[g] >= 1 and g not in q1)
    if cut == 0.70:
        e35 = extra
    print('cutoff %.2f: extra genes %d' % (cut, len(extra)))
tflag = {x['sym'] for x in rows if x['T'] == 'Y'}
print('T (alter) flags: %d genes; contains all 77: %s; T minus 77 equals reconstructed extra at 0.70: %s' % (
    len(tflag), set(flag77) <= tflag, (tflag - set(flag77)) == set(e35)))
single = [g for g in e35 if any(isnum(x['R']) and x['Q'] >= 0.70 and x['R'] >= 1 for x in rows if x['sym'] == g)]
zero_only = [g for g in e35 if all(x['F'] == 0 for x in rows if x['sym'] == g and isnum(x['R']) and x['R'] >= 1)]
print('of the extra: single row meets both %d; every passing combined row has F=0: %d %s' % (len(single), len(zero_only), zero_only))
qmap = {(x['sym'], x['grp']): q for q, x in zip(qall, rows)}
still = [g for g in e35 if any(isnum(x['R']) and qmap[(g, x['grp'])] > 0 and -math.log10(qmap[(g, x['grp'])]) >= 0.70
                                for x in rows if x['sym'] == g)]
print('extra genes still reaching 0.70 under the all-row mutation adjustment: %d' % len(still))

# copy probabilities: equal inputs
s10 = xlrd.open_workbook(sys.argv[1]).sheet_by_name('S10b - bkgd alteration freq')
bg = {s10.cell_value(r, 0): (s10.cell_value(r, 1), s10.cell_value(r, 4)) for r in range(2, s10.nrows) if s10.cell_value(r, 0)}
for rr in (103, 390, 770):
    x = [y for y in rows if y['row'] == rr][0]
    n, pbg = bg[x['grp']]
    k = int(x['H'] + x['I'])
    print('row %d %s %s: gains %d losses %d of %d; P listed %s; binomial P(X>=%d; n=%d, p=%.10f) = %.7f' % (
        rr, x['sym'], x['grp'], x['H'], x['I'], x['E'], x['P'], k, int(x['E']), pbg, stats.binom.sf(k - 1, int(x['E']), pbg)))
grp = defaultdict(set); ev = 0; gap = 0
for x in rows:
    if isnum(x['P']) and x['E'] and x['grp'] in bg:
        k = int(x['H'] + x['I'])
        grp[(x['grp'], x['E'], k)].add(round(x['P'], 5))
        ev += 1
        t = stats.binom.sf(k - 1, int(x['E']), bg[x['grp']][1]) if k > 0 else 1.0
        gap += abs(t - x['P']) > 0.00000501
print('input groups (cancer, cgh n, gain+loss): %d; with more than one listed P: %d; evaluable entries %d; |P - binomial| > 5.01e-6 in %d'
      % (len(grp), sum(len(v) > 1 for v in grp.values()), ev, gap))
