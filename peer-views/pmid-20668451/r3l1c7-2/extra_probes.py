"""Extra probes (not claims of the report): per-gene Bonferroni with each gene's own number of groups, panel size,
S4c vs S5 significance flags, S8 sample matching. Usage: python extra_probes.py s.xls
"""
import sys
from collections import defaultdict
import xlrd

B = xlrd.open_workbook(sys.argv[1])
s5 = B.sheet_by_name('S5-qscore')
rows = [s5.row_values(r) for r in range(2, s5.nrows) if s5.cell_value(r, 2)]
gmin = defaultdict(lambda: 1.0); gn = defaultdict(int)
for v in rows:
    gmin[str(v[1])] = min(gmin[str(v[1])], v[12]); gn[str(v[1])] += 1


def bh(ps):
    m = len(ps); order = sorted(range(m), key=lambda i: ps[i]); q = [0.0] * m; run = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]; run = min(run, ps[i] * m / rank); q[i] = min(run, 1.0)
    return q


gs = sorted(gmin)
for lab, f in (('x13 for every gene', lambda g: 13), ("x each gene's own group count", lambda g: gn[g])):
    q = bh([min(1.0, f(g) * gmin[g]) for g in gs])
    print('per-gene Bonferroni (%s), BH over %d genes: %d pass' % (lab, len(gs), sum(x <= 0.10 for x in q)))
print('genes with 12 groups: %d; with 13: %d' % (sum(n == 12 for n in gn.values()), sum(n == 13 for n in gn.values())))
s2 = B.sheet_by_name('S2-genes')
panel = {str(s2.cell_value(r, 1)) for r in range(2, s2.nrows) if s2.cell_value(r, 1)}
print('S2 panel genes %d; S5 symbols %d; in S2 not S5 %d; in S5 not S2 %d' % (len(panel), len(gs), len(panel - set(gs)), len(set(gs) - panel)))
flag5 = {str(v[1]) for v in rows if v[18] == 'Y'}
s4c = B.sheet_by_name('S4c -function, copy#')
d = [str(s4c.cell_value(r, 1)) for r in range(2, s4c.nrows) if s4c.cell_value(r, 1)
     and (s4c.cell_value(r, 2) == 'Y') != (str(s4c.cell_value(r, 1)) in flag5)]
print('S4c MUT_SIGNIFICANT differs from S5 flag for %d genes: %s' % (len(d), d[:25]))
s3 = B.sheet_by_name('S3-mutations'); S3 = [s3.row_values(r) for r in range(2, s3.nrows) if s3.cell_value(r, 1)]
s8 = B.sheet_by_name('S8 - recurrent mutations')
ok = tot = 0; bad = []
for r in range(2, s8.nrows):
    v = s8.row_values(r)
    if not isinstance(v[0], float):
        continue
    tot += 1
    n = len({x[14] for x in S3 if str(x[1]) == str(v[1]) and x[11] == v[2]})
    ok += n == v[5]
    if n != v[5]:
        bad.append((str(v[1]), v[2], v[3], v[5], n))
print('S8 rows %d; S3 sample count on exact gene + cDNA change matches MRD_SAMPLE_COUNT in %d; exceptions %s' % (tot, ok, bad))
for g, cd in [(b[0], b[1]) for b in bad]:
    print('  S3 entries for', g, sorted({(x[11], x[12]) for x in S3 if str(x[1]) == g}))
