"""Checks for the source trace (trace.md) and the S6 follow-up: S6c frequencies, S6b overlap, recurrence of
original squamous hits, and text locators in the poster, registered plan and replication paper.
Written without reading the report's scripts. Usage: python trace_check.py s.xls plan.pdf errington.pdf poster.pdf
"""
import sys, re
import xlrd, fitz

B = xlrd.open_workbook(sys.argv[1])
s5 = B.sheet_by_name('S5-qscore')
SQ = 'Lung Cancer (Carcinoma Squamous Cell)'
sq = {str(s5.cell_value(r, 1)): s5.row_values(r) for r in range(2, s5.nrows) if s5.cell_value(r, 2) == SQ}
s6c = B.sheet_by_name('S6c - prevelance mut freq')
s6b = B.sheet_by_name('S6b - prevelance mutations')
b6 = [s6b.row_values(r) for r in range(2, s6b.nrows) if s6b.cell_value(r, 1)]
ok = 0; tot = 0; genes = []
for r in range(2, s6c.nrows):
    v = s6c.row_values(r)
    if not v[2]:
        continue
    g = str(v[2]); genes.append(g)
    G, D = sq[g][6], sq[g][3]
    n454 = len({x[13] for x in b6 if str(x[1]) == g})
    calc = [G / D, n454 / 50, (G + n454) / (D + 50)]
    for a, b in zip(calc, v[3:6]):
        tot += 1; ok += abs(a - b) < 0.0006
print('S6c genes %d; frequencies agreeing with S5 squamous G/D, S6b tumours/50 and pooled (G+n)/(63+50): %d of %d' % (len(genes), ok, tot))
print('S6b follow-up sample ids: %d distinct' % len({x[13] for x in b6}))
orig_pass = [g for g in genes if sq[g][16] >= 1]
rec = lambda g: any(str(x[1]) == g for x in b6)
print('assayed genes passing the original squamous score: %d, recurring in follow-up: %d; others %d, recurring %d' % (
    len(orig_pass), sum(rec(g) for g in orig_pass), len(genes) - len(orig_pass), sum(rec(g) for g in genes if g not in orig_pass)))
print('squamous rows with score >= 1 in S5: %d' % sum(v[16] >= 1 for v in sq.values()))
s3 = B.sheet_by_name('S3-mutations')
print('S3 row 544:', [s3.cell_value(543, j) for j in (1, 12, 14, 15)])


def text(p):
    return [pg.get_text() for pg in fitz.open(p)]


plan = text(sys.argv[2]); err = text(sys.argv[3]); post = text(sys.argv[4])
for lab, pages, pats in (('plan', plan, [r'R243D', r'R243H', r'Wilcoxon', r'99\.9']),
                         ('replication', err, [r'R243H', r'MAP2K4', r't-test|t test', r'agar']),
                         ('poster', post, [r'\b77\b', r'\b35\b', r'441', r'GRM8', r'AGTRL1', r'pancrea'])):
    for pat in pats:
        hits = [i + 1 for i, t in enumerate(pages) if re.search(pat, t, re.I)]
        print('%s: /%s/ on pages %s' % (lab, pat, hits[:8]))
pg1 = plan[0]
i = pg1.find('R243D')
print('plan p1 context:', pg1[max(0, i - 150):i + 60].replace('\n', ' ') if i >= 0 else 'not on p1')
for t in err:
    i = t.find('beneath')
    if i >= 0:
        print('replication MAP2K4 context:', t[max(0, i - 250):i + 120].replace('\n', ' ')); break
pt = ' '.join(post)
for pat in (r'.{0,120}\b77\b.{0,120}', r'.{0,160}441.{0,160}'):
    m = re.search(pat, pt.replace('\n', ' '))
    print('poster context:', m.group(0) if m else None)
