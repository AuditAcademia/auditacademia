"""Independent extraction of MuSiC Figure 3 (heat map) from the article PDF vector rectangles.
Written without reading the report's extract.py. Usage: python fig3_extract.py music.pdf
The supplied PDF has a one-page publisher cover, so article p. 4 (journal p. 1592) is PDF page index 4.
Writes fig3_matrix.tsv (12 genes x 316 columns, 0/1) and prints summaries.
"""
import sys, fitz
from collections import Counter

GENES = ['BRCA1', 'BRCA2', 'CDK12', 'CSMD3', 'EMR3', 'FAT3', 'GABRA6', 'LRRC7', 'NF1', 'RB1', 'TP53', 'USH2A']
page = fitz.open(sys.argv[1])[4]
dark = light = None
for d in page.get_drawings():
    if d['type'] == 'f' and d['fill'] and sum(1 for it in d['items'] if it[0] == 're') > 100:
        f = d['fill'][0]
        if f < 0.5:
            dark = d
        else:
            light = d
assert dark and light
L, R = dark['rect'].x0, dark['rect'].x1
L = min(L, light['rect'].x0); R = max(R, light['rect'].x1)
w = (R - L) / 316
print('panel x %.3f..%.3f, column width %.5f pt' % (L, R, w))


def rects(d):
    return [it[1] for it in d['items'] if it[0] == 're']


rows = sorted({round(r.y0, 1) for r in rects(light) if r.height > 2})
# merge near-equal row tops
tops = []
for y in rows:
    if not tops or y - tops[-1] > 2:
        tops.append(y)
print('row tops', len(tops), tops)
assert len(tops) == 12


def row_of(r):
    return min(range(12), key=lambda i: abs(r.y0 - tops[i]))


M = [[0] * 316 for _ in range(12)]
offgrid = []
for r in rects(dark):
    i = row_of(r)
    a, b = (r.x0 - L) / w, (r.x1 - L) / w
    ca, cb = round(a), round(b)
    if abs(a - ca) > 0.15 or abs(b - cb) > 0.15:
        offgrid.append((GENES[i], round(a, 3), round(b, 3)))
    for c in range(ca, cb):
        M[i][c] = 1
# independent light-gap reading: columns not covered by light rects in that row
Lm = [[1] * 316 for _ in range(12)]
for r in rects(light):
    if r.height <= 2:
        continue
    i = row_of(r)
    for c in range(round((r.x0 - L) / w), round((r.x1 - L) / w)):
        Lm[i][c] = 0
agree = sum(M[i][c] == Lm[i][c] for i in range(12) for c in range(316))
print('dark vs light-gap agreement', agree, 'of', 12 * 316, '| off-grid dark edges', offgrid[:5], len(offgrid))
print('disagreements (gene, column index, dark, light-gap):',
      [(GENES[i], c, M[i][c], Lm[i][c]) for i in range(12) for c in range(316) if M[i][c] != Lm[i][c]])
print('light rects with off-grid edges:', [(GENES[row_of(r)], round((r.x0 - L) / w, 3), round((r.x1 - L) / w, 3))
      for r in rects(light) if r.height > 2 and (abs((r.x0 - L) / w - round((r.x0 - L) / w)) > 0.15
                                                  or abs((r.x1 - L) / w - round((r.x1 - L) / w)) > 0.15)])
for g, row in zip(GENES, M):
    print('%-7s %d' % (g, sum(row)))
rb, tp = M[GENES.index('RB1')], M[GENES.index('TP53')]
both = sum(a and b for a, b in zip(rb, tp)); tpo = sum(b and not a for a, b in zip(rb, tp)); rbo = sum(a and not b for a, b in zip(rb, tp))
print('RB1&TP53 both %d, TP53 only %d, RB1 only %d, neither %d, xor %d' % (both, tpo, rbo, 316 - both - tpo - rbo, tpo + rbo))
em, fa = M[GENES.index('EMR3')], M[GENES.index('FAT3')]
print('EMR3&FAT3 both', sum(a and b for a, b in zip(em, fa)))
cs = Counter(sum(M[i][c] for i in range(12)) for c in range(316))
print('column sizes', sorted(cs.items()))
print('RB1-only columns', [c for c in range(316) if rb[c] and not tp[c]], 'non-TP53 nonempty columns',
      [(c, [GENES[i] for i in range(12) if M[i][c]]) for c in range(316) if not tp[c] and any(M[i][c] for i in range(12))])
with open('fig3_matrix.tsv', 'w') as f:
    f.write('gene\t' + '\t'.join('c%d' % (c + 1) for c in range(316)) + '\n')
    for g, row in zip(GENES, M):
        f.write(g + '\t' + '\t'.join(map(str, row)) + '\n')
