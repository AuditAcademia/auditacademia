"""Independent read of Craig et al. 2016 Fig. 3A bars and comparison with the public SNV table.
usage: python figure_check.py <src dir: craig.pdf, craig2.xls, hg19.2bit>
"""
import sys, os, collections
import fitz, xlrd
sys.path.insert(0, os.path.dirname(__file__))
from genome_twobit import TwoBit

D = sys.argv[1]
doc = fitz.open(os.path.join(D, 'craig.pdf'))
pages = [i for i, p in enumerate(doc) if 'Figure 3' in p.get_text()]
best = None
for i in pages:
    groups = collections.defaultdict(list)
    for d in doc[i].get_drawings():
        if d.get('fill') is None:
            continue
        r = d['rect']
        if r.width <= 0 or r.height <= 0 or r.width > 5:
            continue
        groups[(round(r.y1, 1), round(r.width, 1))].append(r)
    for k, v in groups.items():
        if len(v) == 96:
            best = (i, k, sorted(v, key=lambda r: r.x0))
print('pages mentioning Figure 3', pages, '; 96-bar group', best[:2] if best else None)
bars = best[2]
H = sum(r.height for r in bars)
plot = [100 * r.height / H for r in bars]
keys = [c + a + b for c in ('CA', 'CG', 'CT', 'TA', 'TC', 'TG') for a in 'ACGT' for b in 'ACGT']

tb = TwoBit(os.path.join(D, 'hg19.2bit'))
s = xlrd.open_workbook(os.path.join(D, 'craig2.xls')).sheet_by_index(0)
snv = [s.row_values(r)[:5] for r in range(7, s.nrows) if s.cell_value(r, 0) == 'SNV']
B = 'ACGT'; C = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
by = collections.defaultdict(list)
for t, c, p, a, b in snv:
    by[str(int(c)) if isinstance(c, float) else c].append((int(p), a, b))
rc_counts, raw_counts = collections.Counter(), collections.Counter()
for c, L in by.items():
    q = tb.seq('chr' + c)
    for p, a, b in L:
        l, r = 'ACGTN'[q[p - 2]], 'ACGTN'[q[p]]
        if a in 'AG':
            rc_counts[C[a] + C[b] + C[r] + C[l]] += 1     # strand-consistent: reverse-complement flanks
            raw_counts[C[a] + C[b] + l + r] += 1           # centre flipped, flanks left as on + strand
        else:
            rc_counts[a + b + l + r] += 1; raw_counts[a + b + l + r] += 1
n = len(snv)
for label, cnt in (('reverse-complement flanks', rc_counts), ('unchanged flanks', raw_counts)):
    pct = [100 * cnt[k] / n for k in keys]
    gap = sum(abs(x - y) for x, y in zip(pct, plot)) / 2
    print(f'{label}: half-sum |gap| vs chart = {gap:.2f} pp; C>T with C/T 5 prime = '
          f'{sum(p for k, p in zip(keys, pct) if k[:2] == "CT" and k[2] in "CT"):.2f}%')
ct = sum(p for k, p in zip(keys, plot) if k[:2] == 'CT')
print(f'chart: C>T share {ct:.3f}%; C>T with C/T on the left {sum(p for k, p in zip(keys, plot) if k[:2]=="CT" and k[2] in "CT"):.2f}%')
