"""Independent reading of MuSiC Figure 2A and 2B bar heights from the PDF vectors.
Written without reading the report's rate_check.py. Usage: python fig2_extract.py music.pdf
Calibration: horizontal grid lines of each panel. Panel A grid = 0,100,...,500 (labels '0'..'500');
panel B grid = 0,2,4,6,8. The lowest grid line is zero (bars start there).
"""
import sys, fitz

page = fitz.open(sys.argv[1])[3]
D = page.get_drawings()


def grid(d):
    ys = sorted({round(it[1].y, 3) for it in d['items'] if it[0] == 'l' and abs(it[1].y - it[2].y) < 1e-6})
    return ys


gA = grid(D[4]); gB = grid(D[0])
print('panel A grid y', gA); print('panel B grid y', gB)
# panel A: 6 grid lines 0..500
zeroA, topA = max(gA), min(gA)
unitA = (zeroA - topA) / 500
catsA = ['AT transitions', 'AT transversions', 'CG transitions', 'CG transversions', 'CpG transitions',
         'CpG transversions', 'indels', 'overall BMR']
barsA = sorted([d['rect'] for d in D[5:13]], key=lambda r: r.x0)
valsA = [(zeroA - r.y0) / unitA for r in barsA]
for c, v in zip(catsA, valsA):
    print('A %-18s %.3f per Mb as labelled' % (c, v))
zeroB, topB = max(gB), min(gB)
unitB = (zeroB - topB) / 8
genes = ['TP53', 'BRCA1', 'CSMD3', 'NF1', 'CDK12', 'FAT3', 'GABRA6', 'BRCA2', 'LRRC7', 'DUSP19', 'USH2A', 'RB1']
series = {}
for idx, name in ((1, 'convolution'), (2, 'LRT'), (3, 'Fisher')):
    rs = sorted([it[1] for it in D[idx]['items'] if it[0] == 're'], key=lambda r: r.x0)
    series[name] = [(zeroB - r.y0) / unitB for r in rs]
for i, g in enumerate(genes):
    print('B %-7s CT %.4f  LRT %.4f  FCPT %.4f' % (g, series['convolution'][i], series['LRT'][i], series['Fisher'][i]))
import json
json.dump({'A': dict(zip(catsA, valsA)), 'B': {g: [series[k][i] for k in ('convolution', 'LRT', 'Fisher')]
                                               for i, g in enumerate(genes)}}, open('fig2_values.json', 'w'), indent=1)
