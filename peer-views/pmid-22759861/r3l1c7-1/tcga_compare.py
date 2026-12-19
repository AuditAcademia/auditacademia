"""Independent rebuild of the TCGA comparisons (r3l1c7-2 checks 7.3, 7.5, 7.6, 1.7) and Table 2 checks (6.17).
Written without reading the report's rate_check.py. Inputs are transcribed below from:
  - doc_revisions.py output of TCGA Methods S2 (s2.doc, SHA-256 3908dba5...), deleted revisions removed;
  - fig2_values.json from fig2_extract.py (Dees et al. Figure 2A/2B vector bars);
  - Dees et al. Table 2 and Results text (p. 1591), read from the supplied PDF.
Usage: python tcga_compare.py fig2_values.json entries.tsv
"""
import sys, json, math, csv
from collections import Counter

fig = json.load(open(sys.argv[1]))
# Table S2.2a (Method 1 = MuSiC), per base; inserted values (deleted alternatives in brackets for sensitivity)
s22a = {'AT transitions': (3.86e-7, 3.86e-7), 'AT transversions': (5.38e-7, 5.38e-7), 'CG transitions': (6.29e-7, 6.30e-7),
        'CG transversions': (1.33e-6, 1.33e-6), 'CpG transitions': (4.72e-6, 4.72e-6), 'CpG transversions': (1.47e-6, 1.47e-6),
        'indels': (8.92e-8, 9.08e-8), 'overall BMR': (1.74e-6, 1.74e-6)}
print('Figure 2A bar (labelled per Mb) vs TCGA S2.2a x 1e6 (per Mb)')
xs, ys = [], []
for k, (ins, dele) in s22a.items():
    bar = fig['A'][k]
    print('  %-18s bar %8.3f  TCGA %.4f/Mb  ratio %.2f  (deleted-revision value ratio %.2f)  bar/100 - TCGA = %+.4f'
          % (k, bar, ins * 1e6, bar / (ins * 1e6), bar / (dele * 1e6), bar / 100 - ins * 1e6))
    xs.append(ins * 1e6); ys.append(bar)
slope = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)
print('  least-squares slope through zero %.2f; ratio range %.2f..%.2f' % (
    slope, min(y / x for x, y in zip(xs, ys)), max(y / x for x, y in zip(xs, ys))))

# Table S2.3a: gene: (Fisher p, LR p, CT p, Fisher FDR, LR FDR, CT FDR)
s23a = {'TP53': (0, 0, 0, 0, 0, 0), 'BRCA1': (2.62e-5, 6.83e-7, 7.62e-8, .2648, .0069, .0008),
        'CSMD3': (1.40e-4, 9.66e-5, 1.05e-6, .9450, .0886, .0071), 'NF1': (4.47e-4, 1.40e-4, 3.05e-6, 1, .0914, .0154),
        'CDK12': (8.05e-4, 4.21e-5, 5.77e-6, 1, .0784, .0233), 'FAT3': (6.79e-4, 1.24e-4, 8.06e-6, 1, .0914, .0236),
        'TTN': (1.00e-2, 2.61e-2, 8.20e-6, 1, .2257, .0236), 'GABRA6': (7.56e-3, 2.10e-4, 4.68e-5, 1, .0914, .1181),
        'BRCA2': (4.78e-3, 2.40e-4, 6.36e-5, 1, .0914, .1426)}
sel = [g for g, v in s23a.items() if v[5] < .15 and (v[3] < .15 or v[4] < .15)]
print('\nS2.3a rule (CT FDR<.15 and (Fisher FDR<.15 or LR FDR<.15)) selects %d: %s' % (len(sel), sel))
print('  selected genes where Fisher FDR fails (<.15 false):', [g for g in sel if not s23a[g][3] < .15])
print('  excluded:', [g for g in s23a if g not in sel], s23a['TTN'][3:])
s23b = ['TP53', 'BRCA1', 'NF1', 'FAT3', 'GABRA6', 'RB1', 'CSMD3', 'BRCA2', 'CDK12']
print('  S2.3b (MutSig) genes:', s23b, '| S2.3a-selected all in S2.3b:', set(sel) <= set(s23b), '| extra:', set(s23b) - set(sel))
fig2b = list(fig['B'])
print('  Figure 2B genes not in S2.3a or S2.3b:', [g for g in fig2b if g not in s23a and g not in s23b])

print('\nFigure 2B bar heights vs -log10(TCGA S2.3a p) [CT, LRT, FCPT]')
diffs = []
for g in fig2b:
    if g in s23a and g != 'TP53':
        f, lr, ct = s23a[g][:3]
        exp = [-math.log10(ct), -math.log10(lr), -math.log10(f)]
        d = [b - e for b, e in zip(fig['B'][g], exp)]
        diffs += [abs(x) for x in d]
        print('  %-7s bars %s  expected %s  diff %s' % (g, [round(x, 3) for x in fig['B'][g]], [round(x, 3) for x in exp],
                                                     [round(x, 4) for x in d]))
diffs.sort()
print('  comparable bars %d, max |diff| %.4f, median |diff| %.5f' % (len(diffs), diffs[-1], (diffs[len(diffs) // 2 - 1] + diffs[len(diffs) // 2]) / 2 if len(diffs) % 2 == 0 else diffs[len(diffs) // 2]))
print('  TP53 bars (all three equal):', [round(x, 3) for x in fig['B']['TP53']], '-> axis top region; TCGA prints 0.00E+00')

# PIK3CA in TCGA public event table
rows = list(csv.reader(open(sys.argv[2], encoding='latin-1'), delimiter='\t'))
hdr = rows[1]
pk = [r for r in rows[2:] if r and r[0] == 'PIK3CA']
print('\nPIK3CA rows in TCGA event table:', len(pk), Counter(r[hdr.index('Variant_Classification')] for r in pk))

# Dees Table 2 vs Results text (without TP53), raw P values
text = {'hsa04000': 4.36e-91, 'hsa04080': 2.5e-11, 'hsa04020': 4.9e-8}
tab = {'hsa04000': 4.36e-90, 'hsa04080': 1.11e-23, 'hsa04020': 4.24e-14}
print('\nTable 2 vs text (P without TP53):', {k: (text[k], tab[k], round(math.log10(text[k] / tab[k]), 2)) for k in text})
