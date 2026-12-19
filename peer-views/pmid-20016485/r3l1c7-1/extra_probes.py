"""Extra table probes (S1 zygosity re-labels, X one-copy heterozygous labels, S2 evaluated counts).
usage: python extra_probes.py <src dir>
"""
import sys, os, collections
import xlrd

D = sys.argv[1]
def sh(i):
    return xlrd.open_workbook(os.path.join(D, f'pub{i}.xls')).sheet_by_index(0)
def chrom(v):
    return str(int(v)) if isinstance(v, float) else str(v)
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def orient(r, a):
    return r + '>' + a if r in 'CT' else COMP[r] + '>' + COMP[a]

s1 = sh(1)
R = [s1.row_values(r) for r in range(1, s1.nrows)]
lab = [v for v in R if str(v[7]).strip()]
chg = [v for v in lab if v[4] != str(v[7]).lower()]
print('S1 rows with a validation zygosity', len(lab), '; label changes', len(chg),
      '; het->hom', sum(1 for v in chg if v[4] == 'het' and str(v[7]).lower() == 'hom'))
print('  changes by status', dict(collections.Counter(v[6] for v in chg)))
lo, hi = 144101324, 247165315
q = [v for v in R if chrom(v[0]) == '1' and lo <= v[1] <= hi and v[6] in ('SOMATIC', 'UNCONFIRMED')]
print('1q resolved new checks', len(q), '; zygosity label changes', sum(1 for v in q if str(v[7]).strip() and v[4] != str(v[7]).lower()))

s5 = sh(5)
seg = [s5.row_values(r) for r in range(1, s5.nrows)]
x1 = [(int(v[1]), int(v[2])) for v in seg if chrom(v[0]) in ('X', '23') and float(v[4]) == 1.0]
het = [v for v in R if chrom(v[0]) in ('X', '23') and v[4] == 'het' and any(a <= v[1] <= b for a, b in x1)]
PAR1_END, PAR2_START = 2709520, 154584238  # hg18 chrX pseudoautosomal boundaries (UCSC hg18 description)
nonpar = [v for v in het if PAR1_END < v[1] < PAR2_START]
print('X one-copy segments', len(x1), '; het labels inside', len(het), '; outside PARs', len(nonpar),
      '; C>T among them', sum(1 for v in nonpar if orient(v[2], v[3]) == 'C>T'),
      '; status', dict(collections.Counter(v[6] for v in nonpar)))

s2 = sh(2)
S2 = [s2.row_values(r) for r in range(1, s2.nrows)]
ev = [v for v in S2 if v[7] != 'N/A']
print('S2 evaluated (status not N/A)', len(ev), '; excluding REAL SOMATIC UNKNOWN', sum(1 for v in ev if 'UNKNOWN' not in v[7]),
      '; somatic', sum(1 for v in ev if v[7] == 'SOMATIC'), f'({66/182:.1%} of printed 182)')
