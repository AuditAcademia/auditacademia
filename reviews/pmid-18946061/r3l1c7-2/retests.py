"""CO.17 aggregate comparisons. Run with Python 3.8+ in a writable folder.
No downloaded code or private participant data used. Printed subgroup HRs and
rounded confidence bounds cannot exactly refit a single interaction model.
"""
import csv, math
from statistics import NormalDist
from pathlib import Path

# Trial analysis, endpoint, mutation-negative reference HR and bounds, mutation-positive HR
# and bounds, P for the interaction as reported (no dependence on our approximation).
# Karapetis pp.1759-61, FDA P110030B pp. 41-45, Loree Results Figs. 1-2.
analyses=[
    ('2008 exon 2','OS',.55,.41,.74,.98,.70,1.37,'0.01'),
    ('2008 exon 2','PFS',.40,.30,.54,.99,.73,1.35,'<0.001'),
    ('2012 FDA kit','OS',.629,.47,.84,.911,.67,1.24,'0.0703'),
    ('2012 FDA kit','PFS',.42,.32,.56,1.12,.84,1.49,'<0.0001'),
    ('2021 KRAS vs triple negative','OS',.51,.32,.81,.86,.63,1.16,'0.067'),
    ('2021 KRAS vs triple negative','PFS',.25,.15,.41,1.03,.78,1.35,'0.0002'),
    ('2021 RAS vs triple negative','OS',.51,.32,.81,.91,.68,1.23,'0.037'),
    ('2021 RAS vs triple negative','PFS',.25,.15,.41,1.04,.79,1.37,'0.0001')
]
# 2021 triple negative means no KRAS, NRAS or BRAF V600E identified.
# The published interaction tests may compare against a different reference
# or joint baseline hazard. Keep the printed P separate.
q=NormalDist().inv_cdf(.975)
def calc(a,lo1,hi1,b,lo2,hi2):
    se=math.hypot(math.log(hi1/lo1),math.log(hi2/lo2))/(2*q)
    beta=math.log(a/b)
    return [math.exp(beta),math.exp(beta-q*se),math.exp(beta+q*se),math.erfc(abs(beta/se)/math.sqrt(2))]
def main():
    with Path('co17_retests.tsv').open('w',encoding='utf8',newline='') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow('analysis endpoint HR_neg lo_neg hi_neg HR_pos lo_pos hi_pos reported_interaction_P HR_neg_over_pos approximate_lo approximate_hi approximate_independent_P'.split())
        for row in analyses:
            out.writerow([*row,*[f'{x:.7g}' for x in calc(*row[2:-1])]])
    print('Original abstract vs Table 1', (81+83)/(198+196),83/196)
    print('2012 evaluable and missing',117+128+108+100,572-(117+128+108+100))
    # FDA p. 50 bottom panel, as printed. Lower 2x2 portion excluding no sample.
    cells=[[97,7,7],[2,1,4],[45,185,16],[33,38,137]]
    stated=[113,7,245,208]
    print('Printed lower block sums',list(map(sum,cells)),'vs stated',stated)
    print('Cells total',sum(map(sum,cells)),'stated total',572)
    print('paired calls, p.50 vs 375 on p.49',185+16+38+137)
    print('Agreement from displayed paired cells',(137+185)/376)
    print('Disagreement from displayed paired cells',(38+16)/376)
    print('Assay direction counts, first negative then positive, reverse',38,16)
    # FDA p.48 simulation, prespecified and augmented imputations for 119 lacking kit results.
    print('OS interaction P across three imputation models',.1525,.1822,.1658)
    assert sum(map(sum,cells))==572 and sum(stated)==573
    assert (185+16+38+137)==376
    print('Loree retested proportion, historical positive-only addition',242/572,84)
    assert 242-3+2+84==97+204+9+15==325
    print('Loree Table 1 classified total',242-3+2+84)
    print('Reclassified in reported directions, both ways combined',34,7,34+7)
    print('Do not add the 54 and 41 across overlapping data sets.')
if __name__=='__main__':main()
