"""Jackson 2001, Table 1 and Figure 3. Python 3.10+, no dependencies.
Transcription from pp. 3245–3247. Synthetic cases are logical witnesses only.
No published animals were reconstructed, and no authors' p-value was reported.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, log10, sqrt
from statistics import mean, median, stdev
from pathlib import Path
import csv

def export(name, rows):
    with Path(name).open('w',encoding='utf-8',newline='') as out:
        csv.writer(out,delimiter='\t',lineterminator='\n').writerows(rows)

# Table 1 in order. The ratio of the two printed exposure levels is 10.
summary=[(6,87.5,253),(5,539,168)]
m0,m1=[r[1] for r in summary]
print('Table 1: difference, ratio, proportional prediction, shortfall (%)')
print(m1-m0,m1/m0,10*m0,round(100*(1-m1/(10*m0)),2))
print('Log10 span of four levels:',log10(10**8/10**5))
assert F(539,1)/F(87.5)==F(154,25)
time=[(2,5),(6,14),(12,5),(16,3)]
print('Sum of time group sizes, six-week difference vs Table 1:',sum(n for t,n in time),time[1][1]-sum(n for n,m,s in summary))
# Worst-case bounds, assuming rounded conventional SD. If mean > median at
# least half of observations lie at/below the median, and vice versa.
# A split into k and n-k contributes at least k*n/(n-k)*(mean-median)^2
# to the total squared deviations. k >= n/2. Population SD bounds the gap.
for sample in (True,False):
    bound=[(s+.5)*sqrt((n-int(sample))/n) for n,m,s in summary]
    print('SD convention', 'sample' if sample else 'population',
          'lower-group mean at most %.6f, higher-group mean at least %.6f' % (m0+bound[0],m1-bound[1]))
    assert m0+bound[0]<m1-bound[1]

# Two hypothetical completions with identical means AND identical SDs across
# scenarios. Check with integer sums, using ordinary sample SD and rounding.
low=(10,30,80,95,420,626)
hi=[(407,491,539,587,851),(427,439,539,635,835)]
assert len({(sum(x),sum(t*t for t in x)) for x in hi})==1
for x,(n,m,s) in [(low,summary[0])]+[(h,summary[1]) for h in hi]:
    assert len(x)==n and median(x)==m and abs(stdev(x)-s)<.5
    assert min(x)>=0 and all(isinstance(a,int) for a in x)
def ranktest(a,b):
    # U counts wins for b. Exact two-sided permutation tail includes equality.
    assert len(set(a+b))==len(a+b)
    u=sum(y>x for x in a for y in b)
    center=F(len(a)*len(b),2)
    N=len(a)+len(b)
    def us(ranks):
        return sum(ranks)-len(b)*(len(b)+1)//2
    k=sum(abs(us(rr)-center)>=abs(u-center)
          for rr in combinations(range(1,N+1),len(b)))
    # independent enumeration of actual labels using direct pair comparisons
    alt=0
    for group in combinations(a+b,len(b)):
        rest=set(a+b)-set(group)
        alt+=abs(sum(y>x for y in group for x in rest)-center)>=abs(u-center)
    assert k==alt
    return u,k,comb(N,len(b))
rows=[['synthetic_only','first_group','second_group','mean_1','mean_2','sample_sd_1','sample_sd_2','U_second','extreme','allocations','two_sided_p']]
for label, y in zip('AB',hi):
    u,k,n=ranktest(low,y)
    rows.append([label,','.join(map(str,low)),','.join(map(str,y)),mean(low),mean(y),stdev(low),stdev(y),u,k,n,k/n])
    print('Hypothetical',label,'U',u,'tail',k,'/',n,'=',round(k/n,8))
assert rows[1][-1]>.05>rows[2][-1]
export('examples.tsv',rows)

# Exact order statistic interval coverage under IID continuous observations
# for the median between the smallest and largest observation.
# For discrete distributions with ties the bound is conservative.
print('Min-to-max median coverage for n=5 and n=6:',[float(1-2*F(1,2)**n) for n in (5,6)])
