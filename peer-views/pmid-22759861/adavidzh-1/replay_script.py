"""Exact arithmetic on a constructed null, independent of the R implementation."""
import itertools,math
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import csv
p=F(3333,10000)
mass=((1-p)**2,2*p*(1-p),p**2)
def binit(probs):
    buckets=defaultdict(F)
    for prob in probs:
        buckets[min(int(-math.log(prob)/.001),25000)]+=prob
    return list(buckets.values())
# Follow the snapshot's scoring rule, using rational masses to remove roundoff.
b=binit(mass)
d=b
for i in range(2,8):
    d=[x*y for x in d for y in b]
    if i<7:d=binit(d)
assert sum(d)==1
enum=[math.prod(mass[i] for i in v) for v in itertools.product(range(3),repeat=7)]
assert sum(enum)==1
total=0
with open('ct.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['ones','zeroes','number_of_vectors','probability_of_one_vector','exact_tail','snapshot_rule','null_mass_of_vectors'])
    for k in (5,6,7):
        point=mass[1]**k*mass[0]**(7-k)
        exact=sum(m for m in enum if m<=point)
        approx=sum(m for m in d if m<=point)
        n=math.comb(7,k)
        assert k>14*p and approx<F(1,100) and exact>F(1,2)
        total+=point*n
        row=[k,7-k,n,float(point),float(exact),float(approx),float(point*n)]
        print(*row)
        w.writerow(row)
print('Lower bound on null rejection at .01',float(total))
print('Point masses',list(map(float,mass)),'scores',[-math.log(v) for v in mass])
print('First histogram',list(map(float,b)))
print('Printed LRT, all deficits')
from scipy.stats import chi2
q=14*(math.log(.2)+999999*math.log1p(4/999995))
print(q,chi2.sf(q,7))
