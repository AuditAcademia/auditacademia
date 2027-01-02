"""Audit of Schwiter et al., Genet Med. 2023;25:100949, Tables 1 and 3.
https://doi.org/10.1016/j.gim.2023.100949
https://www.gimjournal.org/article/S1098360023009620/pdf#page=9
The exact tests use integer fixed-margin probabilities with probability ordering.
Python 3, standard library. Rows from the publisher HTML and indexed PDF.
The clinical polyposis and adenoma rows are separate outcomes. The latter
uses the binary threshold in the methods and excludes missing colonoscopies.
Counts and unlinked sorted ages only. Scenarios do not identify the authors' code.
"""
from math import comb, log, sqrt, erfc
from fractions import Fraction as F
from itertools import product
from statistics import median, mean

def exact(events, totals):
    n = sum(totals)
    k = sum(events)
    def weight(x):
        w = 1
        for t, e in zip(totals, x):
            w *= comb(t, e)
        return w
    observed = weight(events)
    den = comb(n, k)
    assert 0 < observed <= den
    total = tail = 0
    for first in product(*(range(min(t, k)+1) for t in totals[:-1])):
        last = k - sum(first)
        if 0 <= last <= totals[-1]:
            w = weight((*first, last))
            total += w
            if w <= observed:
                tail += w
    assert total == den
    return F(tail, den)

def row(title, a, n, b, m, printed):
    p = exact([a,b],[n,m])
    if printed.startswith('.') and ' IF' not in title:
        places=len(printed)-1
        assert f'{float(p):.{places}f}' == '0'+printed
    print(f'{title:38} {a:2}/{n:<2} vs {b:2}/{m:<2}  {printed:>7}  {float(p):.12g}')
    return p

print("Comparisons from Table 3. Rightmost columns are reported p, recalculated p.")
p=row('All vs controls, clinical polyposis',2,24,0,48,'<.0001')
assert p==F(23,213)
row('All vs controls, >=10 adenomas',2,22,0,25,'.21')
row('All vs controls, colectomy',3,24,0,48,'.034')
row('All vs controls, any cancer',5,24,2,48,'.037')
row('Classic vs clinical FAP, polyposis',2,6,22,24,'.007')
row('Classic vs clinical FAP, >=10 adenomas',2,5,11,13,'.099')
row('Classic vs clinical FAP, colectomy',1,6,19,24,'.009')
row('Classic vs clinical FAP, any cancer',1,6,9,24,'.63')
row('Classic vs clinical FAP, CRC',0,6,5,24,'.55')
row('Classic vs clinical FAP, thyroid',1,6,2,24,'.50')
row('Classic vs clinical FAP, extracolonic',1,6,2,24,'.50')
row('Attenuated vs matched, colectomy',2,18,0,36,'.11')
# The attenuated controls' cancer count is not given separately.
for ctrl in range(3):
    row('Attenuated vs matched, cancer IF',4,18,ctrl,36,'.09')
print('\nSensitivity checks. These are alternative analyses only.')
row('If denominators were 22 and 25',2,22,0,25,'--')
row('All vs clinical FAP',2,24,22,24,'--')
row('Clinical FAP vs controls',22,24,0,48,'--')
print('Three-group Fisher-Freeman-Halton',float(exact([2,0,22],[24,48,24])))
print('Two independent discordant 1:2 sets, upper tail',F(1,3)**2)
print('Fixed margins, event count X=0,1,2', [comb(24,x)*comb(48,2-x) for x in range(3)],'out of',comb(72,2))
bound=min((F(comb(n,2),comb(n+m,2)),n,m) for n in range(2,25) for m in range(1,49))
print('Minimum observed mass when 2 and 0 events retained:',bound, float(bound[0]))
assert bound==(F(1,1225),2,48)
assert bound[0]>F(1,10000)
prob=F(1,36)
print('Max null probability for this pair of binomial counts',float(comb(24,2)*prob**2*(1-prob)**70))
g=2*sum(obs*log(obs/exp) for obs,exp in [(2,2/3),(22,70/3),(48,140/3)])
for label,val in [('Pearson',144/35),('Likelihood ratio',g)]:
    print(label,val,erfc(sqrt(val/2)))
print('Adenoma categories [0,1-9,10-100,>100] from subgroups and printed overall')
attenuated=[8,9,0,0]
classic=[2,1,1,1]
print([a+b for a,b in zip(attenuated,classic)], [11,9,1,1])
print('Both versions still have 20 below 10 and 2 at or above 10.')
assert [sum(z) for z in zip(attenuated, classic)] == [10, 10, 1, 1]

# Grouped as in Table 1. EHR column includes ages marked as deceased.
disclosure = ([27,36,38,39,40,57], [39,39,40,42,42,43,53,55,56,59,60,63,65,66,69,72,83,83])
review = ([28,39,40,40,42,58], [43,43,43,44,44,45,54,59,60,61,63,66,67,68,70,73,83,86])
for time, (classic, attenuated) in [('APC result', disclosure), ('EHR review', review)]:
    assert len(classic)==6 and len(attenuated)==18
    for group, ages in [('all', classic+attenuated), ('classic', classic), ('attenuated', attenuated)]:
        mid = len(ages)//2
        print(time, group, 'middle ages', sorted(ages)[mid-1:mid+1],
              'median', median(ages), 'mean', round(mean(ages), 4), 'range', min(ages), max(ages))
assert median(sum(disclosure, [])) == 54 and median(disclosure[0]) == 38.5
assert median(sum(review, [])) == 56 and median(review[0]) == 40
print('Table 3 current age gives 55.5 overall, classic range 28-57 and attenuated 42-86.')
print('Current age may refer to a different date than age at EHR review.')
print('Table 1 column sensitivity only, replacing the classic maximum of 58 with 57:',
      median([57 if x==58 else x for x in sum(review, [])]))
