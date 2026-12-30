"""Karapetis et al., NEJM 2008, DOI 10.1056/NEJMoa0804385.
Tables 1-2, text on pp. 1757-64 and figures' first risk counts. Python 3.9+.
Run with python tables.py. Uses aggregate results only. No external packages.
"""
from math import comb, erfc, exp, hypot, log, pi, sqrt
from statistics import NormalDist
Z = NormalDist().inv_cdf(.975)

def fisher(a, n, b, m):
    # Fixed margins. Two-sided sum of all table probabilities no larger than observed.
    t = a+b
    def weight(k):
        return comb(n,k)*comb(m,t-k)
    w = weight(a)
    return sum(v for k in range(max(0,t-m),min(t,n)+1) if (v:=weight(k))<=w)/comb(n+m,t)

def chi(a,b,yates=False):
    # 2 x k Pearson, no continuity correction except where marked.
    assert len(a)==len(b)
    n,m=sum(a),sum(b)
    stat=0.
    for x,y in zip(a,b):
        ex=(x+y)*n/(n+m)
        ey=(x+y)*m/(n+m)
        d=max(0.,abs(x-ex)-(.5 if yates else 0.))
        stat+=d*d*(1/ex+1/ey)
    # Chi-square survival via the gamma recurrence for df 1,2,3.
    z=stat/2
    return {1:erfc(sqrt(z)),2:exp(-z),3:erfc(sqrt(z))+2*sqrt(z/pi)*exp(-z)}[len(a)-1]

# Table 1 (p. 1760). Each tuple is (all, cetuximab, supportive care).
mutations=[
('G12A',(11,7,4),(6.4,8.3,4.6)), ('G12C',(9,6,3),(5.3,7.1,3.4)),
('G12D',(61,28,33),(35.7,33.3,37.9)),('G12R',(2,1,1),(1.2,1.2,1.1)),
('G12S',(17,7,10),(9.9,8.3,11.5)),('G12V',(48,28,20),(28.1,33.3,23.0)),
('G13A',(1,0,1),(.6,None,1.1)),('G13C',(1,0,1),(.6,None,1.1)),
('G13D',(20,7,13),(11.7,8.3,14.9)),('G13V',(1,0,1),(.6,None,1.1))]
totals=[sum(v) for v in zip(*(x for g,x,p in mutations))]
print('Table 1 mutation event totals',totals,'patient totals',[164,81,83])
assert totals==[171,84,87] and [t-n for t,n in zip(totals,[164,81,83])]==[7,3,4]
count=0
for g,(a,c,b),percents in mutations:
    assert a==c+b
    for x,n,p in zip((a,c,b),totals,percents):
        if p is None:
            assert x==0
        else:
            assert round(100*x/n,1)==p
            count+=1
print('Printed Table 1 percentages matching event denominators',count)
print('Assayed, mutated overall, treated, control (%)',*[f'{100*x/n:.5f}' for x,n in
      [(394,572),(164,394),(81,198),(83,196)]])
print('Integer numerators that round to 42.3% of 394',
      [x for x in range(395) if round(100*x/394,1)==42.3])

# Table 2 (p. 1761). Vectors give total, mutated, wild-type counts and percentages.
# Single-category rows have an implicit complement. P=.57 accompanies continuous age.
groups=[
 ('Age below 65 and 65+',None,[
 (335,99,133,58.6,60.4,57.8),(237,65,97,41.4,39.6,42.2)]),
 ('Sex F M',.20,[(204,63,74,35.7,38.4,32.2),(368,101,156,64.3,61.6,67.8)]),
 ('ECOG 0 1 2',.70,[(136,34,56,23.8,20.7,24.3),(302,94,127,52.8,57.3,55.2),(134,36,47,23.4,22.,20.4)]),
 ('Primary colon rectum both',.41,[(332,108,137,58.,65.9,59.6),(133,32,50,23.3,19.5,21.7),(107,24,43,18.7,14.6,18.7)]),
 ('Radiotherapy',.53,[(202,50,77,35.3,30.5,33.5)]),
 ('Adjuvant therapy',.79,[(211,57,83,36.9,34.8,36.1)]),
 ('Regimens 1-2 3 4 5+',.70,[(104,27,46,18.2,16.5,20.),(217,69,86,37.9,42.1,37.4),
 (159,46,63,27.8,28.,27.4),(92,22,35,16.1,13.4,15.2)]),
 ('TS inhibitor',None,[(572,164,230,100.,100.,100.)]),
 ('Irinotecan',.12,[(550,161,219,96.2,98.2,95.2)]),
 ('Oxaliplatin',.06,[(559,163,222,97.7,99.4,96.5)]),
 ('Liver',.38,[(463,129,189,80.9,78.7,82.2)]),
 ('Lung',.57,[(368,98,144,64.3,59.8,62.6)]),
 ('Nodes',.25,[(247,64,103,43.2,39.,44.8)]),
 ('Ascites',.50,[(86,23,38,15.,14.,16.5)]),
 ('Sites 1 2 3 4+',.27,[(93,27,40,16.3,16.5,17.4),(153,45,63,26.7,27.4,27.4),
 (173,42,75,30.2,25.6,32.6),(153,50,52,26.7,30.5,22.6)]),
 ('Assignment drug care',.77,[(287,81,117,50.2,49.4,50.9),(285,83,113,49.8,50.6,49.1)])]

npct=nptest=0
pvals=[]
print('\nTable 2. Primary P comparison mutated vs wild type. Selection P compares typed vs untyped.')
for name,p,rows in groups:
    denom=(572,164,230)
    for r in rows:
        assert [round(100*x/n,1) for x,n in zip(r,denom)]==list(r[3:]),(name,r)
        npct+=3
    cols=list(zip(*rows))[:3]
    if len(rows)==1:
        cols=[(x[0],n-x[0]) for x,n in zip(cols,denom)]
    assert tuple(map(sum,cols))==denom
    if name=='TS inhibitor':
        continue
    alln,m,w=cols
    typed=[a+b for a,b in zip(m,w)]
    untyped=[x-y for x,y in zip(alln,typed)]
    assert sum(untyped)==178 and min(untyped)>=0
    test=chi(m,w)
    if p is not None:
        if round(test,2)==p:
            nptest+=1
        else:
            assert name.startswith('ECOG')
            print('ECOG P rounded once',round(test,2),'via 4 decimals','0.6950 to 0.70 using round-half-up','printed',p)
    pvals.append(chi(typed,untyped))
    print(f'{name:<27} printed={str(p):<4} Pearson={test:.6f} selection={pvals[-1]:.6f}',typed,untyped)
print('Table 2 matching percentages',npct,'categorical P matching direct rounding',nptest,'of',sum(p!=None for name,p,rows in groups))
print('Retrieval comparisons',len(pvals),'smallest Holm P',min(1,len(pvals)*min(pvals)))
a,n,b,m=245,394,87,178
print('Exploratory colon-only vs all others typed vs untyped %',
      100*a/n,100*b/m,'diff pp',100*(a/n-b/m),'Fisher P',fisher(a,n,b,m))
print('Mutation prevalence extremes if no or all untyped patients positive',
      164/572,(164+178)/572)
print('Published totals minus initial OS/PFS risk labels, mutant drug/care then wild drug/care',
      [x-y for x,y in zip((81,83,117,113),(75,76,110,105))])

# pp. 1760 and 1762. Percentages identify counts if all assigned typed patients were evaluated.
for name,n,p in [('Response WT',117,12.8),('Response mutant',81,1.2),
                 ('Rash WT',117,94.9),('Rash mutant',81,84.)]:
    print(name, [x for x in range(n+1) if round(100*x/n,1)==p], 'of',n)
for name,a,n,b,m in [('Rash WT vs mutant on drug',111,117,68,81),
                     ('Response WT vs mutant on drug',15,117,1,81),
                     ('Response drug vs care in WT',15,117,0,113),
                     ('Response drug vs care in mutant',1,81,0,83)]:
    print(name,'Fisher P',fisher(a,n,b,m),'Yates P',chi([a,n-a],[b,m-b],True))

# Summary-level interaction check, treating estimates in disjoint KRAS strata
# as independent. Approximate 95% CIs use printed widths and normal limits.
# This cannot exactly reproduce the authors' single Cox model or Wilcoxon tests.
print('\nApproximate contrasts of treatment effects by genotype. Estimate, CI, P')
for name,w,l,h,m,L,H in [('OS',.55,.41,.74,.98,.70,1.37),
                         ('PFS',.40,.30,.54,.99,.73,1.35)]:
    d=log(w/m)
    se=hypot(log(h/l),log(H/L))/(2*Z)
    print(name,*[f'{v:.8f}' for v in (exp(d),exp(d-Z*se),exp(d+Z*se),erfc(abs(d)/se/sqrt(2)))])
for name,a,b,w,l,h,A,B,m,L,H in [
    ('QoL week 8',3.2,-7.7,10.9,4.2,17.6,-4.7,-9.6,4.9,-4.2,14.0),
    ('QoL week 16',-.2,-18.1,17.9,7.6,28.2,-9.5,-13.9,4.4,-9.2,17.9)]:
    assert round(a-b,1)==w and round(A-B,1)==m
    d=w-m
    se=hypot(h-l,H-L)/(2*Z)
    print(name,*[f'{v:.5f}' for v in (d,d-Z*se,d+Z*se,erfc(abs(d)/se/sqrt(2)))])


# Sensitivity to rounding of the published 2008 intervals. Allow every printed
# number to vary independently by 0.005. This includes combinations which a
# single model cannot produce, so the ranges are deliberately conservative.
from itertools import product
for name,printed in [('OS',(.55,.41,.74,.98,.70,1.37)),('PFS',(.40,.30,.54,.99,.73,1.35))]:
    vals=[]
    for edge in product([-.005,.005],repeat=6):
        w,l,h,m,L,H=[x+y for x,y in zip(printed,edge)]
        z=abs(log(w/m))*(2*Z)/hypot(log(h/l),log(H/L))
        vals.append(erfc(z/sqrt(2)))
    print(name,'range of approximate interaction P from rounding alone',min(vals),max(vals))
# Application of 42.3% to different populations in Ontario HTA Tables 3, 4 and Appendix 2.
for n,x in [(198,81),(196,83),(394,164)]:
    print('N',n,'actual count',x,'actual %',100*x/n,'numerators giving 42.3%', [a for a in range(n+1) if round(100*a/n,1)==42.3])
# Comparison with an example in a manufacturer manual, not the original lab record.
print('Reported nucleotide units vs manual if total or per nucleotide',300/(4*.2),300/.2)
