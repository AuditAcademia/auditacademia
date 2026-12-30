"""Recompute Gharavi et al. (2017), Tables 1 and 2. No individual records assumed."""
from pathlib import Path
from math import comb, exp, log, sqrt
from itertools import product
from csv import writer
from scipy.stats import chi2_contingency, fisher_exact, binomtest

here = Path(__file__).resolve().parent
def save(name,header,rows):
    with (here/name).open("w",encoding="utf-8",newline="") as f:
        w=writer(f,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)

# Table 1. Ages 11-20,21-30,31-40,41-50,51-60,>60.
cml=[4,7,8,16,20,12]
aml=[21,32,23,12,11,4]
controls=[22,35,30,32,33,18]
cases=[x+y for x,y in zip(cml,aml)]
assert (sum(cml),sum(aml),sum(cases),sum(controls))==(67,103,170,170)
d=[x-y for x,y in zip(cases,controls)]
cross=170-sum(min(x,y) for x,y in zip(cases,controls))
assert cross==sum(max(0,v) for v in d)==8
# Linear differences in expected counts using identical probabilities by band.
# Extrema at vertices of the 6-dimensional unit cube.
extrema=[sum(a*b for a,b in zip(d,rate)) for rate in product([0,1],repeat=6)]
assert (min(extrema),max(extrema))==(-8,8)
print("Age-bin differences",d,"minimum crossing pairs",cross)
print("Over 40 in CML and AML",sum(cml[3:]),sum(aml[3:]),"over 60 combined",cases[-1])
print("Age distribution chi-square p",chi2_contingency([cases,controls]).pvalue)

# Table 2. Males and females positive for each antibody. Individual matching
# is a conditional scenario. The same sex totals are assumed ONLY in that scenario.
data={"IgG":((40,56),(30,42)),"IgM":((3,7),(1,2))}
rows,matched,bounds=[],[],[]
for name,(p,c) in data.items():
    a,b=sum(p),sum(c)
    t=[[a,170-a],[b,170-b]]
    odds,f=fisher_exact(t,alternative="two-sided")
    x=chi2_contingency(t,correction=False)
    y=chi2_contingency(t,correction=True)
    se=sqrt(sum(1/cell for row in t for cell in row))
    lo,hi=[exp(log(odds)+j*1.96*se) for j in (-1,1)]
    rows.append([name,a,b,100*a/170,100*b/170,100*(a-b)/170,odds,lo,hi,
                 x.statistic,x.pvalue,y.pvalue,f,min(1,2*x.pvalue),min(1,2*f)])
    # Exact two-sided conditional McNemar via the binomial distribution.
    allowed={0}
    for n,v,w in zip((65,105),p,c):
        allowed={old+i for old in allowed for i in range(max(0,v+w-n),min(v,w)+1)}
    for k in range(max(0,a+b-170),min(a,b)+1):
        discord=a+b-2*k
        probability=binomtest(b-k,discord,.5).pvalue
        check=min(1,2*sum(comb(discord,z) for z in range(b-k+1))/2**discord)
        assert abs(probability-check)<1e-12
        matched.append((name,k,a-k,b-k,170-a-b+k,int(k in allowed),probability))
    print(name,"both positive if sex matched",min(allowed),max(allowed),
          "first k with exact p<.05",min(row[1] for row in matched if row[0]==name and row[-1]<.05))
    # No disease x sex cross-tab is given. Enumerate possible CML counts after
    # splitting all four case sex/test cells between the two diagnoses.
    totals=(p[0],p[1],65-p[0],105-p[1])
    possible=set()
    for m,w in product(range(totals[0]+1),range(totals[1]+1)):
        if 0<=67-m-w<=sum(totals[2:]):
            possible.add(m+w)
    assert possible==set(range(max(0,a-103),min(a,67)+1))
    for k in sorted(possible):
        bounds.append([name,k,67-k,a-k,103-a+k,100*k/67,100*(a-k)/103,100*b/170])
save("pooled.csv","antibody patient_pos control_pos patient_pct control_pct difference_pp odds_ratio wald_low95 wald_high95 pearson_chi2 pearson_p yates_p fisher_p bonferroni_pearson bonferroni_fisher",rows)
save("pairing.csv","antibody both_positive patient_only control_only neither allowed_if_same_sex exact_mcnemar_p",matched)
save("splits.csv","antibody CML_pos CML_neg AML_pos AML_neg CML_pct AML_pct all_control_pct",bounds)

# The overlap of the two antibody classes is missing too. Test every possible
# count positive for either marker without assuming IgM is a subset of IgG.
either=[]
for cases_both,controls_both in product(range(11),range(4)):
    a,b=96+10-cases_both,72+3-controls_both
    prob=fisher_exact([[a,170-a],[b,170-b]],alternative="two-sided").pvalue
    either.append((cases_both,controls_both,a,b,a-b,prob))
save("either.csv","both_patient both_control either_patient either_control excess unpaired_fisher_p",either)
print("Either antibody excess and largest P",min(z[4] for z in either),max(z[4] for z in either),max(z[5] for z in either))
