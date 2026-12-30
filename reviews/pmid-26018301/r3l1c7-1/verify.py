"""Fontaine et al. 2015, Tables 1 to 3. Python 3. No network or source files required."""
from math import comb
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
# Table 1, p.228. Paper label positive/negative is the column, test call the row.
# Tuple order TP, FP, FN, TN. These are agreements with labels.
counts = {"Culture": (17,2,0,7), "qPCR": (32,1,4,40), "Gram": (19,2,1,30)}
printed = {"Culture":[100,78,89,100,92], "qPCR":[89,98,97,91,94], "Gram":[95,94,90,97,94]}
names = ["Sensitivity","Specificity","PPV","NPV","Accuracy"]


def export(file, header, rows):
    with (HERE / file).open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def lower(k,n):
    # Invert P(X>=k) = .025. Reflect for upper Clopper-Pearson endpoint.
    if not k:
        return 0.
    l,h = 0.,1.
    for _ in range(65):
        p = (l+h)/2
        tail = sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))
        if tail < .025:
            l = p
        else:
            h = p
    return (l+h)/2


metrics, paired, mixes = [], [], []
for assay,(a,b,c,d) in counts.items():
    parts = [(a,a+c),(d,b+d),(a,a+b),(d,c+d),(a+d,a+b+c+d)]
    for name,(k,n),pct in zip(names,parts,printed[assay]):
        assert round(100*k/n)==pct
        metrics.append((assay,name,k,n,pct,round(100*k/n,5),
                        round(100*lower(k,n),5),round(100*(1-lower(n-k,n)),5)))
    # Hypothetical subsets sharing all culture records within label. All retained
    # and leftover cell counts must be nonnegative. No pairing is asserted.
    for hits in range(18):
        for clears in range(10):
            subset = (hits,9-clears,17-hits,clears)
            left = tuple(x-y for x,y in zip(counts[assay],subset))
            if min(left)>=0:
                paired.append((assay,*subset,*left,hits+clears,round(100*(hits+clears)/26,5)))
    for p in (.2,.5,.8):
        mixes.append((assay,p,round(100*(p*a/(a+c)+(1-p)*d/(b+d)),5)))
for assay,limits in zip(counts,[(24,24),(21,26),(23,26)]):
    possible = sorted(set(x[-2] for x in paired if x[0]==assay))
    assert possible==list(range(limits[0],limits[1]+1))
    print(assay,"possible correct on 26 if nested",possible)
export("metrics.csv","test metric numerator denominator printed_pct computed_pct independent_low95_pct independent_high95_pct",metrics)
export("overlap.csv","test TP26 FP26 FN26 TN26 remainingTP remainingFP remainingFN remainingTN correct26 percent26",paired)
export("mix.csv","test assumed_reference_positive_fraction projected_agreement_pct",mixes)
# What if k of the seven negative cultures were actually misses? Leave the rest
# of the culture labels alone. No assertion that any result is wrong.
export("scenarios.csv","assumed_hidden_positives sensitivity_pct NPV_pct accuracy_pct",
       [(k,round(1700/(17+k),4),round(100*(7-k)/7,4),round(100*(24-k)/26,4)) for k in range(8)])
sources = 8+23+26
assert sources==57 and sum(counts["qPCR"])-sources==20
# Table 3 (slides, >50, <50, too numerous). Last column is not additive.
slides = [(7,7,0,3),(6,5,1,4),(6,6,0,3),(20,0,20,0)]
assert all(n==hi+lo and t<=hi for n,hi,lo,t in slides)
within = (slides[0][1]+slides[1][1],slides[3][1],slides[0][2]+slides[1][2],slides[3][2])
residual = tuple(x-y for x,y in zip(counts["Gram"],within))
assert residual==(7,2,0,10)
print("Table 3 excluding heat group, and conditional remainder if nested",within,residual)
print("If 3 independent fecal samples, exact two-sided 95% upper limit after 0/3",1-lower(3,3))
print("All 15 printed percentages reproduced.")
