"""Independent vector readout of Nature pages 235 and 237. Only group statistics leave memory."""
import sys
from collections import Counter
import pymupdf as fitz
import numpy as np
from scipy.stats import fisher_exact, false_discovery_control
import statsmodels.api as sm

doc = fitz.open(sys.argv[1])
def circles(page):
    for r in page.get_drawings():
        if r["type"] == "fs" and r["items"][0][0] == "c" and 2.30 < r["rect"].height < 2.4:
            x,y,a,b = r["rect"]
            yield ((x+a)/2, (y+b)/2)
def ages(rows, y100, step, edges):
    a = np.array(rows)
    raw = 100 - (a[:,1]-y100)*25/step
    err = abs(np.rint(raw)-raw).max()
    assert err < 0.005
    print("points",len(raw),"maximum rounding residual in years",round(err,5))
    return [np.rint(raw[np.digitize(a[:,0],edges)==i]).astype(int) for i in range(len(edges)+1)]
def stats(groups):
    for a in groups:
        print("n, mean, median, age-band counts",len(a),round(a.mean(),3),np.median(a),np.histogram(a,[0,40,50,60,70,101])[0].tolist())
p3 = list(circles(doc[5]))
# Calibrate each panel at the four vertical tick marks for 25, 50, 75 and 100.
# Split the columns in the whitespace between the swarms. Never link records by patient.
pos,neg = ages([(x,y) for x,y in p3 if y<500],382.650,26.509,[494])
sites = ages([(x,y) for x,y in p3 if y>500],548.103,25.907,[443,469,493,519,544])
pk = ages(list(circles(doc[7])),241.300,30.357,[261,293,328])
assert [len(pos),len(neg)]==[169,633]
assert [len(a) for a in sites] == [17,172,61,237,91,224]
assert [len(a) for a in pk] == [549,82,148,21]
for i,a in enumerate([pos,neg]):
    assert Counter(a)==Counter(np.concatenate(sites[i::2]))
assert Counter(pos)==Counter(np.concatenate(pk[2:]))
diff = Counter(neg)-Counter(np.concatenate(pk[:2]))
assert sum(diff.values())==2
print("Fig 3d positive, negative")
stats([pos,neg])
print("Fig 3e positive, negative in proximal, distal, rectal order")
stats(sites)
print("Fig 4c genomic-/pks-, -/+, +/-, +/+")
stats(pk)
def interval(a,n,b,m):
    # Katz log-scale approximate 95% CI for a crude ratio of two independent proportions
    return np.exp(np.log((a/n)/(b/m))+np.array([-1,1])*1.96*np.sqrt(1/a-1/n+1/b-1/m))
def ratio(g,h,lo,hi):
    tab=np.array([[sum(cond(a)) for a in (g,h)] for cond in (lo,hi)])
    print("Approx. 95% interval",interval(tab[0,0],tab[0].sum(),tab[1,0],tab[1].sum()))
    rate=tab[:,0]/tab.sum(axis=1)
    print(tab.tolist(), "ratio %.6f, unadjusted Fisher P %.8g"%(rate[0]/rate[1],fisher_exact(tab).pvalue))
print("Under 40 against 70+, then strictly over 70, then under 50 against 50+")
for low,high in [(40,70),(40,71),(50,50)]:
    ratio(pos,neg,lambda a:a<low,lambda a:a>=high)
print("Fig 3a caption sensitivity for the combined endpoint only. Under 50 against strictly over 50")
print("Age 50 cases, positive and total",sum(pos==50),sum(pos==50)+sum(neg==50))
ratio(pos,neg,lambda a:a<50,lambda a:a>50)
print("Age 70 cases, positive and total",sum(pos==70),sum(pos==70)+sum(neg==70))
print("Under 40 vs 70+ for concurrent pks detection in evaluable tumours")
ratio(np.r_[pk[1],pk[3]],np.r_[pk[0],pk[2]],lambda a:a<40,lambda a:a>=70)
print("pks detection conditional on genomic + vs -",fisher_exact([[21,148],[82,549]]))
# Tightening a gene-count rule could only remove positives. Keep all denominators fixed.
# These deliberately one-sided reallocations illustrate sensitivity, never the actual read distribution.
for group in (0,1):
    for k in range([21,82][group]+1):
        a,b=21-k*(group==0),82-k*(group==1)
        p=fisher_exact([[a,169-a],[b,631-b]]).pvalue
        if p<.05:
            print("Reclassifications only among genomic",["positive","negative"][group],
                  "first Fisher P<.05 after",k,"losses",a,b,p)
            break
print("Age gaps by site. Unadjusted differences of means and ordinary two-sided t tests from linear models")
pvals=[]
for a,b in zip(sites[::2],sites[1::2]):
    fit=sm.OLS(np.r_[a,b],sm.add_constant(np.repeat([1,0],[len(a),len(b)]))).fit()
    print(round(fit.params[1],4),fit.pvalues[1])
    pvals.append(fit.pvalues[1])
print("Across 3 sites, BH",false_discovery_control(pvals))
print("Age groups by genomic signature status reconstructed from Fig 3d, distinct from pks")
union = np.histogram(pos,[0,40,50,60,70,101])[0]
nn = np.histogram(np.r_[pos,neg],[0,40,50,60,70,101])[0]
assert list(union)==[14,29,31,50,45] and list(nn)==[27,70,136,279,290]
# Whole numbers printed directly on Fig 3c, left to right by age.
sbs=np.array([9,16,27,28,29])
indel=np.array([13,27,28,46,39])
both=sbs+indel-union
assert min(both)>=0 and sum(both)==93
print("Both, SBS88 only, ID18 only, neither by age")
print(np.array([both,sbs-both,indel-both,nn-union]).T)
for label,vec in [("SBS88",sbs),("ID18",indel),("either",union),("both",both),("ID14 present",[26,68,123,242,245]),("SBS89",[1,2,2,2,2]),("SBS_M",[5,11,18,16,21])]:
    vec=np.array(vec)
    print(label,"under 40 vs 70+ ratio",round((vec[0]/nn[0])/(vec[-1]/nn[-1]),5), "under 50 vs 50+", round((vec[:2].sum()/97)/(vec[2:].sum()/705),5))
    print("   approximate 95% interval on early/late ratio",interval(vec[:2].sum(),97,vec[2:].sum(),705))
    # The .L term with a fully categorical five-level predictor corresponds to a contrast of logits.
    # Unadjusted here. Also show the different, one-parameter ordered-score model.
    w=np.arange(-2,3)
    from scipy.stats import norm
    z=np.dot(w,np.log(vec/(nn-vec)))/np.sqrt(np.dot(w*w,1/vec+1/(nn-vec)))
    p=sm.GLM(np.c_[vec,nn-vec],sm.add_constant(w),family=sm.families.Binomial()).fit().pvalues[1]
    print("   unadjusted linear contrast P %.7g, ordered-score P %.7g"%(2*norm.sf(abs(z)),p))
