"""Independent rebuild of the concurrent pks (Fig. 4b-d) numbers from the vector PDF. Own code; reads one PDF only."""
import hashlib, sys, numpy as np, pymupdf as fitz
from scipy.stats import fisher_exact, beta, binomtest
pdfp = "inputs/pmc.pdf"
print("PDF sha256", hashlib.sha256(open(pdfp,"rb").read()).hexdigest())
doc = fitz.open(pdfp); p = doc[7]
d = p.get_drawings()
# y calibration from the four axis tick strokes of panel c (found by explore2.py): 25,50,75,100 yr
ty = {25:332.3709, 50:302.0129, 75:271.6564, 100:241.3}
slope = (ty[25]-ty[100])/75.0          # PDF points per year
age_of = lambda y: 25 + (ty[25]-y)/slope
pts = np.array([((r["rect"].x0+r["rect"].x1)/2,(r["rect"].y0+r["rect"].y1)/2) for r in d
                if r["type"]=="fs" and r["items"][0][0]=="c" and 2.3<r["rect"].height<2.4])
assert len(pts)==800
age_raw = age_of(pts[:,1]); age = np.rint(age_raw).astype(int)
print("max |raw-int| residual (years): %.5f"%np.abs(age_raw-age).max())
# group boundaries at the empty x gaps (257-264, 289-296, 323-332)
g = np.digitize(pts[:,0],[260,293,328])   # 0:g-/pks-  1:g-/pks+  2:g+/pks-  3:g+/pks+
n = np.bincount(g); print("group sizes (g-/pks-, g-/pks+, g+/pks-, g+/pks+):", n.tolist(), " paper legend: 549 82 148 21")
assert n.tolist()==[549,82,148,21]
sigpos = g>=2; pks = (g==1)|(g==3)
a,b,c,dd = (sum(sigpos&pks), sum(sigpos&~pks), sum(~sigpos&pks), sum(~sigpos&~pks))
print("\nFig 4b table  pks+ / pks-  among signature+: %d/%d ; signature-: %d/%d"%(a,b,c,dd))
print("pks+ prevalence: sig+ %.4f (%d/%d)  sig- %.4f (%d/%d)"%(a/(a+b),a,a+b,c/(c+dd),c,c+dd))
OR,P = fisher_exact([[a,b],[c,dd]]); print("Fisher two-sided OR %.4f P %.4f"%(OR,P))
se = np.sqrt(1/a+1/b+1/c+1/dd); print("Woolf 95%% CI for OR: %.3f-%.3f"%(np.exp(np.log(OR)-1.96*se),np.exp(np.log(OR)+1.96*se)))
# under-40 stratum
for lo,hi,lab in [(0,40,"<40"),(40,50,"40-49"),(50,60,"50-59"),(60,70,"60-69"),(70,200,"70+")]:
    m=(age>=lo)&(age<hi)
    sp=sigpos[m]; k=pks[m]
    print("%-6s n=%3d  sig+ n=%3d pks+ in sig+ %2d | sig- n=%3d pks+ in sig- %2d | pks+ overall %2d/%3d (%.1f%%)"%(lab,m.sum(),sp.sum(),(sp&k).sum(),(~sp).sum(),(~sp&k).sum(),k.sum(),m.sum(),100*k.mean()))
m=age<40
sp,k=sigpos[m],pks[m]
x,y = (sp&k).sum(), sp.sum()
print("\nUnder 40: pks+ in signature+ %d/%d ; in signature- %d/%d"%(x,y,(~sp&k).sum(),(~sp).sum()))
t=[[x,y-x],[(~sp&k).sum(),(~sp).sum()-(~sp&k).sum()]]
print("Fisher under-40 (sig+ vs sig-): table",t,"P %.4f"%fisher_exact(t)[1])
# What 0/14 can and cannot say
lo,hi = beta.ppf(0.025,x,y-x+1) if x>0 else 0.0, beta.ppf(0.975,x+1,y-x)
print("Clopper-Pearson 95%% CI for pks+ in sig+ <40: 0 - %.3f"%hi)
for q,lab in [(21/169,"sig+ overall 21/169"),(82/631,"sig- overall 82/631"),(103/800,"pooled 103/800"),(0.20,"hypothetical 20%"),(0.30,"hypothetical 30%")]:
    print("P(0 of 14 pks+ | rate %.4f, %s) = %.4f ; expected positives %.2f"%(q,lab,(1-q)**14,14*q))
# power: smallest true rate for which P(0/14)<0.05
print("rate at which P(0/14)=0.05:", 1-0.05**(1/14))
# age trend of pks+ detection overall (Fig 4d): <40 vs 70+
yng=age<40; old=age>=70
t=[[pks[yng].sum(),yng.sum()-pks[yng].sum()],[pks[old].sum(),old.sum()-pks[old].sum()]]
print("\npks+ overall <40 %d/%d vs 70+ %d/%d  Fisher P %.4f"%(t[0][0],yng.sum(),t[1][0],old.sum(),fisher_exact(t)[1]))
# Same with signature+ only across age: is pks+ detection age-dependent within sig+?
for lo,hi,lab in [(0,50,"<50"),(50,200,"50+")]:
    mm=(age>=lo)&(age<hi)&sigpos
    print("sig+ ",lab, "pks+ %d/%d"%(pks[mm].sum(),mm.sum()))
np.save("fig4c_age_group.npy",np.c_[age,g])
