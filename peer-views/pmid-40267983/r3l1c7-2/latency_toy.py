"""ILLUSTRATIVE identifiability calculation, not an estimate from study data.
Question: can a CONSTANT exposure prevalence (no birth-cohort rise) still yield a case-only age skew like the observed 14/27 (<40) vs 45/290 (70+)?
Assumptions (all hypothetical): onset age ~ Normal(mu, sd) for unexposed; exposed onset = unexposed onset - delta; relative lifetime risk R.
Cases are all people who develop disease; exposed fraction among cases in an age band is
   p*R*P_E(band) / ( p*R*P_E(band) + (1-p)*P_N(band) ).
"""
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
mu, sd = 67.0, 11.0                     # hypothetical unexposed onset distribution
obs_y, obs_o, obs_all = 14/27, 45/290, 169/802
print("observed exposed share: <40 %.3f, 70+ %.3f, ratio %.2f, overall %.3f"%(obs_y,obs_o,obs_y/obs_o,obs_all))
def band(m,lo,hi): return norm.cdf(hi,m,sd)-norm.cdf(lo,m,sd)
def shares(p,delta,R):
    out=[]
    for lo,hi in [(0,40),(70,200)]:
        e=p*R*band(mu-delta,lo,hi); n=(1-p)*band(mu,lo,hi); out.append(e/(e+n))
    allE=p*R; allN=(1-p); overall=allE/(allE+allN)
    return out[0],out[1],overall
print("\n delta  R   p(set so overall=%.3f)  share<40  share70+  ratio(<40 / 70+)"%obs_all)
for R in (1.0,):
    for delta in (5,10,15,20):
        p=brentq(lambda p: shares(p,delta,R)[2]-obs_all,1e-6,0.999)
        y,o,_=shares(p,delta,R)
        print(" %4d %4.1f   %.3f                  %.3f     %.3f    %.2f"%(delta,R,p,y,o,y/o))
print("\nTakeaway: with equal lifetime risk and constant prevalence, an earlier onset in the exposed alone produces a case-only age gradient; under these assumed Normal tails a ~5-year shift already gives ~3.4. Tail shape drives the size, so this shows only that a case-only gradient cannot separate rising exposure from earlier onset. It is not an estimate.")
g=np.load("fig4c_age_group.npy"); age,grp=g[:,0],g[:,1]
pos=grp>=2
print("\nObserved in Fig 4c (n=800): median age signature+ %.1f vs signature- %.1f ; mean %.2f vs %.2f"%(np.median(age[pos]),np.median(age[~pos]),age[pos].mean(),age[~pos].mean()))

