"""Independent cross-checks, heterogeneity and transparent alternate weight choices."""
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.meta_analysis import combine_effects
from downstream import *
def fixed(X):
 v=[se**-2 for _,y,se in X]
 m=sum(t[1]*w for w,t in zip(v,X))/sum(v)
 return [exp(m+i/sqrt(sum(v))) for i in (0,-z,z)]
def interval(mu,se):
 return [exp(mu+j*se) for j in (0,-z,z)]
def row(a):return [round(x,2) for x in a[:3]]
overall=[[1.18,.84,1.65],[1.37,1.07,1.76],[2.06,1.23,3.45],[1.28,.96,1.69],[1.63,1.29,2.06],[1.70,1.48,1.95],[3.33,2.65,4.19]]
allstudies=[x for k,x in pools.items() if k.endswith(' all')]
assert len(allstudies)==7
for x,y in zip(allstudies,overall):assert np.max(abs(np.array(pool(x)[:3])-y))<.011
rows=[];count=0
for name,X in pools.items():
 for omit in ['none']+[x[0] for x in X]:
  a=[x for x in X if x[0]!=omit]
  if len(a)<2:continue
  _,m,se=zip(*a)
  # statsmodels can attempt square roots of unused negative variances before truncation.
  with np.errstate(invalid='ignore'): sm=combine_effects(np.array(m),np.square(se),method_re='chi2')
  idx=int(sm.tau2>0)
  # statsmodels permits negative DL tau squared. Truncate to 0 by using its fixed fit.
  with np.errstate(invalid="ignore"): limits=sm.conf_int()[idx]
  assert np.allclose(np.exp([sm.mean_effect_re if idx else sm.mean_effect_fe,*limits]),pool(a)[:3])
  count+=1
 sub=[x for x in X if x[0]!='Niu']
 if len(sub)<2:continue
 def i2(a):return 100*max(0,1-(len(a)-1)/pool(a)[-1])
 non=sum(pool([y for y in X if y!=x])[3]>=.05 for x in X)
 rows.append([name,len(X),i2(X),i2(sub),non,*fixed(X),*fixed(sub)])
write('alternatives',['analysis','k','I2','I2_after','omissions_p_ge_05','fixed','lower','upper','fixed_after','lower_after','upper_after'],rows)
print(count,'independent statsmodels checks')
# Weight cap at the most optimistic 33 deaths in ordinary binary Cox inference.
# Allow wider rounding in both endpoints and the alternate Wang upper bound in Table 1.
for low,high in [(1.02,2.68),(1.28,2.61)]:
 assert log((high+.005)/(low-.005))/3.92<2/sqrt(33)
for X in [C,E]:
 print('SE floor sensitivity',pool([(n,y,max(se,2/sqrt(33)) if n=='Niu' else se) for n,y,se in X])[:4])
# Xu Table 2: conditional inverse-variance subtraction, not a recovered author row.
# I^2 appears zero. Check assumption that all crude high vs low death counts entered.
theta=log(5.96);w=(3.92/log(8.40/4.22))**2
a=log((14*8)/(2*9));v=1/(1/14+1/8+1/2+1/9)
print('Xu fixed inverse variance scenario for status',interval((theta*w-a*v)/(w-v),1/sqrt(w-v)))
print('Niu table odds ratio',exp(a))
# Compare the directly labelled
# and inferred subgroups under omission, plot substitution and an uncertainty floor.
for name,X in pools.items():
 if name.startswith('Wang') or name.startswith('Ma'):
  print(name,'SE cap',pool([(n,y,max(se,2/sqrt(33)) if n=='Niu' else se) for n,y,se in X])[:4])
