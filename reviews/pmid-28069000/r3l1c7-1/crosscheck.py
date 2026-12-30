"""Independent package check of reconstructed counts, KM and log-rank, using statsmodels.
The expanded times are derived from plot steps and may differ from individual records.
"""
from statsmodels.duration.survfunc import survdiff, SurvfuncRight
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.meta_analysis import combine_effects
import csv, numpy as np
from downstream import pool, A, B
def rows(name):
 with open(name+'.tsv',encoding='utf8') as f:return list(csv.DictReader(f,delimiter='\t'))
times=[];status=[];groups=[]
for x in rows('logrank'):
 for g in ['low','high']:
  d=int(x[g+'_events']);c=int(x[g+'_censored'])
  times.extend([int(x['month'])]*(d+c));groups.extend([int(g=='high')]*(d+c));status.extend([1]*d+[0]*c)
t,e,g=map(np.asarray,[times,status,groups])
assert len(t)==33 and e.sum()==31
s,p=survdiff(t,e,g);print('statsmodels log-rank',s,p)
assert abs(p-.02943509854675185)<1e-10
for name in ['low','high']:
 m=g==int(name=='high')
 k=SurvfuncRight(t[m],e[m])
 z=[x for x in rows('figure1b') if x['group']==name]
 assert np.allclose(k.surv_times,[float(x['month']) for x in z])
 assert np.allclose(k.surv_prob,[float(x['survival']) for x in z],atol=.000001)
 print(name,'KM median months',k.quantile(.5))
for method in ['breslow','efron']:
 res=PHReg(t,g[:,None],status=e,ties=method).fit(disp=False)
 if method=='breslow':
  print('Log HR and SE',res.params[0],res.bse[0])
  assert round(res.params[0],4)==.7747 and abs(res.bse[0]-.3767)<.0001
  assert np.round(np.exp([res.params[0],*res.conf_int()[0]]),2).tolist()==[2.17,1.04,4.54]
 print('Unadjusted Cox model fitted to reconstructed months only, ties',method,'HR',np.exp(res.params),'CI',np.exp(res.conf_int()))
for X in (A,A[:7],B):
 for leave in ['none']+[r[0] for r in X]:
  data=[x for x in X if x[0]!=leave]
  _,a,b=zip(*data)
  sm=combine_effects(np.array(a),np.square(b),method_re='chi2')
  assert np.allclose(np.exp([sm.mean_effect_re,*sm.conf_int()[1]]),pool(data)[:3])
print('All pooled estimates and omission intervals reproduced.')
assert len(rows('comparisons'))==66
assert max(int(x['reciprocal_matches']) for x in rows('comparisons')[1:])<=2
