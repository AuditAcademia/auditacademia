"""Two hypothetical allocations of disease stage, conditional on the plot alone.
They reproduce the stage-by-expression margins. These are not estimates of patient stage."""
import csv
import numpy as np
from statsmodels.duration.hazard_regression import PHReg
t=[];e=[];g=[]
for x in csv.DictReader(open('logrank.tsv'),delimiter='\t'):
 for a,b in enumerate(['low','high']):
  for j in ('events','censored'):
   for _ in range(int(x[b+'_'+j])):
    t.append(int(x['month']));e.append(int(j=='events'));g.append(a)
t,e,g=map(np.array,[t,e,g])
with open('stage.tsv','w',encoding='utf8',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 w.writerow(['illustration','low_extensive','high_extensive','stratified_HR','lo','hi','Wald_p'])
 for case in ('earliest','spread'):
  stage=np.zeros(len(t))
  for i,m in enumerate([5,12]):
   z=np.where(g==i)[0] # increasing end time, events before censors
   pos=np.arange(m) if case=='earliest' else np.floor((np.arange(m)+.5)*len(z)/m).astype(int)
   stage[z[pos]]=1
   assert stage[z].sum()==m
  fit=PHReg(t,g[:,None],strata=stage,status=e,ties='breslow').fit(disp=False)
  row=[case,5,12,*np.exp([fit.params[0],*fit.conf_int()[0]]),fit.pvalues[0]]
  print(row);w.writerow(row)
