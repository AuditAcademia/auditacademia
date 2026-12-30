"""Sensitivity to omitting a study. Uses the printed numbers in the Figure 2 forest plots.
Random-effects inverse-variance estimator with DerSimonian-Laird tau^2 and normal intervals.
The publications are separate analyses and are never pooled together.
"""
from math import log,exp,sqrt,erfc
import csv, statistics
z=statistics.NormalDist().inv_cdf(.975)
# Ma https://pmc.ncbi.nlm.nih.gov/articles/PMC5617519/#F2 (estimates rounded in print)
ma=[('Iliev',2.54,1.13,5.74),('Jiang',1.40,1.01,1.95),('Li2016a',.57,.34,.96),
    ('Ma2015',2.78,1.29,6.00),('Niu',1.61,.52,4.99),('Sun',2.15,1.29,3.58),
    ('Zhang2016b',1.07,1.02,1.11),('Lin2016',.77,.27,2.22),('Zhang2014',.46,.31,.68)]
A=[(n,log(h),log(u/l)/3.92) for n,h,l,u in ma]
# Zhou https://pmc.ncbi.nlm.nih.gov/articles/PMC5725038/#F2 (log HR, SE)
B=[('Zhang2014',-.251,.059),('Jiang',.3386,.1667),('Iliev',.9322,.4132),
   ('Zhang2016',.0639,.021),('Sun',-.7765,1.205),('Ma',1.0225,.3917),
   ('Lin',.1823,.4892),('Wang',.8489,.2432),('Niu',.7747,.3767)]
def pool(X):
 names,x,se=zip(*X)
 w=[1/s**2 for s in se]
 mean=sum(y*a for y,a in zip(x,w))/sum(w)
 q=sum(a*(y-mean)**2 for a,y in zip(w,x))
 tau2=max(0,(q+1-len(w))/(sum(w)-sum(a*a for a in w)/sum(w)))
 weights=[1/(s**2+tau2) for s in se]
 m=sum(y*a for y,a in zip(x,weights))/sum(weights)
 s=1/sqrt(sum(weights))
 return exp(m),exp(m-z*s),exp(m+z*s),erfc(abs(m)/(s*sqrt(2))),tau2,q

def hr(rows):return [(n,log(h),log(u/l)/3.92) for n,h,l,u in rows]
# Liu PMC5564827 F2, Li PMC5630361 F2, Wang 10.1177/1010428317714361 Fig 2a.
C=hr([('Zhang14',.53,.42,.94),('Tan',3,1.57,5.74),('Jiang',1.40,1.01,1.95),
 ('Iliev',2.95,1.43,6.08),('Ma',2.78,1.29,6),('Sun',5,1.88,13.29),
 ('Zhang16',3.46,1.77,6.74),('Niu',1.65,1.02,2.68)])
D=hr([('Zhang14',.66,.39,.95),('Tan',2.84,1.21,7.20),('Iliev',2.54,1.13,5.74),
 ('Jiang',1.4,1.01,1.95),('Li',.48,.24,.86),('Lin',.85,.32,1.64),('Ma',2.78,1.29,6),
 ('Sun',2.98,1.04,8.66),('Zhang16',1.07,1.02,1.11),('Droop',.62,.39,.97),
 ('Niu',2.32,1.05,5.43),('Wang',2.34,1.45,6.67)])
E=hr([('Zhang14',1.29,1.15,1.44),('Tan',3.76,2.15,6.59),('Gao',3.97,2.53,6.24),
 ('Iliev',2.54,1.13,5.74),('Jiang',1.40,1.01,1.95),('Li',.60,.4,.9),('Lin',1.22,.67,2.22),
 ('Ma',2.78,1.29,6),('Sun',1.30,.17,9.92),('Zhang16',1.07,1.02,1.11),
 ('Niu',1.83,1.28,2.60),('Wang',2.34,1.45,6.67)])
# Xu Clinical Focus 2021 Fig 3. Markers differ by study. Use plot labels.
G=hr([('Jiang',5.85,2.63,11.45),('Zhao',5.95,2.34,11.33),('Zeng',5.32,4.34,11.35),
 ('Liu',3.87,2.13,7.03),('LiW',4.65,1.93,11.46),('LiXH',4.25,1.93,8.75),
 ('Niu',1.43,.61,3.36),('Zhang',2.86,1.72,4.76),('Fu',1.51,.69,3.31),
 ('Chen18',2.51,1.51,4.17),('Chen16',2.68,1.69,4.24),('Huang',2.63,1.71,4.05),('Sun',4.69,2.19,10.02)])
# Huang PMC7943310 Fig 2 from PDF text by vertical position, modifiers from Table 1 in order.
with open('huang.tsv',encoding='utf8') as f:H=list(csv.DictReader(f,delimiter='\t'))
F=hr([(r['name']+'_'+str(i+1) if r['name']!='Niu' else 'Niu',float(r['HR']),float(r['lo']),float(r['hi'])) for i,r in enumerate(H)])
def pick(a,*ind):return [a[j-1] for j in ind]
def subset(test):return [x for x,h in zip(F,H) if test(h)]
pools={'Ma all':A,'Ma other cancers':A[:7],'Zhou all':B,'Liu all':C,
 'Liu respiratory':pick(C,1,8),'Liu China':C[:3]+C[4:],
 'Li all':D,'Li respiratory':pick(D,1,6,11),'Li other than NSCLC and bladder':pick(D,4,5,7,8,9,10,11,12),
 'Li Asia':[x for x in D if x[0] not in ('Iliev','Droop')],'Li under 100':pick(D,2,3,6,7,11),
 'Li higher expression':pick(D,2,3,4,7,8,9,11,12),
 'Wang all':E,'Wang respiratory':pick(E,1,7,11),'Wang non-digestive':pick(E,1,2,3,4,6,7,8,11,12),
 'Wang under 100':pick(E,2,3,4,7,8,11),
 'Huang all':F,'Huang QPCR':subset(lambda h:h['assay']=='qRT-PCR'),
 'Huang China':subset(lambda h:h['origin']=='China'),
 'Huang under 100':subset(lambda h:int(h['n'])<100),
 'Huang respiratory':subset(lambda h:h['type'] in ('NSCLC','SCLC')),
 'Xu all':G,'Xu under 100':pick(G,2,3,5,7,8,9),'Xu curves':pick(G,4,7,9,13)}
# Inferred membership. Enumerate *all* subsets of size k, including those
# without Niu. Match the log-interval reconstruction to the printed summaries.
from itertools import combinations
matches=[]
for name,X,k,m,l,h,I in [
 ('Wang univariable inferred',E,7,1.86,1.02,3.39,87.7),
 ('Wang quality below 70 inferred',E,7,1.72,1.08,2.74,91.7),
 ('Li curves inferred',D,6,1.23,.65,2.30,77.1)]:
 options=[]
 for group in combinations(X,k):
  a,b,c,p,t,q=pool(group)
  i2=100*max(0,1-(k-1)/q)
  if max(abs(a-m),abs(b-l),abs(c-h))<.025 and abs(i2-I)<.55:
   options.append(group)
   matches.append([name,','.join(j[0] for j in group),k,m,l,h,I,a,b,c,i2])
 assert len(options)==1
 pools[name]=list(options[0])
# Keep the precise single remaining printed interval, which is asymmetric on the log scale.
def fit(x):
 if len(x)>1:return pool(x)
 assert x==C[:1]
 return (.53,.42,.94,'NA','NA','NA')
def write(file,head,rows):
 with open(file+'.tsv','w',newline='',encoding='utf8') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head);w.writerows(rows)
if __name__=='__main__':
 rows=[];precision=[];summary=[]
 write('inferred',['analysis','candidate_members','k','reported','lo','hi','I2','fit','fit_lo','fit_hi','fit_I2'],matches)
 for label,X in pools.items():
  assert len({x[0] for x in X})==len(X) and 'Niu' in [x[0] for x in X]
  short=[x for x in X if x[0]!='Niu']
  result=pool(X);out=fit(short)
  summary.append([label,len(X),*result[:4],len(short),*out[:4]])
  print(label,len(X),*[round(y,4) if isinstance(y,float) else '-' for y in (*result[:4],*out[:4])])
  for leave in ['none']+[r[0] for r in X]:
   data=[r for r in X if r[0]!=leave]
   if len(data)==1 and data!=C[:1]:continue
   rows.append([label,leave,len(data),*fit(data)])
  # Sensitivity to substituting the common, unadjusted Breslow plot reconstruction.
  rows.append([label,'replace_Niu_with_Breslow',len(X),*pool(short+[('Niu',.77469548,.37679585)])])
  if label.endswith(' all'):
   _,mu,se=next(x for x in X if x[0]=='Niu')
   precision.append([label,exp(mu),se,4/se**2,2/sqrt(33),se<2/sqrt(33)])
 write('precision',['review','HR','implied_SE','minimum_events_continuous','SE_floor_at_33','below_floor'],precision)
 write('pooled',['analysis','omitted_or_test','k','HR','lower95','upper95','p','tau_squared','Q'],rows)
 write('changes',['analysis','k','HR','lower95','upper95','p','remaining','new_HR','new_lower','new_upper','new_p'],summary)
