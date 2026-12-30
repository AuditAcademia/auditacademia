"""Reconstruct Fig 1b from the original PDF and check Table 1. No patient records.
Run python survival_check.py [path_to_original_2017_PDF] with PyMuPDF,
numpy, scipy, requests and opencv-python. Times and heights are digitizations.
"""
from pathlib import Path
import sys, hashlib, csv, math
import fitz, requests, cv2, numpy as np
from scipy.stats import chi2_contingency, fisher_exact
url='https://pmc-oa-opendata.s3.amazonaws.com/PMC5223434.1/PMC5223434.1.pdf'
raw=Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else requests.get(url,timeout=60).content
assert hashlib.sha256(raw).hexdigest()=='ac77d19d7907cd48b86d0eee0a2f4109b1a11503cdcc11fa1729f6892d0689e0'
doc=fitz.open(stream=raw,filetype='pdf')
pic=doc.extract_image(doc[2].get_images()[0][0])['image']
im=cv2.imdecode(np.frombuffer(pic,np.uint8),0)
assert im.shape==(667,1420)
def save(file,header,rows):
 with open(file,'w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)
# PDF p. 3, Fig. 1b. Manually read steps after each distinct drop.
# Last step in each series reaches the zero axis within the dashed-line gap.
times={'low':[8,9,12,13,14,15,16,17,18,23,26,32],'high':[4,5,6,7,8,9,10,13,15,19,24]}
heights={'low':[92,144,172,256,313,341,369,396,425,453,481,509],
         'high':[93,121,176,232,260,315,371,405,440,475,509]}
initial={'low':17,'high':16}
censor={'low':10,'high':11}
def ypos(s):return 509.5-444.3*s
def xpos(t):return round(763.5+11.425*t)
# Each line contains d deaths at risk r, preceded by c possible censors.
# Exhaust all integer possibilities, without assuming one step = one death.
def paths(n,heights,tol):
 states=[(n,1,[],[])]
 for y in heights:
  states=[(r-d,p*(1-d/r),ds+[d],cs+[nr-r])
          for nr,p,ds,cs in states for r in range(1,nr+1) for d in range(1,r+1)
          if abs(ypos(p*(1-d/r))-y)<=tol]
 return states
drops=[];sensitivity=[];events={}
for g in ['low','high']:
 ys=heights[g]
 for tol in (1,2,3,4,5,7,10):
  options=paths(initial[g],ys,tol)
  totals=sorted(set(sum(p[2]) for p in options))
  sensitivity.append([g,tol,len(options),min(totals),max(totals)])
  if tol<=7: assert totals==[initial[g]-1]
 [(left,p,ds,cs)]=paths(initial[g],ys,2)
 assert left==0 and cs==[int(t0<=censor[g]<t) for t0,t in zip([0]+times[g][:-1],times[g])]
 events[g]=dict(zip(times[g],ds))
 n=initial[g];s=1
 for t,y,c,d in zip(times[g],ys,cs,ds):
  n-=c;prev=ypos(s);s*=1-d/n
  x=xpos(t)
  # Check vertical ink near each manually read step (allow for dotted strokes).
  ink=(im[:,x-2:x+3]<195).any(axis=1)
  found=int(ink[round(prev)+3:y-2].sum())
  assert found>=3
  # Also require ink on the following plateau for every nonterminal point.
  if s>0:assert (im[y-2:y+3,x+2:x+10]<195).any()
  drops.append([g,t,x,y,round(ypos(s),3),found,n,d,c,round(s,6)])
  n-=d
 print(g,len(ds),'drops',sum(ds),'events',sum(cs),'censored')
save('figure1b.tsv',['group','month','x_px','read_y_px','fit_y_px','vertical_ink_rows','risk','events','censored_since_previous_drop','survival'],drops)
save('tolerance.tsv',['group','tolerance_px','integer_histories','minimum_deaths','maximum_deaths'],sensitivity)
# Standard unweighted log-rank statistic. At tied event and censor times,
# remove the censored subject after all same-month deaths.
risk=initial.copy();diff=variance=0.;out=[]
for t in sorted(set(times['low']+times['high']+list(censor.values()))):
 l,h=risk['low'],risk['high'];n=l+h
 a,b=events['low'].get(t,0),events['high'].get(t,0)
 e=(a+b)*h/n;v=h*l*(a+b)*(n-a-b)/(n*n*(n-1)) if n>1 else 0.
 diff+=b-e;variance+=v
 out.append([t,l,h,a,b,int(censor['low']==t),int(censor['high']==t),e,v])
 for g in risk:risk[g]-=events[g].get(t,0)+int(censor[g]==t)
assert risk=={'low':0,'high':0}
stat=diff**2/variance;p=math.erfc(math.sqrt(stat/2))
print('log-rank chi-square',stat,'p',p)
assert round(p,3)==.029
save('logrank.tsv',['month','low_risk','high_risk','low_events','high_events','low_censored','high_censored','expected_high','variance'],out)
# First row of each table is male, age <=62, smoker, limited disease, alive.
# Columns are low and high expression. Smaller tail is descriptive only.
table=[('gender',[[15,11],[2,5]],1.816,.174),('age',[[9,10],[8,6]],.299,.420),
       ('smoking',[[7,13],[10,3]],3.529,.032),('stage',[[12,4],[5,12]],6.651,.011),
       ('status',[[8,2],[9,14]],4.520,.036)]
rows=[]
for name,t,x,reported in table:
 stat,p=chi2_contingency(t,correction=False)[:2]
 assert np.array_equal(np.sum(t,axis=0),[17,16])
 left,right,two=[fisher_exact(t,alternative=alt).pvalue for alt in ['less','greater','two-sided']]
 # Independently enumerate the hypergeometric distribution.
 n=sum(t[0]);weights={i:math.comb(17,i)*math.comb(16,n-i) for i in range(max(0,n-16),min(n,17)+1)}
 assert abs(sum(w for w in weights.values() if w<=weights[t[0][0]])/math.comb(33,n)-two)<1e-12
 rows.append([name,*t[0],*t[1],x,stat,stat*32/33,reported,left,right,two,p])
 print(name,'printed p',reported,'smaller single tail',round(min(left,right),6),'two-sided',round(two,6))
save('table1.tsv',['row','first_low','first_high','second_low','second_high','printed_chi2','pearson_chi2','linear_by_linear_chi2','printed_p','Fisher_less','Fisher_greater','Fisher_two_sided','Pearson_p'],rows)
