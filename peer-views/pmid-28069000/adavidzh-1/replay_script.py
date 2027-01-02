"""Feasibility test only. All invented calendar months are integers. No patient dates."""
import csv
def month(y,m):return 12*y+m-1
def label(t):return '%d-%02d'%(t//12,t%12+1)
def write(f,h,x):
 with open(f+'.tsv','w',newline='',encoding='utf8') as out:
  w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(h);w.writerows(x)
with open('logrank.tsv',encoding='utf8') as f:
 t=list(csv.DictReader(f,delimiter='\t'))
groups=['low','high']
deaths={g:[int(r['month']) for r in t for _ in range(int(r[g+'_events']))] for g in groups}
cens={g:[int(r['month']) for r in t for _ in range(int(r[g+'_censored']))] for g in groups}
table={'low':9,'high':14}
elapsed=[[m]+[sum(t<=m for t in deaths[g]) for g in groups] for m in range(33)]
assert not any(r[1:]==[9,14] for r in elapsed)
assert deaths['low'][9]==15 and deaths['high'][13]==19
write('elapsed',['through_month','cumulative_low_deaths','cumulative_high_deaths'],elapsed)
# Tissue collection spans Jan 2009 to Nov 2013. Assume time zero is collection.
# Older administrative freeze March 2014, later September 2014. Space earlier
# starts over 42 months. Choose later entrants so eight deaths fall between
# freezes. Both administrative censors are observed alive at BOTH freezes.
start,end=month(2009,1),month(2013,11)
early,late=month(2014,3),month(2014,9)
examples=[];a=b=0
for g in groups:
 for i,t in enumerate(deaths[g]+cens[g]):
  death=int(i<len(deaths[g]))
  if i<table[g]:
   entry=start+(a*7+a//6)%42;a+=1
  elif death:
   entry=early+1+(b%6)-t;b+=1
  else:entry=late-t
  stop=entry+t
  assert start<=entry<=end and entry<=early and stop<=late
  assert (stop<=early)==(i<table[g])
  examples.append([g,label(entry),label(stop),t,death,int(death and stop<=early),min(t,early-entry)])
assert min(x[1] for x in examples)==label(start) and max(x[1] for x in examples)==label(end)
for g in groups:
 z=[r for r in examples if r[0]==g]
 assert sum(r[5] for r in z)==table[g] and sum(r[4] for r in z)==len(deaths[g])
 assert sorted(r[3] for r in z if r[4])==deaths[g]
assert (a,b)==(23,8)
write('synthetic',['group','invented_entry','invented_end','figure_month','dead_by_Sep2014','dead_by_Mar2014','months_at_first_freeze'],examples)
print('Synthetic feasibility example only. Deaths by March and September:',a,a+b)
print('Under these assumed entry bounds, even the latest possible 10th low death is',label(end+deaths['low'][9]))
