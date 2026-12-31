"""Can a judge with no fatigue produce a within-session decline in favourable rulings?
Written independently for this review; the idea is from Gloeckner (2016), the code is not.
Cases arrive in random order. Ruling is drawn with p=0.358, never influenced by order or time.
Durations: gamma, matched to the means and SDs the paper prints (7.37/5.11 favourable, 5.21/4.97 not).
A session has a time limit. Rules:
  random   : break after a randomly drawn number of cases (control; must be flat)
  overrun  : keep starting cases until the limit has passed (no foresight)
  foresight: do not start a case that would not fit; it opens the next session
Share is reported by position for the first 95% of cases (paper's Fig. 1 rule) and for all.
"""
import random
from collections import defaultdict
random.seed(20261231)
P=0.358
def dur(f):
    m,s=(7.37,5.11) if f else (5.21,4.97)
    k=(m/s)**2; return max(0.5,random.gammavariate(k,m/k))
def run(rule,limit=60,n=60000):
    S=[];cur=[];t=0;carry=None;target=random.randint(5,14)
    while len(S)<n:
        c=carry or (lambda f:(f,dur(f)))(random.random()<P); carry=None
        if rule=='foresight' and cur and t+c[1]>limit: S.append(cur);cur=[];t=0;carry=c;continue
        cur.append(c[0]);t+=c[1]
        if (rule=='overrun' and t>=limit) or (rule=='random' and len(cur)>=target) or (rule=='foresight' and t>=limit):
            S.append(cur);cur=[];t=0;target=random.randint(5,14)
    return S
def show(rule,limit):
    S=run(rule,limit); a=defaultdict(lambda:[0,0])
    for s in S:
        for i,f in enumerate(s,1): a[i][0]+=f;a[i][1]+=1
    N=sum(v[1] for v in a.values());c=0;last=0
    for i in sorted(a):
        c+=a[i][1]
        if c<=.95*N:last=i
    f3=[f for s in S if len(s)>=6 for f in s[:3]];l3=[f for s in S if len(s)>=6 for f in s[-3:]]
    r=lambda i:a[i][0]/a[i][1]
    print(f"{rule:9} limit={limit:3} min mean cases/session={N/len(S):.1f} | position 1: {r(1):.3f}  middle: {r(max(1,last//2)):.3f}  position {last} (95% cut): {r(last):.3f} | first three {sum(f3)/len(f3):.3f} last three {sum(l3)/len(l3):.3f}")
for rule in('random','overrun','foresight'):
    for limit in(45,60,75): show(rule,limit)
