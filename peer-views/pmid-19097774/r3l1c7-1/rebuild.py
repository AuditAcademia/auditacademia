"""Independent RECIST threshold screen on Laleh S1 Data. No clinical classifications."""
import sys, hashlib, io, statistics
import numpy as np
from decimal import Decimal as D
from collections import defaultdict, Counter
from pathlib import Path
from openpyxl import load_workbook

data = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(data).hexdigest() == 'ffca72e8b9a54129d2245c315ba89d8169e63dbd2c971119a63f454e5fe63e3d'
tiny = 'TOO SMALL TO MEASURE'
tracks = defaultdict(list)
for sheet in load_workbook(io.BytesIO(data), data_only=True, read_only=True):
    for row, (person, day, size, arm) in enumerate(sheet.iter_rows(min_row=2, values_only=True),2):
        assert person is not None and (isinstance(size,(float,int)) or size in [None, tiny,'NOT EVALUABLE'])
        # Keep blank and nonnumeric fields distinct. Use decimal arithmetic for both cutoffs.
        if isinstance(size,(int,float)):
            size=D(str(size))
        tracks[sheet.title, person].append((day, size, row))
print("Patients",len(tracks),"rows",sum(map(len,tracks.values())))
print("Track counts",sorted(Counter(key[0] for key in tracks).items()))
def hits(b,n,x):
    return x*10 <= 7*b, x*5 >= n*6 and x-n >= 5
assert hits(100,50,65)==(True,True)
assert hits(100,80,96)==(False,True)
assert hits(100,100,119)==(False,False)
assert hits(36,8,14)==(True,True)  # numeric flags only, both nodes <10
assert hits(20,4,10)==(True,True)
assert hits(25,25,30)==(False,True)
print("volume %",round(100*((6/5)**3-1),2),"equal split diameter %",round(100*(2**(2/3)-1),3),
      "25 to 15+15 volume %",round(100*(2*15**3/25**3-1),2))
assert hits(10,2,5)==(True,False)
print("Single-sphere volume growth needed (%)", [
    (s, round(100*(max(1.2, (s+5)/s)**3-1), 3)) for s in [25,15,10,5]])
print("Percent changing best response", round(100*209/6512, 3))

def scan(exclude_conflict=False, positive_nadir=False, exclude_undated=False,
         exclude_tiny=False, exclude_ties=False):
    c=Counter()
    delays=[]
    zero_rows=[]
    for key, records in tracks.items():
        dated=defaultdict(list)
        for day,x,i in records:
            if day is not None:
                dated[day].append(x)
        if exclude_conflict and any(len(set(v))>1 for v in dated.values()): continue
        if exclude_undated and any(t is None for t,_,_ in records): continue
        if exclude_tiny and any(x==tiny for _,x,_ in records): continue
        if exclude_ties and any(len(v)>1 for v in dated.values()): continue
        visits=sorted([(t,x,i) for t,x,i in records
                       if t is not None and (x==tiny or isinstance(x,D))],key=lambda a:a[0])
        for (_,a,_),(_,z,_) in zip(visits, visits[1:]):
            c['smallBeforeTiny']+=z==tiny and isinstance(a,D) and 0<a<5
            c['smallBefore5']+=z==5 and isinstance(a,D) and 0<a<5
        c['tiny']+=sum(v==tiny for _,v,_ in visits)
        if len(visits)<2: continue
        c['used']+=1
        xs=[D(5) if v==tiny else v for _,v,_ in visits]
        b=xs[0]
        assert b>=10
        flags=[]
        for j,xj in enumerate(xs[1:],1):
            nadir=min(xs[:j])
            pr,pd=hits(b,nadir,xj)
            if pd and not(positive_nadir and nadir==0):
                flags.append((j,xj,pr,nadir))
        if not flags: continue
        c['pd']+=1
        j,xj,pr,n=flags[0]
        c['firstBoth']+=pr
        c['below']+=xj<b
        c['zeroFirst']+=n==0
        c['zeroBoth']+=n==0 and pr
        c['everBoth']+=any(e[2] for e in flags)
        if not pr: continue
        if n==0: zero_rows.append((key[0], visits[j][2]))
        c['firstBothAtMost10']+=xj<=10
        # History diagnostic only. This cannot establish confirmed patient response.
        prior=[visits[i][0] for i in range(1,j) if 0<xs[i]*10<=7*b]
        c['twoPriorLowSizes28dApart']+=bool(prior and max(prior)-min(prior)>=28)
        later=[k for k,_,low,_ in flags if not low]
        if later: delays.append(visits[later[0]][0]-visits[j][0])
        else: c['noLaterPD']+=1
    print(dict(sorted(c.items())))
    print("First overlaps after zero (sheet, row)", sorted(zero_rows))
    print("Delay in days under PR-first", sorted(delays),"median",statistics.median(delays))
    return c

issues=Counter()
for key, rec in tracks.items():
    by_day=defaultdict(list)
    for day,x,i in rec:
        if day is None: issues['undated']+=1
        else: by_day[day].append(x)
    days=[t for t,_,_ in rec if t is not None]
    issues['outOfOrder']+=days!=sorted(days)
    issues['ties']+=len(days)!=len(set(days))
    issues['conflicting']+=any(len(set(v))>1 for v in by_day.values())
    issues['late']+=min(days)>0
print('Input checks',dict(issues))
for opt in [{},dict(positive_nadir=True),dict(exclude_conflict=True),
            dict(exclude_undated=True),dict(exclude_ties=True),dict(exclude_tiny=True),
            dict(positive_nadir=True, exclude_ties=True, exclude_undated=True, exclude_tiny=True)]:
    print("Screen",opt)
    counts=scan(**opt)
    if not opt:
        assert (counts['firstBoth'],counts['pd'],counts['everBoth'])==(37,644,39)
    if opt==dict(positive_nadir=True):
        assert (counts['firstBoth'],counts['pd'],counts['everBoth'])==(32,638,34)

# Fresh simulation. Use the same initial draw and follow-up sequence at each horizon.
rng=np.random.default_rng(19097774)
print("Ever over both growth thresholds, % by number of follow-ups after baseline")
for sd in (.03,.05,.07):
    x=rng.normal(60,60*sd,(100000,17))
    prior_min=np.minimum.accumulate(x[:,:-1],axis=1)
    pd=(x[:,1:]>=1.2*prior_min)&(x[:,1:]-prior_min>=5)
    print(sd,{k:round(100*float(pd[:,:k].any(axis=1).mean()),3) for k in (3,4,7,8,15,16)})
