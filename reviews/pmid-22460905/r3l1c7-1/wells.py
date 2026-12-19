"""Compare later author-calculated OUTPUT values with paclitaxel medians.
Use Python 3.10+, sheetread.py and the two sources in the README. No RAW reprocessing."""
from collections import defaultdict,Counter
from statistics import median
from sheetread import digest,table
import sys,csv
a,b=sys.argv[1:]
assert digest(a)=='e5b6a61fbd6a78847cd7b6bd4817a0db55cc233cf860b67f1e70f3458be6a45c'
assert digest(b)=='8ac3f98272b80547369d03b22818faa393325e96b8a3adb7cd9985c5ff7546ce'
def vec(x):return list(map(float,x.split(',')))
def dose(x):
    grid=[.0025,.008,.025,.08,.25,.8,2.53,8]
    near=min(grid,key=lambda v:abs(x-v))
    return near if abs(x/near-1)<.025 else None
rows={r['B']: (i,dict(zip(vec(r['E']),[-v for v in vec(r['F'])])),float(r['K'])) for i,r in table(a,'Table S11') if r.get('C')=='Paclitaxel'}
flags={k for k,(i,y,v) in rows.items() if v==8 and min(y.values())>=50}
assert len(flags)==35
runs=defaultdict(lambda:defaultdict(lambda:defaultdict(list)))
outside=Counter()
with open(b,encoding='utf-16') as f:
    header=f.readline().strip().split('\t')
    for line in f:
        if 'NVP-LEE850-' not in line:continue
        row=dict(zip(header,line.strip().split('\t')))
        if row['WELL_TYPE']=='SA' and row['LAYER_TYPE']=='OUTPUT':
            k=dose(float(row['CONCENTRATION']))
            if k is None:
                outside[row['CELL_LINE_NAME']]+=1
                continue
            runs[row['CELL_LINE_NAME']][row['PLATE_GROUP']][k].append(-float(row['VALUE']))
print('Out-of-grid entries',sum(outside.values()),'in flagged names',sum(outside[n] for n in flags))
def scores(name):
    _,y,_=rows[name]
    for group,d in sorted(runs[name].items()):
        if not (y.keys()<=d.keys()):continue
        avg=[median(d[k]) for k in y]
        err=max(abs(x-v) for x,v in zip(avg,y.values()))
        yield [name,group,len(y),round(min(avg),3),round(avg[0],3),int(min(avg)>=50),round(err,4),int(err<=.500001)]
out=[]
for name in sorted(flags|{'KMS-12-BM'}):
    group=list(scores(name))
    if name in {'KMS-11','KMS-12-BM','SIG-M5'}:print(name,group)
    if not group:print('No complete plate group',name)
    out.extend(group)
with open('batches.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('primary_name plate_group n_doses min_inhibition_pct first_inhibition_pct all_ge_50 max_abs_diff_pp within_half_point'.split())
    w.writerows(out)
print('Matched at least one complete group by primary name',sum(bool(list(scores(name))) for name in rows),'of',len(rows))
for checks in (flags,set(rows)):
    have=[[t for t in scores(name)] for name in checks]
    print('Of',len(checks),'any close group',sum(any(t[7] for t in group) for group in have),'any all high',sum(any(t[5] for t in group) for group in have),'multiple groups',sum(len(group)>1 for group in have),'both high & other',sum({t[5] for t in group}=={1,0} for group in have))
