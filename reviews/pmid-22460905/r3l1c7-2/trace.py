"""Rebuild CCLE pairs and compare 2015 Supplementary Data 1 and 2.
Python 3.10+ standard library. Place sheetread.py alongside this file.
python trace.py NIHMS361223-supplement-4.xlsx 2015_data1.xlsx 2015_data2.xlsx batches.csv
"""
from sheetread import digest,table
import sys,statistics as st,math,csv
from collections import Counter
from itertools import combinations
from statistics import mean
old,data,cut=sys.argv[1:4]
for p,h in zip((old,data,cut),('e5b6a61fbd6a78847cd7b6bd4817a0db55cc233cf860b67f1e70f3458be6a45c','b4cf29e6e219a11adb9ea7c1c6d1b509daadce1b7c10ddbdbfbc2688de1152da','8714f995234fec4cbd91205da5471ca8d240c36a9fe8dd967ac3400e1586324d')):
    assert digest(p)==h
def save(name,cols,rows):
    with open(name+'.csv','w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)
def vec(a):
    return tuple(map(float,a.split(',')))
s={(r['A'],r['C']):(i,r) for i,r in table(old,'Table S11') if i>3 and 'C' in r}
assert len(s)==11670
drug='Paclitaxel'
flags={k for k,(i,r) in s.items() if float(r['K'])==8 and max(vec(r['F']))<=-50}
print('Flagged',Counter(sorted((k[1] for k in flags),key=str.casefold)))
def pairs():
    curves=[(vec(r['E']),vec(r['F']),float(r['K'])) for k,(_,r) in s.items() if k[1]==drug and len(vec(r['E']))==8]
    total=dis=tie=0
    for (d,a,x),(e,b,y) in combinations(curves,2):
        if d!=e or a==b:continue
        if all(i<=j for i,j in zip(a,b)):higher=x>y
        elif all(i>=j for i,j in zip(a,b)):higher=y>x
        else:continue
        total+=1
        dis+=higher
        tie+=x==y
    print('Eight-dose curves, ordered, reversed and tied',len(curves),total,dis,tie)
    assert (total,dis,tie)==(49931,11460,2474)
pairs()
# B = drug, D = CCLE ID, A = unified ID. M059J has D=NA and A=M059J.
allrows=[(i,r) for i,r in table(data,'All_Drug_response_data') if i>1]
def match(r):
    return (r['D'] if r['D']!='NA' else r['A'],r['B'])
hits=[(match(r),i,r) for i,r in allrows if r['G']!='NA']
assert len(hits)==len({k for k,i,r in hits})
selected=[]
for k,i,r in hits:
    if k not in flags:continue
    j,o=s[k]
    assert abs(float(r['G'])-math.log(8))<1e-10
    selected.append([k[1],o['B'],j,i,round(float(r['G']),8),int(r['I']!='NA'),r['I'],round(math.exp(float(r['I'])),6) if r['I']!='NA' else ''])
save('carried','compound primary_name NIH_row Data1_row CCLE_log_IC50 paired GDSC_capped_log_IC50 GDSC_capped_uM',selected)
print('Flagged found in 2015',Counter(a[0] for a in selected),'paired',Counter(a[0] for a in selected if a[5]))
pac=[(k,i,r) for k,i,r in hits if k[1]==drug]
assert len(pac)==503 and all(k in s for k,i,r in pac)
assert all(abs(float(r['G'])-math.log(float(s[k][1]['K'])))<1e-9 for k,i,r in pac)
assert all(abs(float(r['E'])-float(s[k][1]['M']))<1e-9 for k,i,r in pac)
print('All 503 CCLE paclitaxel log IC50 and old area entries match')
joint=[(k,i,r) for k,i,r in pac if r['H']!='NA' and r['I']!='NA']
assert all(vec(s[k][1]['E'])[0]==.0025 for k,i,r in joint if k in flags)
assert len(joint)==88 and sum(k in flags for k,i,r in joint)==8
def ranks(x):
    freq=Counter(x)
    n=0
    rank={}
    for v in sorted(freq):
        rank[v]=n+(freq[v]+1)/2
        n+=freq[v]
    return [rank[v] for v in x]
def rho(x,y):
    a,b=mean(x),mean(y)
    return sum((u-a)*(v-b) for u,v in zip(x,y))/math.sqrt(sum((v-a)**2 for v in x)*sum((v-b)**2 for v in y))
def compare(label,rows):
    result=[]
    for col in ('I','H'):
        x=[a for a,b in rows]
        y=[float(b[col]) for a,b in rows]
        assert not any(v==0 for v in x+y)
        cells=Counter((a<0,b<0) for a,b in zip(x,y))
        a,b,c,d=(cells[t] for t in [(True,True),(True,False),(False,True),(False,False)])
        result.append([label,col,len(x),round(rho(x,y),6),round(rho(ranks(x),ranks(y)),6),a,b,c,d,a+d])
    return result
output=[]
for rule in ('reported','exclude','first_dose_proxy','lowest_finite_proxy','twice_first'):
    used=[]
    for k,i,r in joint:
        x=float(r['G'])
        if k in flags:
            if rule=='exclude':continue
            if rule=='first_dose_proxy':x=math.log(.0025)
            if rule=='lowest_finite_proxy':x=min(float(t['G']) for u,v,t in pac)
            if rule=='twice_first':x=math.log(.0025*2)
        used.append((x,r))
    output.extend(compare(rule,used))
print('As given, omit eight, put eight at first dose',output[0],output[2],output[4])
# Optional sensitivity analysis using companion well comparisons from wells.py.
if len(sys.argv)>4:
    digest(sys.argv[4])
    with open(sys.argv[4],encoding='utf8') as f:
        groups=list(csv.DictReader(f))
    for label in ('close_group','every_group_high'):
        proxy=set()
        for k in flags:
            if k[1]!=drug:continue
            g=[a for a in groups if a['primary_name']==s[k][1]['B']]
            if g and (any(int(a['within_half_point']) for a in g) if label=='close_group' else all(int(a['all_ge_50']) for a in g)):
                proxy.add(k)
        sub=[(math.log(.0025) if k in proxy else float(r['G']),r) for k,i,r in joint]
        output.extend(compare(label,sub))
        print(label, sum(k in proxy for k,i,r in joint),'of 8 moved',output[-2])
save('agreement','scenario GDSC_column paired Pearson_log Spearman both_below_1 only_CCLE_below_1 only_GDSC_below_1 neither_below_1 agree_at_1',output)
for i,r in table(cut,'Cell line counts'):
    if i==79:
        assert r['A']==drug
        counts=[int(r[k]) for k in 'FGBC']
        print('Data 2 row 79, CCLE and GDSC',counts)
for column in 'GHI':
    v=[float(r[column]) for i,r in allrows if r['B']==drug and r[column]!='NA']
    print('Data 1 column',column,'below 1 and rest',sum(z<0 for z in v),sum(z>=0 for z in v))
print('CCLE counts with 35 at the first dose',sum((k in flags or float(r['G'])<0) for k,i,r in pac),'of',len(pac))
