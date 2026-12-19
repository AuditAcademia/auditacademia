"""Read both Nature XLS releases of CCLE. No recalculation of the study's fits.
Run python compare.py march.xls november.xls in an empty folder.
Dependencies: xlrd, numpy, scipy. Rows are 1-based, including header rows.
"""
from collections import Counter, defaultdict
import csv, hashlib, sys
from pathlib import Path
import numpy as np
from scipy import stats
import xlrd

def book(path,sha):
    data=Path(path).read_bytes()
    print('Input SHA-256',hashlib.sha256(data).hexdigest())
    assert hashlib.sha256(data).hexdigest()==sha, 'Unexpected file version'
    return xlrd.open_workbook(file_contents=data)
before=book(sys.argv[1],'7236116039204114ae43974fb250448d1321f7233e50014e7bc2c3ea9461c831')
after=book(sys.argv[2],'2f9c6808be2ae0e02d8fe9302da027db7568d5a869664307eee1c715831e727d')
def save(name,header,data):
    with open(name+'.csv','w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(data)
def s(i,work=after):
    return work.sheet_by_name('Table S'+str(i))
def rows(i,work=after):
    sheet=s(i,work)
    return [sheet.row_values(n) for n in range(3,sheet.nrows)]
def index(work):
    rr=rows(11,work)
    keys={(r[1],r[2]):(n,r) for n,r in enumerate(rr,4)}
    assert len(rr)==len(keys)==11670
    return keys
def vector(st):
    return np.array([float(x) for x in st.split(',')])
def r4(x):
    return round(float(x),6)
def count(mask):
    return int(np.count_nonzero(mask))
old,new=index(before),index(after)
assert old.keys()==new.keys()
for name in after.sheet_names():
    if name=='Table S11':continue
    a,b=before.sheet_by_name(name),after.sheet_by_name(name)
    assert (a.nrows,a.ncols)==(b.nrows,b.ncols)
    assert all(a.row_values(k)==b.row_values(k) for k in range(a.nrows))
compare=[]
for i,j,what in [(0,0,'CCLE_ID'),(3,3,'Target'),(4,4,'Doses'),(5,5,'Medians'),(6,6,'SD'),(8,7,'Fit'),(9,8,'EC50'),(10,9,'IC50'),(11,10,'Amax'),(12,15,'Area_to_raw_area'),(12,11,'Area_to_normalized_area')]:
    diffs=[k for k in old if old[k][1][i]!=new[k][1][j]]
    compare.append([what,chr(i+65),chr(j+65),len(old)-len(diffs),len(diffs)])
    if diffs and i!=12:print(what,Counter((k[1],old[k][1][i],new[k][1][j]) for k in diffs))
print(compare)
save('columns','field March November same different',compare)
print('CCLE IDs',*[len(set(v[1][0] for v in data.values())) for data in (old,new)])
drugs=defaultdict(list)
flagged=[]
allhigh=[]
for k,(no,r) in new.items():
    line,drug=k
    d,y,sd,raw=vector(r[4]),-vector(r[5]),vector(r[6]),-vector(r[13])
    assert len(d)==len(y)==len(sd)==old[k][1][7] and np.all(np.diff(d)>0)
    if len(raw)!=len(d):print('N length',no,len(raw),len(d))
    drugs[drug].append(k)
    if min(y)>=50:
        allhigh.append(k)
        if r[9]==8:
            flagged.append([drug,line,old[k][0],no,len(y),min(y),min(raw),r4(min(y-sd)),r[7],old[k][1][10],r[9]])
print('Curves',Counter(len(vector(r[4])) for _,r in new.values()),'at 8',sum(r[9]==8 for _,r in new.values()),'above throughout',len(allhigh))
print('Above throughout at 8',len(flagged),Counter(x[0] for x in flagged),'strict',sum(x[5]>50 for x in flagged),'raw',sum(x[6]>=50 for x in flagged),'SD strict',sum(x[7]>50 for x in flagged))
save('both_releases','compound primary_name March_row November_row doses min_norm_pct min_raw_pct min_norm_minus_SD_pct fit March_IC50 November_IC50',flagged)
def dominance(keys,col,margin=0):
    full=[k for k in keys if len(vector(new[k][1][4]))==8]
    dose={tuple(vector(new[k][1][4])) for k in full}
    assert len(dose)==1
    y=np.array([-vector(new[k][1][col]) for k in full])
    ic=np.array([new[k][1][9] for k in full])
    lead=y[:,None,:]-y[None,:,:]
    ordered=(lead.min(axis=2)>=margin)&(lead.max(axis=2)>0)
    rev=ordered&(ic[:,None]>ic[None,:])
    tie=ordered&(ic[:,None]==ic[None,:])
    eight=ic==8
    suspect=(y.min(axis=1)>=50)&eight
    return [len(full),count(ordered),count(tie),count(rev),count(rev&eight[:,None]),count(rev&suspect[:,None]),count(rev&~suspect[:,None]&~suspect[None,:]),count(ordered&~suspect[:,None]&~suspect[None,:])]
pac=drugs['Paclitaxel']
out=[]
for drug,ks in sorted(drugs.items()):
    out.append([drug,'normalized',0]+dominance(ks,5))
print('Others',np.sum([a[3:] for a in out if a[0]!='Paclitaxel'],axis=0))
out.extend([['Paclitaxel',label,margin]+dominance(pac,col,margin) for col,margin,label in [(5,10,'normalized'),(13,0,'raw')]])
save('order','drug activity margin_pp n_complete ordered tied reversed reversed_stronger_at_8 reversed_stronger_flagged reversed_omit_flags ordered_omit_flags',out)
for a in out:
    if a[0]=='Paclitaxel':print(a)
print('Paclitaxel at 8',Counter('all' if min(y)>=50 else 'none' if max(y)<50 else 'mixed' for k in pac if new[k][1][9]==8 for y in [-vector(new[k][1][5])]))
for name in ('KMS-11','KMS-12-BM','SIG-M5'):
    key=(name,'Paclitaxel')
    r=new[key][1]
    print(name,old[key][0],new[key][0],r[9],[(r[j],1+sum(new[k][1][j]>r[j] for k in pac)) for j in (11,15)])
print('IC50 ratio',8/new['KMS-12-BM','Paclitaxel'][1][9])
annotation={r[1]:r for r in rows(1)}
included={k:r for k,r in annotation.items() if r[15]==1}
print('S1 and S11',len(annotation),len(included),len({k[0] for k in new}),len(set(annotation)&{k[0] for k in new}))
notes=Counter(r[9] for r in included.values() if r[9])
print('Repeated note groups',sum(n>1 for n in notes.values()),sum(n for n in notes.values() if n>1))
print('S2 distinct assays, genome changes and genes',*[len({r[j] for r in rows(2)}) for j in [0,17,4]])
groups=[]
for idx in [3,4,5]:
    matrix=rows(idx)
    labs=[str(x).strip() for x in matrix[0][2:]]
    assert labs==[r[1].strip() for r in matrix[1:]]
    m=np.array([r[2:] for r in matrix[1:]],float)
    print('S'+str(idx),len(labs),np.median(np.diag(m)),count(m.max(axis=1)==np.diag(m)),count(m.max(axis=0)==np.diag(m)))
    for i,name in enumerate(labs):
        j=m[i].argmax()
        groups.append([idx,name,r4(m[i,i]),1+count(m[i]>m[i,i]),labs[j],r4(m[i,j])])
save('matches','table cell_line_group own_r own_rank highest_tumour highest_r',groups)
def utest(x,b):
    res=stats.mannwhitneyu(x[b],x[~b],alternative='two-sided',method='asymptotic',use_continuity=True)
    return [count(b),count(~b),r4(res.statistic/(sum(b)*sum(~b))),float(res.pvalue)]
def condition(k,rule):
    r=new[k][1]
    y=-vector(r[5])
    if min(y)>=50 and (r[9]==8 or rule=='all_low'):
        if rule=='omit':return np.nan
        if rule in ('low','all_low'):return vector(r[4])[0]
    return r[9]
def blood(line):
    return included[line][8]=='haematopoietic'
scenarios=[]
for rule in ('printed','omit','low','all_low'):
    keys=[k for k in pac if np.isfinite(condition(k,rule))]
    val=np.array([-condition(k,rule) for k in keys])
    corr=[r4(stats.spearmanr(val,[new[k][1][col] for k in keys]).statistic) for col in (11,15)]
    sub=[k for k in keys if k[0] in included]
    stat=utest(np.array([-condition(k,rule) for k in sub]),np.array([blood(k[0]) for k in sub]))
    scenarios.append([rule,len(keys),*corr,*stat])
print('Paclitaxel scenarios',scenarios)
save('ranking','IC50_handling all_n rho_November_norm rho_March_raw blood_n solid_n probability_blood_higher Mann_Whitney_p',scenarios)
effects=[]
percentiles=defaultdict(dict)
for drug,ks in sorted(drugs.items()):
    take=[k for k in ks if k[0] in included]
    ha=np.array([blood(k[0]) for k in take])
    mm=np.array([included[k[0]][7]=='multiple_myeloma' for k in take])
    if drug in ['Topotecan','Irinotecan']:
        print(drug,'max S1 group, linked and marked',*[Counter(d[k[0]][7] for k in ks if k[0] in d).most_common(1) for d in (annotation,included)])
    for label,col in [('raw',15),('normalized',11)]:
        area=np.array([new[k][1][col] for k in take])
        for k,rk in zip(take,stats.rankdata(area)/len(take)):
            percentiles[(label,k[0])][drug]=rk
        for key,v,b in [('blood_vs_solid',area,ha),('myeloma_vs_other_blood',area[ha],mm[ha])]:
            stat=utest(v,b)
            effects.append([drug,label,key,r4(np.median(v[b])),r4(np.median(v[~b])),*stat])
save('area','drug area comparison median_1 median_2 n1 n2 probability_1_higher Mann_Whitney_p',effects)
for label in ('raw','normalized'):
    for compare in ('blood_vs_solid','myeloma_vs_other_blood'):
        sel=[a for a in effects if a[1]==label and a[2]==compare]
        print('Highest',max(sel,key=lambda a:a[-2]),'above half',sum(a[-2]>.5 for a in sel))
    print('Ewing and controls',label,[(name,count(np.array(list(percentiles[label,name].values()))>.9),r4(percentiles[label,name]['Irinotecan'])) for name in ['MHH-ES-1','SK-ES-1','TC-71','HCC-56','SK-HEP-1']])
print('Pearson r = .2, two-sided',[(n,2*float(stats.t.sf(.2*np.sqrt((n-2)/.96),n-2))) for n in [32,76,96,97]])
