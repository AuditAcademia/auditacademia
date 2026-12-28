"""Check the replay summaries. TSV values are exported reviewer scenarios, not authors' outputs."""
import csv
from pathlib import Path
import numpy as np
from scipy.stats import ttest_ind
data={}
scale={}
with Path(__file__).with_name('bench.tsv').open(encoding='utf8') as f:
    it=csv.reader(f,delimiter='\t')
    cols=next(it)[9:]
    for r in it:
        build,stage,p,a,h,n,s,c,y=r[:9]
        key=build,stage,int(p),a,int(h),int(n),c,y
        assert key not in data
        scale[int(n)]=s
        data[key]=np.array(r[9:],float)
assert len(scale)==66 and len(cols)==18
od=np.array([.39,.47,.56,.45,.47,.43,.44,.48,.50,.53,.41,.44,.41,.39,.41,.58,.47,.47])
def get(build,p=5,a='GAUSSIAN',h=10,c='M0',stage='sweep',y='Area'):
    return np.array([data.get((build,stage,p,a,h,n,c,y),np.full(18,np.nan)) for n in range(5,71)])
def heavy(v,p):
    mn=get(v,p,c='MN')
    for i,k in enumerate(range(5,71)):
        if scale[k]=='Mn+Mn1':mn[i]+=get(v,p,c='MN1')[i]
    assert np.isfinite(mn).sum()==39*18
    return mn
def summarize(v,w,p,a='GAUSSIAN',h=10):
    x,z=get(v,p,a,h),get(w,p,a,h)
    assert np.isfinite(x+z).all()
    d=np.linalg.norm(z,axis=1)
    rel=np.linalg.norm(x-z,axis=1)/np.where(d==0,np.nan,d)
    print(v,w,p,a,h,'identical rows',np.all(x==z,axis=1).sum(),'relative L2 over 10 percent',sum(rel>.1),'undefined',sum(d==0),'median',round(float(np.nanmedian(rel)),6))
    if a=='GAUSSIAN':
        low=x.sum(1)<.9*z.sum(1)
        lost=((x==0)&(z>0)).any(1)
        internal=heavy(v,p).sum(1)<.9*heavy(w,p).sum(1)
        print('area lower by over 10 percent, lost in any file, internal lower, union',sum(low),sum(lost),sum(internal),sum(low|lost|internal))
for p in [5,10,20]:
    for w in ['smooth','center','ultimate']:summarize('regular',w,p)
for h in [5,10]:
    for w in ['smooth','ultimate']:summarize('regular',w,20,'SAVGOL',h)
for v in ['regular','center','ultimate']:
    m=get(v)
    den=heavy(v,5)
    print(v,'zero denominators',np.sum(den==0),'positive numerator over zero',np.sum((den==0)&(m>0)))
    assert scale[16]=='Mn'
    x=m[11];y=den[11]
    print('PEP WT malate sample 3',x[5],y[5])
    z=np.divide(x,y,out=np.full(18,np.nan),where=y>0)*.45/od
    for i in [3,6]:
        a,b=z[i:i+3],z[i+9:i+12]
        print('PEP',cols[i],np.round(a,4),np.round(b,4))
        for label,xx,yy in [('fill zero',np.nan_to_num(a),np.nan_to_num(b)),('omit undefined',a[np.isfinite(a)],b[np.isfinite(b)])]:
            print(label,len(xx),len(yy),'pooled and Welch',*(round(float(ttest_ind(xx,yy,equal_var=k).pvalue),9) for k in [True,False]))
for v in ['regular','ultimate']:
    a=get(v,20);b=get(v,20,stage='normtest')
    ok=(b>0)&(a>0)
    ratios=(b[ok]/(a/od)[ok])
    print(v,'internal scaling vs external, positive cells, rows and range',len(ratios),ok.any(1).sum(),ratios.min().round(6),ratios.max().round(6))
    print('3PG first retention time before and after',*[get(v,20,stage=s,y='ObsRt' if s=='sweep' else 'RetentionTime')[34-5,0] for s in ['sweep','normtest']])
