"""Supplement to check.py. Run python trace.py SOURCE_DIR. Does not impute observations into evidence."""
from check import *
from scipy.optimize import minimize_scalar
# Test whether an alternative 5-value export with only one changed column also fits.
rows=[['arm','day','compatible_one_replacement_columns','compatible_extra_low','compatible_extra_high']]
grid=[['arm','tolerance_mm3','n_paths_days_29_to_39','n_paths_all_six_dates','n_paths_best_one_replacement','n_unchanged_subsets_sizes_2_to_5','single_path_factors','day29_min','day29_max','best_start','maximum_error']]
fits=[['arm','day','listed_5_mean','listed_5_SD','PDF_mean','PDF_half_bar','candidate_sixth_not_an_observation','model_mean','model_SD','mean_error','SD_error']]
K=[1.039,1.139,1.239,1.339,1.439]
paths=np.array(list(itertools.product(K,repeat=5)))
factors=np.c_[np.ones(len(paths)),np.cumprod(paths,axis=1)]
def sdadd(x,y):
    n=x.shape[1];return np.sqrt((n-1)/n*x.var(axis=1,ddof=1)+(y-x.mean(axis=1))**2/(n+1))
def viable(z,p,tol,f):
    # Intersect all means and SD intervals analytically. Require a positive input.
    n=z.shape[1];lower=np.maximum(0,(n+1)*(p[:,0]-tol)-z.sum(1)); upper=(n+1)*(p[:,0]+tol)-z.sum(1)
    center=z.mean(1);var=z.var(axis=1,ddof=1)*(n-1)/n
    sqhi=((p[:,1]+tol)**2-var)*(n+1)
    if (sqhi<0).any():return {}
    radhi=np.sqrt(sqhi);radlo=np.sqrt(np.maximum(0,(np.maximum(0,p[:,1]-tol)**2-var)*(n+1)))
    intervals=[]
    for lo,hi,a,t,w in zip(lower,upper,center,radlo,radhi):
        options=[(max(lo,a-w),min(hi,a+w))] if t==0 else [(max(lo,a-w),min(hi,a-t)),(max(lo,a+t),min(hi,a+w))]
        intervals.append([q for q in options if q[0]<=q[1]])
    ok={}
    for combo in itertools.product(*intervals):
        low=(np.array(combo)[:,0]/f).max(1);high=(np.array(combo)[:,1]/f).min(1)
        for k in np.where(low<=high)[0]:ok.setdefault(k,[]).append((low[k],high[k]))
    return ok
for i in [1,2]:
    x=groups(v)[i];e=[r for r in infer[1:] if r[0]==names[i]]
    for j,r in enumerate(e):
        matches=[]
        for h in range(5):
            a=np.delete(x[j],h)[None,:]
            if r[5]==None or viable(a,np.array([r[4:6]]),2,np.ones((1,1))):matches.append(col((8 if i==1 else 13)+h))
        rows.append([r[0],r[1],','.join(matches),r[2],r[3]])
    z=x[-6:];p=np.array([r[4:6] for r in e[-6:]])
    for tol in [.5,1,1.3,1.5,2,3,5,10]:
        hits=viable(z,p,tol,factors)
        early=viable(z[:-1],p[:-1],tol,factors[:,:-1])
        replace=[len(viable(np.delete(z,k,axis=1),p,tol,factors)) for k in range(5)]
        subsets=[u for n in range(2,6) for u in itertools.combinations(range(5),n)]
        fitsub=sum(max(abs(np.c_[z[:,u].mean(1),z[:,u].std(1,ddof=1)]-p).ravel())<=tol for u in subsets)
        row=[names[i],tol,len(early)//5,len(hits),max(replace),fitsub]
        if len(hits)==1:
            k=next(iter(hits));f=factors[k];lo,hi=hits[k][0]
            predict=lambda a:np.c_[(z.sum(1)+a*f)/6,sdadd(z,a*f)]
            obj=lambda a:np.abs(predict(a)-p).max()
            opt=min((minimize_scalar(obj,bounds=b,method='bounded') for b in hits[k]),key=lambda o:o.fun)
            row += [','.join(map(str,paths[k])),lo,hi,opt.x,opt.fun]
            if tol==2:
                for t,day in enumerate(vdays[-6:]):
                    fits.append([names[i],day,z[t].mean(),z[t].std(ddof=1),*p[t],f[t]*opt.x,*predict(opt.x)[t],*(predict(opt.x)-p)[t]])
                print('late',row)
        grid.append(row)
write('grid_sensitivity',grid);write('single_replacement',rows);write('possible_curves',fits)
res=[['interval','factor','compatible','n','allowed_abs_residual','minimum_abs_error']]
for i,ks in [(0,[1.4167,17/12,167/118]),(1,[1.6993,1.69932])]:
    for k in ks:
        dist=abs(v[i+1]-k*v[i]);tol=.000005*(1+k)+1e-10
        res.append([str(vdays[i])+'-'+str(vdays[i+1]),k,sum(dist<tol),len(dist),tol,min(dist)])
write('multipliers',res)
# Other panels. Fig. 3l, last six data values. Dots are vectors, axes a bitmap.
f3=block('Fig.3',29,2,2,18)
rr=[['line','source_column','RSL3','ML162','ML162_minus_RSL3','RSL3_PDF_approx','ML162_PDF_approx','plotted_difference']]
ds=paper[5].get_drawings()
for j in range(6):
    a,c=f3[:,12+j];arm=int(j>=3);idx=[505,496][arm]+j%3
    ys=[]
    for t in [0,3]:
        box=ds[idx+t]['rect'];x=(box.x0+box.x1)/2;y=(box.y0+box.y1)/2
        ys.append((556.50-y)/.954)
        marker('3l',arm,x,556.50-.954*[a,c][int(t/3)])
    assert abs(c-a-10.78)<1e-12
    rr.append([['sg3','sg4'][arm],col(14+j),a,c,c-a,*ys,ys[1]-ys[0]])
write('cell_death',rr)
print('3l',np.max(np.abs(np.array([r[5:7] for r in rr[1:]])-f3[:,12:].T)))
write('cell_contrasts',[['drug','line','mean_no_OE','mean_OE','difference_pp']]+[[drug,line,t.mean(),u.mean(),t.mean()-u.mean()] for drug,r in zip(['RSL3','ML162'],f3) for line,t,u in zip(['sg3','sg4'],np.split(r[6:12],2),np.split(r[12:],2))])
# Fig. 1f vertical relationships, unrounded literal decimals of the shortest reserialization.
z=block('Fig.1',21,2,3,12)
r=[['column','6250','25000','100000','predicted_25000','predicted_100000']]
for j,(a,b0,c) in enumerate(z.T):
    q=[float((D(str(a))*D(k)).quantize(D('.0001'),rounding=ROUND_HALF_UP)) for k in ['0.5','0.447']]
    assert q==[b0,c];r.append([col(j+2),a,b0,c,*q])
write('viability',r)
# S5a. No data for sg2 in this block.
z=block('Fig.S5',3,2,5,12);ds=supp[8].get_drawings()
r=[['series','day','mean','SD','PDF_mean','PDF_SD']]
for arm,(title,idx,ix) in enumerate([('sgCtrl',47,0),('KEAP1 sg3',39,1),('FSP1 sg1',31,2),('FSP1 sg2',22,None),('FSP1 sg3',13,3)]):
    for j,o in enumerate(ds[idx]['items']):
        X,Y=o[-1];scale=(192.58545-96.107)/200
        bars=[e['rect'].height/2/scale for e in ds if len(e['items'])==3 and e['type']=='s' and e['color']==ds[idx]['color'] and abs((e['rect'].x0+e['rect'].x1)/2-X)<.025 and abs((e['rect'].y0+e['rect'].y1)/2-Y)<.06]
        a=np.split(z[j],4)[ix] if ix!=None else None
        if a is not None:marker('S5a',arm,X,192.58545-scale*a.mean(),scale*a.std(ddof=1))
        r.append([title,j,a.mean() if a is not None else '',a.std(ddof=1) if a is not None else '',(192.58545-Y)/scale,bars[0] if bars else ''])
write('S5a',r)
# Scale identity and sensitivity comparison for the 0.1 mm example.
zz=block('Fig.6',31,3,8,32)
r=[['panel','axis_resolution_mm','fits','count']]
for name,x in [('6n',v),('6j',zz),('4c',block('Fig.4',2,2,6,27)),('S5d',block('Fig.S5',18,2,6,12))]:
    for step in [.1,.01]:
        y=clean(x);width=np.arange(1,round(20/step)+1)*step
        length=np.rint(2*y[:,None]/width**2/step)*step
        ok=(abs(.5*length*width**2-y[:,None])<=.00000501)&(length>0)&(length<=20)
        r.append([name,step,sum(ok.any(axis=1)),len(y)])
write('caliper',r)
# Repeat numerical screens before packaging. Pin key results to catch PDF library/version drift.
assert sum(abs(r[9])<2 and abs(r[10])<2 for r in graph[1:] if r[0]=='6n' and r[8]!=None)==18
assert len([r for r in s2[1:] if r[-1]!=None])==17
assert len(fits)==13 and max(abs(v0) for rr0 in fits[1:] for v0 in rr0[-2:])<1
assert len(pair)==23 and len(rr)==7
