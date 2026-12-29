"""Cell-level arithmetic and missingness audit of the Dryad tables. Reads local CSVs only."""
from pathlib import Path
import csv,re,sys,math,collections,hashlib,itertools
import numpy as np
def load(p):
    with p.open('r',encoding='latin1',newline='') as f:return list(csv.reader(f))
def stamp(s):
    a=list(map(int,s.split(':')))
    return 60*a[0]+a[1]+(a[2] if len(a)>2 else 0)/60
def number(s):
    try:return float(s.strip())
    except ValueError:return np.nan
def matrix(r):
    timed=[i for i,t in enumerate(r) if t and re.fullmatch(r'\d+:\d+(?::\d+)?',t[0])]
    head=timed[0]-1
    assert timed==list(range(head+1,head+1+len(timed)))
    return head,r[head],np.array([stamp(r[i][0]) for i in timed]),np.array([[number(s) for s in r[i]] for i in timed])
def dims(r):
    return len(r),max(map(len,r)),sum(np.isfinite(number(s))for t in r for s in t)
def err(a,b,eps=1e-7):
    joint=np.isfinite(a)&np.isfinite(b)
    bad=(joint&(abs(a-b)>eps))
    missing=(np.isfinite(a)&~np.isfinite(b))
    extra=(np.isfinite(b)&~np.isfinite(a))
    return [int(u.sum()) for u in (joint,bad,missing,extra)]
import fitz
import numpy as np
def verify(T,five,six,green):
    doc=fitz.open(T/'final.pdf')
    page=doc[2]
    ref,=[k for k in page.get_images()if k[2:4]==(743,322)]
    pix=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(doc,ref[0]))
    mat=np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,3)
    x0,y0,x1,y1=page.get_image_rects(ref[0])[0]
    x=(x0+(np.arange(pix.width)+.5)*(x1-x0)/pix.width-341.0)*168/(516.6-341)
    y=(579.6-y0-(np.arange(pix.height)+.5)*(y1-y0)/pix.height)*7/(659.1-579.6)
    mask=(mat.max(2)<70)
    sel=(x>=24)&(x<=168)&(mask.any(0))
    tr=np.array([np.median(y[mask[:,k]]) for k in np.flatnonzero(sel)])
    print('Figure 5c, black line, 24 to 168 h. Columns, median absolute error in log units')
    d=[]
    for a in (five,six,green):
        b=np.interp(x[sel],np.arange(len(a))/6,a)
        e=np.abs(b-tr);d.append(e)
        print(len(tr),round(np.median(e),5),round(e.mean(),5))
    print('Closer to five than six',int(np.sum(d[0]<d[1])))
    coords=[((b.x0+b.x1)/2,(b.y0+b.y1)/2)for k in page.get_drawings()for b in [k['rect']] if k['type']=='f' and 330<b.x0<445 and 495<b.y0<550 and 3.2<b.width<3.6]
    assert len(coords)==9
    print('5a plotted units by chronological position', [round(8-(y-min(v for _,v in coords))/6.18)for _,y in sorted(coords)])
from decimal import Decimal
def audit(source):
    tabs={p.stem[22:]:load(p) for p in sorted(source.glob('Blount et al Nat 2012 *.csv'))}
    assert len(tabs)==23
    for k,v in tabs.items():print(k,*dims(v))
    data={k:matrix(v) for k,v in tabs.items() if k.endswith(('raw','transformed'))}
    count=collections.Counter()
    print('Time tables, rows, raw numeric cells, transformed replicates, means, positive inputs, exact zeros, negative inputs, log mismatch, mean mismatch, means with reduced n')
    for k,(h,lab,t,x) in data.items():
        assert np.array_equal(t,np.arange(len(t))*10)
        count['timestamps']+=len(t)
        if not k.endswith('transformed'):
            count['raw numbers']+=int(np.isfinite(x).sum())
            if 'Blank Average' in lab:
                assert np.allclose(x[:,5],x[:,1:5].mean(axis=1),rtol=0,atol=1e-9)
                count['blank means']+=len(t)
            continue
        name=k[:-12]
        src=('fig 4b' if name=='fig 4c' else name)+' raw'
        g,hdr,tx,raw=data[src]
        assert (tx==t).all()
        blanks=[i for i,r in enumerate(hdr) if ('Blank' in r or r.startswith('DM25'))and 'Average' not in r]
        groups=[list(idx) for yes,idx in itertools.groupby(range(1,len(lab)),key=lambda i:bool(lab[i])) if yes]
        detail=collections.Counter()
        for ix,idx in enumerate(groups):
            label=lab[idx[0]]
            cols=[i for i,v in enumerate(hdr) if v.strip()==label.strip()]
            assert len(cols)==len(idx)-1,(k,ix,cols,idx)
            b=blanks
            if name=='fig 5c':b=blanks[5:] if ix==3 else blanks[:5]
            if name in ('fig 6c','fig 6d'):b=[2,4,5]
            v=raw[:,cols]
            assert np.isfinite(v).all()
            ref=raw[:,b].mean(axis=1)
            # All raw readings are multiples of 0.0001. Compare in integer units before taking a log.
            assert np.max(abs(raw[:,cols+b]*1e4-np.rint(raw[:,cols+b]*1e4)))<1e-8
            delta=np.rint(v*1e4)*len(b)-np.rint(raw[:,b]*1e4).sum(axis=1)[:,None]
            z=np.log(np.where(delta>0,delta/(1e4*len(b)),np.nan))
            q=x[:,idx[:-1]];m=x[:,idx[-1]]
            den=np.isfinite(q).sum(1)
            with np.errstate(invalid='ignore',divide='ignore'):
                mu=np.nansum(q,axis=1)/den
            a=err(z,q);c=err(mu,m)
            detail.update({'source slots':q.size,'transformed readings':int(np.isfinite(q).sum()),'means':int(np.isfinite(m).sum()),'positive':int((delta>0).sum()),'zeros':int((delta==0).sum()),'negative':int((delta<0).sum()),'log exceptions':sum(a[1:]),'mean exceptions':sum(c[1:]),'reduced n':int(((den<len(cols))&(den>0)).sum()),'no n':int((den==0).sum())})
            if any(a[1:]):
                for i,j in zip(*np.where((delta<=0)&np.isfinite(q))):
                    r=tabs[src][i+g+1]
                    exact=Decimal(r[cols[j]])-sum(Decimal(r[q]) for q in b)/len(b)
                    residual=v[i,j]-ref[i]
                    print('Background tie, CSV row, raw column, transformed column, exact difference, binary difference, stored, log residual, mean, omitting tie',i+h+2,cols[j]+1,idx[j]+1,exact,residual,q[i,j],round(math.log(residual),8),m[i],round(np.nanmean(np.delete(q[i],j)),9))
            if name in ('fig 6c','fig 6d'):
                # Diagnostics only. What happens with all labeled background columns?
                full=v-raw[:,blanks].mean(1)[:,None]
                print(name,ix,'using four references vs three. Positive cells',int((full>1e-12).sum()),int((delta>0).sum()),'rows with no positive using four',int((full.max(axis=1)<1e-12).sum()))
            if name=='fig 5c':
                print('5c series, available columns, mean contributor range',ix+1,len(cols),int(den.min()),int(den.max()))
        print(name,len(tx),int(np.isfinite(raw).sum()),*[detail[k] for k in ['transformed readings','means','positive','zeros','negative','log exceptions','mean exceptions','reduced n']])
        count.update(detail)
    print('Totals including the repeated subset in 4c',dict(count))
    ra=data['fig 4b raw'][3];rb=data['fig 5c raw'][3]
    cross=[(i,j)for i in range(2,ra.shape[1])for j in range(2,rb.shape[1]) if np.array_equal(ra[:,i],rb[:,j])]
    print('Identical 4b and 5c raw trajectories, 1-based columns',len(cross),[(i+1,j+1)for i,j in cross])
    assert [i for i,j in cross if j in range(2,7)]==[2,3,4,5,7]
    a=data['fig 4b transformed'][3];b=data['fig 5c transformed'][3]
    c=data['fig 4c transformed'][3]
    assert np.allclose(a[:,list(range(17,25))+list(range(33,40))],c[:,1:],equal_nan=True)
    print('Figure 4c numerical subset',int(np.isfinite(c).sum()))
    five,six,green=b[:,6],a[:,7],b[:,-1]
    print('Maximum absolute deviation from 5c mean after each omission')
    print([round(float(np.max(abs(np.nanmean(np.delete(a[:,1:7],i,axis=1),axis=1)-five))),10)for i in range(6)])
    print('At labeled ticks. Hour, five, six, comparator, exp of five minus six')
    for i in range(0,1009,144):print(i//6,*np.round([five[i],six[i],green[i],np.exp(five[i]-six[i])],6))
    sel=slice(144,1009)
    f,s,g=[v[sel] for v in (five,six,green)]
    print('24 through 168 h, rows, five above comparator, six above comparator, order switches, median ratio of geometric means',len(s),sum(f>g),sum(s>g),sum((s-g)*(f-g)<0),round(np.median(np.exp(f-s)),6))
    print('5th replicate positive logs',int(np.isfinite(a[:,5]).sum()),'rows lowest',int((a[:,5]==np.nanmin(a[:,1:7],axis=1)).sum()))
    bl=data['fig 6c raw'][3][:,2:6]
    assert np.array_equal(bl,data['fig 6d raw'][3][:,2:6])
    print('6c and 6d shared background medians',np.median(bl,axis=0),'D highest',int(np.sum(bl[:,1]>bl[:,[0,2,3]].max(1))))
    print('6abc reference subset matches',np.array_equal(bl[:,[0,2,3]],data['fig 6a raw'][3][:,2:5]),np.array_equal(bl[:,[0,2,3]],data['fig 6b raw'][3][:,2:5]))
    verify(source,five,six,green)
    e=tabs['Expression']
    checks=collections.Counter()
    for i,row in enumerate(e):
        if row[1].strip()=='Average':
            assert list(map(int,e[i-6][4:]))==list(range(0,1160,20))
            ar=np.array([list(map(float,r[4:])) for r in e[i-4:i]])
            mx=np.array([int(r[0]) for r in e[i-4:i]])
            assert np.array_equal(ar.max(1),mx)
            assert np.array_equal(np.floor(ar.mean(0)+.5),np.array(row[4:],float))
            checks.update({'observations':ar.size,'maxima':len(mx),'times and means':ar.shape[1]})
    print('Expression counts',dict(checks))
if __name__=='__main__':audit(Path(sys.argv[1]))
