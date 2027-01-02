"""Independent checks on the original source file. Usage: python -I audit.py cba"""
import sys, itertools, hashlib, zipfile, re
from collections import Counter
from pathlib import Path
from decimal import Decimal
from xml.etree import ElementTree as ET
import fitz
import numpy as np
import openpyxl
from openpyxl.utils import get_column_letter as col
from scipy import stats

folder=Path(sys.argv[1])
book=folder/'41467_2022_29905_MOESM4_ESM.xlsx'
supp=folder/'41467_2022_29905_MOESM1_ESM.pdf'
paper=folder/'article.pdf'
for p,h in [(book,'56d02b7a93de20c5a3c5dbc94aad0251f76f6e2f9a5491ae8dffe622b5fba75d'),
            (supp,'67f5cc9f645fc053620d7a6dca40ab3d233e22288e0124c585ec32f3419e1964'),
            (paper,'93065587b208484166740b4b7b4d8a5484fc628f5280588e6cca2fc597547e58')]:
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
w=openpyxl.load_workbook(book,read_only=True,data_only=False)
S={s.title:list(s.values) for s in w}
# Read OOXML separately to check formula and decimal precision, including hidden cells.
with zipfile.ZipFile(book) as z:
    sheets=[ET.fromstring(z.read(n)) for n in z.namelist() if re.fullmatch(r'xl/worksheets/sheet\d+.xml',n)]
    count=sum(len(sh.findall('.//{*}f')) for sh in sheets)
    print('worksheets',len(sheets),'formula elements',count)
    assert count==0
    def decimals(i):
        return {c.attrib['r']:Decimal(c.findtext('{*}v')) for c in ET.fromstring(z.read('xl/worksheets/sheet%d.xml'%i)).iterfind('.//{*}c') if c.get('t','n')=='n' and c.find('{*}v') is not None}
    exact=decimals(w.sheetnames.index('Fig.S2')+1)
def block(s,r,c,h,n):
    return np.array([row[c-1:c-1+n] for row in S[s][r-1:r-1+h]],float)
def arms(x,ns):
    return np.split(x,np.cumsum(ns)[:-1],axis=1)
def report(a,b):
    test=stats.ttest_ind(a,b,equal_var=True)
    ci=test.confidence_interval()
    print('means %.7g vs %.7g difference %.7g CI [%.7g, %.7g] unpaired two-sided P %.8g Welch %.8g'%
          (np.mean(a),np.mean(b),np.mean(a)-np.mean(b),ci.low,ci.high,test.pvalue,stats.ttest_ind(a,b,equal_var=False).pvalue))
def grid(x):
    # A sensitivity check, not an assumption about the instrument. Allow either dimension order.
    y=x[np.isfinite(x)]
    for h in (10,100):
        widths=np.arange(1,20*h+1)/h
        ll=np.rint(2*y[:,None]/widths**2*h)/h
        ok=(ll>0)&(ll<=20)&(np.abs(.5*ll*widths**2-y[:,None])<=.00000501)
        print('compatible with single dimension pair on %.2f mm grid, dimensions <=20 mm: %d/%d'%(1/h,ok.any(axis=1).sum(),len(y)))
v=block('Fig.6',52,2,10,22)
a=block('Fig.6',31,3,8,32)
f=block('Fig.4',2,2,6,27)
g=block('Fig.S5',18,2,6,12)
print('6n. Column order as supplied. Day ratios by interval, to six decimals.')
print('column',*map(int,block('Fig.6',53,1,9,1).ravel()))
r=v[1:]/v[:-1]
for i,x in enumerate(r.T):print(col(i+2),*['%.6f'%u for u in x])
print('day 15 to 20 and 20 to 25 counts',sorted(Counter(map(tuple,np.round(r[:2].T,6).tolist())).items()))
assert np.unique(np.round(r[:2],6),axis=1).shape[1]==4
for rr in (r[0],r[1],r[4:,:6],r[4:,6:16],r[4:,16:]):
    print('ratio counts',sorted(Counter(np.round(rr.ravel(),6).tolist()).items()))
for i,m in [(0,[1.28]*5),(10,[1.139]*5),(14,[1.139]*5),(15,[1.139]*5),(20,[.98,.98,.95,.95,.95]),(21,[.98,.98,.95,.95,.95])]:
    print(col(i+2),'day 29–42 max residual %.9f'%max(abs(v[5:,i]-v[4:-1,i]*m)))
print('Single caliper-pair compatibility, 0.00000501 volume tolerance. No grid specified in paper.')
for name,arr in [('6j',a),('6n',v),('4c',f),('S5d',g)]:
    print(name);grid(arr)
print('Fig 4c affine relations')
for sl,m,b in [(slice(0,9),1.456,-7.264),(slice(9,18),1.356,16),(slice(21,27),1.356,-12.88)]:
    print(col(sl.start+2),col(sl.stop+1),'day 30 = day 27 *',m,'plus',b,'max error %.9f'%np.max(abs(f[2,sl]-m*f[1,sl]-b)))
print('T:AB day 40 = 0.83 times day 45 max error %.9f'%np.max(abs(f[4,18:]-.83*f[5,18:])))
print('4c and S5d, common days',block('Fig.4',2,1,6,1).ravel())
assert np.array_equal(block('Fig.4',2,1,6,1),block('Fig.S5',18,1,6,1))
# Exploratory. Infer a scale from just the first point rounded to 2 decimals. Search all 27 x 12 pairs.
matches=[]
for j,i in itertools.product(range(12),range(27)):
    scale=round(g[0,j]/f[0,i],2)
    err=g[:,j]-scale*f[:,i]
    hit=abs(err)<=.000001
    if hit.sum()>=5:
        matches.append((j,i,scale,int(hit.sum())))
        print('S5d',col(j+2),'4c',col(i+2),'scale',scale,'differences',*['%.9f'%u for u in err])
assert len(matches)==6 and sum(t[-1] for t in matches)==35
print('check all day 45 values using discovery scales, no editing')
print('Fig.4c G7 x 1.35 = %.9f. Fig.S5 F23 = %.9f. Gap = %.9f'%(f[-1,5]*1.35,g[-1,4],g[-1,4]-f[-1,5]*1.35))
print('S2b RSL3 vs S2d FIN56. Decimal values read directly from workbook XML.')
print('S2b to S2d, after swapping the last two replicates. Pre-scale amounts subtracted:')
for i in range(10):
    offsets=[]
    for x,y,k in zip('BDC','BCD',['1.005','1.009','0.995']):
        a0=exact[x+str(i+2)];a1=exact[y+str(i+26)]
        offset=(a0-a1/Decimal(k)).quantize(Decimal('0.1'))
        assert abs((a0-offset)*Decimal(k)-a1)<Decimal('1e-15')
        offsets.append(offset)
    print(i+2,i+26,*offsets)
    assert offsets==([Decimal('.3'),Decimal('.4'),Decimal('.4')] if i==6 else [0,0,0])
print('S2c shared dose-response curves. Each dose has a multiplier interval relative to row zero.')
for panel,start in [('b',2),('c',14),('d',26)]:
    z=block('Fig.S2',start,2,10,6)
    for label,b in zip(['EV','OE'],np.split(z,2,axis=1)):
        lo=((b-.0005)/b[0]).max(1);hi=((b+.0005)/b[0]).min(1)
        print(panel,label,'nonbaseline doses fitting one multiplier within .0005',sum(lo[1:]<=hi[1:]),'/9')
        if panel=='c':
            mid=(lo+hi)/2
            print('factors',*['%.8f'%q for q in mid])
            print('max reconstruction error %.9f'%abs(b-mid[:,None]*b[0]).max())
            assert (lo<=hi).all()
print('Endpoint checks. Each column counts once. Raw tests unless indicated.')
for nam,z in [('4c',np.split(f[-1],3)),('4d',block('Fig.4',10,3,3,9))]:
    print(nam,'per arm',list(map(len,z)));report(z[1],z[0]);report(z[1],z[2])
print('S5d FSP1 OE vs EV, each day separately')
for row in g:report(row[6:],row[:6])
print('S5d one six-visit average per column, conditional on fixed identities')
report(g[:,6:].mean(0),g[:,:6].mean(0))
print('S5e weights, OE vs EV')
report(*block('Fig.S5',26,2,2,6)[::-1])
print('6n day 42, 6o weights, 6k weights. Control, 4-CBA, RT, combination.')
for name,z in [('6n',[u[-1] for u in arms(v,[6,5,5,6])]),('6o',block('Fig.6',64,2,6,4).T),('6k',block('Fig.6',41,2,8,4).T)]:
    z=[x[np.isfinite(x)] for x in z]
    print(name,[(len(x),round(float(x.mean()),6)) for x in z])
    print('combination minus RT');report(z[3],z[2])
    df=sum(map(len,z))-4;v0=sum(sum((x-x.mean())**2) for x in z)/df
    d=sum(s*x.mean() for s,x in zip([1,-1,-1,1],z))
    se=np.sqrt(v0*sum(1/len(x) for x in z));err=se*stats.t.ppf(.975,df)
    print('absolute-scale interaction %.8g [%.8g, %.8g] P %.8g'%(d,d-err,d+err,2*stats.t.sf(abs(d)/se,df)))
    if name=='6o':
        for i,j in [(0,1),(0,2),(0,3),(1,3),(2,3)]:
            t=abs(z[i].mean()-z[j].mean())/np.sqrt(v0*(1/len(z[i])+1/len(z[j])))
            p=2*stats.t.sf(t,df)
            print(i,j,'ordinary Student %.8g pooled 4-arm error x6 %.8g Sidak %.8g'%(stats.ttest_ind(z[i],z[j]).pvalue,min(6*p,1),1-(1-p)**6))
# Vector graph audit. Axis coordinates in PDF points. Select line paths by location and segment count.
def digitize(path,page,x0,ytop,ybase,maximum,n,labels,groups):
    doc=fitz.open(path);lines=doc[page-1].get_drawings()
    paths=[e for e in lines if abs(e['rect'].x0-x0)<.1 and abs(e['rect'].y1-ybase)<.15 and e['rect'].width>55 and len(e['items'])==n]
    assert len(paths)==len(groups)
    for name,z,line in zip(labels,groups,sorted(paths,key=lambda e:e['items'][-1][-1].y)):
        pts=np.array([(o[-1].x,o[-1].y) for o in line['items']])
        ys=(ybase-pts[:,1])*maximum/(ybase-ytop)
        print(name,'plotted',*['%.1f'%u for u in ys])
        print('table',*['%.1f'%u for u in z.mean(1)])
        print('plot minus table',*['%.1f'%u for u in ys[-len(z):]-z.mean(1)])
print('Graph coordinates. Approximate in printed scale. Only compare shared time points.')
digitize(paper,11,92.966,541.780,626.168,2000,12,['6n control','6n CBA','6n RT','6n both'],arms(v,[6,5,5,6]))
digitize(paper,8,450.651,349.384,421.037,2000,7,['4c KEAP1','4c control','4c double'],[f[:,9:18],f[:,:9],f[:,18:]])
digitize(supp,9,80.26,265.8535,348.0716,1500,10,['S5d OE','S5d EV'],[g[:,6:],g[:,:6]])

# Test whether the plotted mean and SD could come from adding one unlisted value to the five.
# Scan possible graph coordinates within +/- 2 numerical units. This is a compatibility
# test, not identification of an animal or an imputation for use in any test.
print('6n extra-observation diagnostic. Tolerance 2 graph units per coordinate.')
doc=fitz.open(paper);draw=doc[10].get_drawings()
curves=sorted([e for e in draw if abs(e['rect'].x0-92.966)<.1 and abs(e['rect'].y1-626.168)<.15 and len(e['items'])==12],key=lambda e:e['rect'].y0)
for i,t in enumerate(arms(v,[6,5,5,6])):
    line=curves[i];rows=[]
    for j,o in enumerate(line['items'][-10:]):
        x,y=o[-1]
        bars=[e['rect'] for e in draw if e['type']=='s' and e['color']==line['color'] and abs(e['rect'].x0-x)<.05 and e['rect'].width<.05 and abs((e['rect'].y0+e['rect'].y1)/2-y)<.05]
        if not bars:continue
        assert len(bars)==1
        mean=(626.168-y)*2000/84.388;sd=bars[0].height*1000/84.388
        row=t[j];d=max(abs(row.mean()-mean),abs(row.std(ddof=1)-sd))
        if len(row)==5:
            candidates=6*(mean+np.linspace(-2,2,4001))-row.sum()
            sd6=np.sqrt((4*row.var(ddof=1)+(5/6)*(candidates-row.mean())**2)/5)
            possible=(abs(sd6-sd)<=2)&(candidates>0)
            rows.append((d<=2,possible.any()))
            print(['control','4-CBA','RT','both'][i],'day',int(S['Fig.6'][51+j][0]),'plot %.1f +/- %.1f, five %.1f +/- %.1f'%(mean,sd,row.mean(),row.std(ddof=1)), 'compatible 6th range', (round(float(candidates[possible].min()),1),round(float(candidates[possible].max()),1)) if possible.any() else None)
        else:rows.append((d<=2,False))
    print('arm',i,'readable bars',len(rows),'listed values fit',sum(x[0] for x in rows),'five plus one fit',sum(x[1] for x in rows))
