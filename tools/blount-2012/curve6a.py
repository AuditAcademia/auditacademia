"""Compare published aggregate to plotted ink in both source copies, no author code needed."""
import csv,re,collections,hashlib,itertools
from pathlib import Path
import numpy as np
import fitz
import sys
T = Path(sys.argv[1]) if len(sys.argv)>1 else Path('source')
def series(panel='fig 6a',kind='transformed'):
 with (T/('Blount et al Nat 2012 '+panel+' '+kind+'.csv')).open(encoding='latin1') as f:
  rows=list(csv.reader(f))
 data=[r for r in rows if r and re.fullmatch(r'\d+:\d+(?::\d+)?',r[0])]
 labels=rows[rows.index(data[0])-1][1:]
 return labels,np.array([[float(v) if v else np.nan for v in row[1:]] for row in data]).T
def traces(source):
 # Axis calibrations from r3l1c7-3, independent timing and ink comparisons.
 src=fitz.open(T/('final.pdf' if source=='publisher' else 'PMC3461117.1.pdf'))
 if source=='publisher':
  p=src[3]; img,=[k for k in p.get_images() if k[2]==398]
  pm=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(src,img[0]))
  u,v,a,b=p.get_image_rects(img[0])[0]
  x=(np.arange(pm.width)+0.5)*(a-u)/pm.width+u
  y=(np.arange(pm.height)+0.5)*(b-v)/pm.height+v
  x=(x-326.176)*96/(419.705-326.176)
  y=(63.356-y)*7/(123.770-63.356)
 else:
  p=src[20]; im,=p.get_images();pm=fitz.Pixmap(src,im[0])
  x=((np.arange(pm.width)+0.5)/2-115)*96/(505-115)
  y=(19-(np.arange(pm.height)+0.5)/2)*7/(270.5-19)
 rgb=np.frombuffer(pm.samples,np.uint8).reshape(pm.height,pm.width,3).astype(int)
 r,g,b=rgb.transpose(2,0,1); blue=(b-r>35)&(b-g>25)&(y[:,None]<0)&(y[:,None]>-7)
 dk=blue&(r<49)&(g<79)&(b<155); cols=np.where((x>6)&(x<96)&dk.any(0))[0]
 med=np.array([np.median(y[dk[:,i]]) for i in cols])
 lo=np.array([np.min(y[blue[:,i]])for i in cols]);hi=np.array([np.max(y[blue[:,i]])for i in cols])
 return x[cols],med,lo,hi
def analyze(src):
 xx,trace,lo,hi=traces(src)
 print('Mean absolute log errors in windows 6-96, 12-24, 24-48, 48-72, 72-96 and 24-96.')
 def pred(values):
  return np.interp(xx,np.arange(len(values))/6,values)
 def windows(predicted):
  return [round(float(np.mean(abs(predicted[(xx>=i)&(xx<j)]-trace[(xx>=i)&(xx<j)]))),4)for i,j in [(6,96),(12,24),(24,48),(48,72),(72,96),(24,96)]]
 labels,ar=series();ar=ar[-8:-1]
 finite=np.isfinite(ar).all(0);z=np.flatnonzero(~finite)[-1]+1
 print(src,len(xx),'full from row',z)
 assert finite[z:].all() and z/6<6
 res=np.array([pred(v)for v in ar])
 print('filed',windows(res.mean(0)))
 alt=[(windows(res[list(ids)].mean(0)),''.join(str(i+1)for i in ids))for n in range(1,7)for ids in itertools.combinations(range(7),n)]
 print('omit #2',next(q for q in alt if q[-1]=='134567'));print('best',sorted(alt)[:3])
 six=np.delete(res,1,axis=0).sum(0)
 variants=[];unique=set()
 for f in T.glob('* transformed.csv'):
  panel=f.stem[22:-12];heads,x=series(panel)
  for i,lab in enumerate(heads):
   if not lab or 'Average' in lab or i==len(heads)-1 or not heads[i+1]:continue
   v=pred(x[i])
   if np.all(np.isfinite(v)):
    variants.append((windows((six+v)/7),panel,lab,i+2))
    if (panel,lab)!=('fig 6a','ZDB611'):unique.add(v.tobytes())
 print('Best substitutions for #2, permitting duplicate columns',sorted(variants)[:3])
 disjoint=[v for v in variants if v[1:3]!=('fig 6a','ZDB611')]
 print('Other archived columns (finite at compared times)',len(disjoint),'distinct vectors on compared grid',len(unique),'best',sorted(disjoint)[0])
 print('Start hour, average signed residual from omitting #2, median curve, median implied missing seventh, filed #2, low, high')
 for i in range(6,96,6):
  mask=(xx>=i)&(xx<i+6); delta=trace[mask]-np.delete(res,1,axis=0).mean(0)[mask]
  est=trace[mask]*7-six[mask]
  print(i,np.round([np.mean(delta),np.median(trace[mask]),np.median(est),np.median(res[1,mask]),np.median(lo[mask]),np.median(hi[mask])],3))
if __name__=='__main__':
 for src in ['publisher','author']:analyze(src)
