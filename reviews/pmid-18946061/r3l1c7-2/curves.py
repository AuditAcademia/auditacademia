"""Digitize horizontal segments in two CO.17 vector PDFs. No reconstructed patient histories.
Usage: python -I curves.py DIRECTORY [optional alternate Journal PDF]
DIRECTORY contains article.pdf and NCIC-2011-correlative.pdf.
"""
import sys, hashlib
from pathlib import Path
from math import fsum
from collections import defaultdict
import fitz

root=Path(sys.argv[1])
journal=Path(sys.argv[2]) if len(sys.argv)>2 else root/'article.pdf'
ncic=root/'NCIC-2011-correlative.pdf'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
assert sha(journal) in ('56e23531700670f223319ac4e5525643a0143ce1cce2b26c33697fb25efb113b',
                        '9d07302ba6c5aa3992a414821bdd20c93092cddbae06369f7de075c07a17a2eb')
assert sha(ncic)=='a5402ad8d472c6f63efba3494611ab28d328a037d9d3571417da81b5ca7d6705'
j=fitz.open(journal)
n=fitz.open(ncic)
# Zero-based vector indices. For the journal, keep only the actual colored
# strokes, omitting underlying fills, pen dots and axis marks.
groups=['mut_drug','mut_control','wt_drug','wt_control']
plots={}
def scale(axis,top,months,x0,x1,y):
    return (months*(x0-axis.x0)/axis.width,months*(x1-axis.x0)/axis.width,
            min(1,max(0,(axis.y0-y)/(axis.y0-top))))
def read_journal(page,axis,top,months,split,endpoint,g):
    dr=j[page-1].get_drawings()
    x=dr[axis]['rect']
    y=dr[top]['rect'].y0
    assert abs(x.width-183)<.1 and 109<x.y0-y<122
    for i,(lo,hi) in enumerate(zip(split,split[1:])):
        steps=[]
        for s in dr[lo:hi]:
            r=s['rect']
            if s['width'] and .37<s['width']<.43 and r.width>.27 and r.height<.25:
                # Thin outlined shapes have rounded ends. Trim 0.12 pt at both ends.
                steps.append(scale(x,y,months,r.x0+.12,r.x1-.12,(r.y0+r.y1)/2))
        plots['NEJM',endpoint,groups[g+i]]=steps
read_journal(6,706,704,14,[738,962,1604],'OS',0)
read_journal(6,723,721,14,[6,320,704],'OS',2)
read_journal(7,528,526,6,[566,694,1010],'PFS',0)
read_journal(7,551,549,10,[3,247,526],'PFS',2)
read_journal(8,628,626,14,[3,243,626],'OS3',0)
def read_ncic(page,axis,months,split,endpoint,g):
    dr=n[page-1].get_drawings()
    x=dr[axis]['rect']
    y=dr[axis-1]['rect'].y0
    assert 169<x.width<181 and 102<x.y0-y<109
    for i,(lo,hi) in enumerate(zip(split,split[1:])):
        steps=[]
        for path in dr[lo:hi]:
            assert path['color']==[(1,1,0),(0,1,1)][i]
            for kind,a,b in path['items']:
                assert kind=='l'
                if abs(b.y-a.y)<.001 and a.x<b.x:
                    steps.append(scale(x,y,months,a.x,b.x,a.y))
        plots['NCIC',endpoint,groups[g+i]]=steps
read_ncic(10,108,18,[138,141,145],'OS',0)
read_ncic(10,192,18,[222,224,226],'OS',2)
read_ncic(9,198,12,[219,221,223],'PFS',0)
read_ncic(10,36,12,[57,59,61],'PFS',2)
# Bound mean time alive (or progression-free) to horizon H using monotonicity.
# Computing with no horizontal errors would still leave the gaps between dashes.
# A measured plateau [a,b] at y bounds survival from below through b-dx and
# from above starting at a+dx. dx and dy are specified reading allowances.
def envelope(steps,h,dx=.02,dy=.002):
    assert max(b for a,b,y in steps)>=h
    cuts=sorted({0,h}|{t for a,b,y in steps for t in (a+dx,b-dx) if 0<t<h})
    bars=[]
    for a,b in zip(cuts,cuts[1:]):
        t=(a+b)/2
        low=max([0]+[y-dy for l,r,y in steps if r-dx>=t])
        high=min([1]+[y+dy for l,r,y in steps if l+dx<=t])
        assert low<=high+1e-6
        bars.append((b-a,low,high))
    area=[fsum(v[0]*v[k] for v in bars) for k in (1,2)]
    med_lo=max([b-dx for a,b,y in steps if y-dy>.5]+[0])
    med_hi=min([a+dx for a,b,y in steps if y+dy<=.5]+[float('inf')])
    return area,(med_lo,med_hi)
def diff(pair):
    (a,b),(c,d)=pair
    return a-d,b-c
def fmt(bounds):
    return '[%.3f,%.3f]'%tuple(bounds)
print('OS to 12 months, PFS to 4 months. All times in months. Graph-reading ranges, not statistical intervals.')
for dx,dy in [(.02,.002),(.05,.005),(.10,.01)]:
    print('Reading allowances in months and survival fraction',dx,dy)
    for pub in ['NEJM','NCIC']:
        for e,h in [('OS',12),('PFS',4)]:
            areas=[]
            for g in groups:
                levels=plots[pub,e,g]
                area,med=envelope(levels,h,dx,dy)
                areas.append(area)
                if dx==.02: print(pub,e,g,'horizontal segments',len(levels),'area',fmt(area),'median',fmt(med))
                if e=='OS' and g=='mut_drug': print(pub,'mutation group on drug, median range',fmt(med))
            mut,wt=diff(areas[:2]),diff(areas[2:])
            print(pub,e,'mean time difference drug - control, mutation',fmt(mut),'no mutation detected',fmt(wt),
                  'contrast (negative group minus positive group)',fmt(diff([wt,mut])))
            assert wt[0]>0
print('Figure 3 repeats the control curves. Compare restricted means to 12 months.')
for i in range(2):
    own=envelope(plots['NEJM','OS3',groups[i]],12)[0]
    prior=envelope(plots['NEJM','OS',groups[2*i+1]],12)[0]
    print(groups[2*i+1],fmt(own),fmt(prior))
    assert max(own[0],prior[0])<=min(own[1],prior[1])
for pub in ['NEJM','NCIC']:
    [(a,b,y)]=[(a,b,y) for a,b,y in plots[pub,'OS','mut_drug'] if a<4.5<b]
    print(pub,'mutation group on drug, step spanning 4.5 months',fmt((a,b)),'height %.4f'%y,'midpoint %.3f'%((a+b)/2))
    assert y>.52 if pub=='NEJM' else abs(y-.5)<.001
