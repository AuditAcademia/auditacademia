"""Reconcile the archived Figure 4 with the cited workbook and printed Table S3.

Run python -I she_figure4.py <directory>. Inputs:
  Figure 4B-J.xlsx from https://doi.org/10.6084/m9.figshare.27328287.v2
  PMC11834443.1.pdf and msystems.01131-24-s0001.pdf from
  https://pmc-oa-opendata.s3.amazonaws.com/PMC11834443.1/
Requires Python 3, openpyxl, numpy, scipy, PyMuPDF. No network calls.
"""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import sys

import fitz
import numpy as np
import openpyxl as xl
from scipy.stats import ttest_ind

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
wb=root/'Figure 4B-J.xlsx'
supp=root/'msystems.01131-24-s0001.pdf'
paper=root/'PMC11834443.1.pdf'
for file in [wb,supp,paper]:
    print(file.name, sha256(file.read_bytes()).hexdigest())
book=xl.load_workbook(wb,read_only=True,data_only=True)
sheet=book['Supplementary Table 1']  # This is the sheet name. Compare Table S3 in print.
table={i:row for i,row in enumerate(sheet.values,1)}
book.close()
assert table[1][2]=='WT' and table[1][11].startswith('pyk')
assert table[2][2::3]==('glucose','malate','pyruvate')*2
assert table[3][2:]==(1,2,3)*6
values=np.array([table[k][2:] for k in range(5,71)],float)
assert values.shape==(66,18) and np.isfinite(values).all()

# Split lines joined in the PDF text layer. Each numeric token must agree to
# half the place value of its last displayed digit, including scientific notation.
with fitz.open(supp) as doc:
    raw=doc[14].get_text().splitlines()
assert raw[0].startswith('Supplementary Table 3')
assert raw[-6:]==list(table[2][2::3])
idx=[i for i,t in enumerate(raw) if t.startswith('normalized to ')]+[len(raw)-7]
assert len(idx)==67
matched=0
source=[]
for rn,(left,right) in enumerate(zip(idx,idx[1:]),5):
    assert tuple(raw[left-1:left+1])==table[rn][:2]
    printed=' '.join(raw[left+1:right-1]).split()
    assert len(printed)==18
    source.append([float(c) for c in printed])
    for text,stored in zip(printed,table[rn][2:]):
        number=Decimal(text)
        assert abs(Decimal(str(stored))-number)<=Decimal(10)**number.as_tuple().exponent/2
        matched+=1
print('Table S3 matches',len(source),'labels and normalizations,',matched,'numeric entries within display precision')

# Three P labels in panel order (glucose, malate, pyruvate), manually read
# from final PDF page 10. Search ALL 66 possible rows independently per panel.
printed={
    'E':('PEP',16,[.34,1.7e-4,.024]),
    'F':('3PG',34,[.081,.023,.036]),
    'G':('BPG',25,[.72,8.1e-3,2.3e-4]),
    'H':('G6P',53,[.43,.013,.042]),
    'I':('R5P',13,[.31,5.2e-4,1.3e-3]),
    'J':('S7P',36,[.53,.16,2.0e-3])}
labels={r:label for label,r,_ in printed.values()}
def row_matches(data):
    reshaped=data.reshape(66,2,3,3)
    p=ttest_ind(reshaped[:,0],reshaped[:,1],axis=2,equal_var=True).pvalue
    rows={}
    for panel,(label,r,expected) in printed.items():
        hits=[i for i,q in enumerate(p,5) if [float(f'{s:.2g}') for s in q]==expected]
        print(panel,label,'matching workbook rows',hits)
        assert len(hits)==1
        rows[panel]=hits[0]
    return rows,p
print('From full workbook')
rows,pooled=row_matches(values)
print('From the 18 printed numbers on each line of Table S3')
assert row_matches(np.array(source))[0]==rows

print('Test assumptions: independent triplets, two-sided pooled t and Welch t. No multiplicity adjustment.')
print('Panel Mean row   Name  Condition     WT mean    Mut mean    WT/Mut     Pooled P     Welch P')
cross=[]
for panel,r in rows.items():
    x=values[r-5].reshape(2,3,3)
    welch=ttest_ind(*x,axis=1,equal_var=False).pvalue
    for k,group in enumerate(table[2][2:11:3]):
        wt,mut=x[:,k].mean(axis=1)
        p=pooled[r-5,k]
        print(f'{panel:>3} {r:>8} {labels[r]:>7} {group:>10} {wt:>12.7g} {mut:>12.7g} {wt/mut:>10.6f} {p:>12.7g} {welch[k]:>12.7g}')
        if (p<.05)!=(welch[k]<.05): cross.append((labels[r],group))
print('Classification at .05 changes under Welch for',cross)

# Independent image check. All coordinates are pixel offsets (x,y) in the
# original embedded RGB image, with (0,0) at its top left. No image edits.
with fitz.open(paper) as doc:
    page=doc[9]
    ids=[i for i,_,width,height,*_ in page.get_images() if (width,height)==(5336,3865)]
    assert len(ids)==1
    pix=fitz.Pixmap(doc,ids[0])
rgb=np.frombuffer(pix.samples,dtype=np.uint8).reshape(3865,5336,3)
# Manually read tick centers: y=2810 for 0 and y=2394 for 1e7 in E, y=2376 for 100 in G.
# For each bar use an interior x position clear of its error whisker.
for panel,xs,top,units in [('E',[880,990,1200,1330,1530,1660],2394,1e7),
                           ('G',[3240,3377,3580,3700,3900,4050],2376,100)]:
    observed=[]
    for x in xs:
        dark=np.flatnonzero(rgb[:2811,x].max(axis=1)<180)
        run=np.split(dark,np.where(np.diff(dark)>1)[0]+1)[-1]
        assert run[-1]==2810
        observed.append(2810-run[0])
    print('Panel',panel,'measured heights (pixels)',observed)
    print('The baseline itself occupies about 3 px above zero.')
    for r in [printed[panel][1],rows[panel]]:
        expect=values[r-5].reshape(2,3,3).mean(2).T.ravel()*(2810-top)/units
        print('Row',r,labels[r],'predicted heights, px',np.round(expect,3),'max gap',round(max(abs(expect-observed)),4))

# Read heatmap centers, then assign each RGB triplet its nearest point on
# the image's own +2 to -2 vertical color bar. This measures display agreement
# within color quantization. It is not a readout of unrounded z scores.
ramp=rgb[533:1005,1393].astype(float)
zscale=np.linspace(2,-2,len(ramp))
heatrows=[53,56,13,36,25,34,16,24,21]  # G6P, FBP, R5P, S7P, BPG, 3PG, PEP, citrate, glutamate
v=values[np.array(heatrows)-5]
diff=[]
pairs=[]
for panel,x0,y0,dx,cols in [('B',1720,327,97,list(range(9))),
                           ('C',3208,307,102,[3,4,5,12,13,14]),
                           ('D',4235,307,102,[6,7,8,15,16,17])]:
    colors=rgb[y0+92*np.arange(9)[:,None],x0+dx*np.arange(len(cols))]
    dist=np.sum((colors[:,:,None,:]-ramp[None,None,:,:])**2,axis=3)
    measured=zscale[np.argmin(dist,axis=2)]
    x=v[:,cols]
    centered=x-x.mean(1,keepdims=True)
    z=centered/x.std(1,ddof=1,keepdims=True)
    alternatives=[z,centered/x.std(1,ddof=0,keepdims=True),z*np.sqrt(len(cols))]
    diff.append(np.array([abs(np.clip(candidate,-2,2)-measured).ravel() for candidate in alternatives]))
    pairs.append(np.array([abs(np.clip(z[[4,6]],-2,2)-measured[order]).ravel() for order in ([4,6],[6,4])]))
    print(panel,'mean absolute Z errors, sample SD / population SD / SEM',diff[-1].mean(1).round(6))
allerrors=np.hstack(diff)
pairerrors=np.hstack(pairs)
print(allerrors.shape[1],'heatmap cells, sample SD / population SD / SEM mean absolute Z error',allerrors.mean(1).round(6))
print(pairerrors.shape[1],'PEP and BPG heatmap cells, original vs crossed mean absolute Z error',pairerrors.mean(1).round(6))
