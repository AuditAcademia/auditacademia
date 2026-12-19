"""Run from the audit folder with Python 3 and PyMuPDF, Pillow, NumPy.
Reads the two source files, without using OCR. Column numbers are display positions.
"""
from collections import Counter
import csv,io,sys,hashlib,re,zipfile
from pathlib import Path
import fitz
import numpy as np
from PIL import Image
PDF,DOCX=map(Path,sys.argv[1:3])
for f,h in zip((PDF,DOCX),('c788283727f9fd487d629a735f14dbcd0f798b31c97cf219a13ba7c03d26407a',
                           'e5a456d14bccc77af2d5aff8b361130757308b51e0c9ab945992c7ed98cbb167')):
    assert hashlib.sha256(f.read_bytes()).hexdigest()==h,f.name
doc=fitz.open(PDF)
names='BRCA1 BRCA2 CDK12 CSMD3 EMR3 FAT3 GABRA6 LRRC7 NF1 RB1 TP53 USH2A'.split()
g=doc[3].get_drawings()
def read_bands(path):
    rectangles=[item[1] for item in path['items'] if item[0]=='re']
    lines=[item for item in path['items'] if item[0]=='l']
    if lines:
        assert len(lines)==4 and lines[-1][2]==lines[0][1]
        corners=[a[1] for a in lines]
        rectangles.append(fitz.Rect(min(p.x for p in corners),min(p.y for p in corners),
                                    max(p.x for p in corners),max(p.y for p in corners)))
    centers=sorted({round((r.y0+r.y1)/2,1) for r in rectangles})
    assert len(centers)==12,centers
    mat=np.zeros((12,316),int)
    error=0
    for r in rectangles:
        i=centers.index(round((r.y0+r.y1)/2,1))
        a,b=[(v-path['rect'].x0)*316/path['rect'].width for v in (r.x0,r.x1)]
        error=max(error,abs(a-round(a)),abs(b-round(b)))
        assert round(b)>round(a)
        mat[i,round(a):round(b)]+=1
    assert error<.06 and mat.max()==1,error
    print('Figure 3, rectangles, max boundary error in cells',len(rectangles),round(error,4))
    return mat
paths=[p for p in g if len(p['items'])>180 and 255<p['rect'].width<260 and p['rect'].y1<270]
dark,light=sorted(paths,key=lambda p:p['fill'][0])
mat=read_bands(dark)
assert np.all(mat+read_bands(light)==1)
print('Marked',dict(zip(names,mat.sum(axis=1).tolist())))
print('Column counts',Counter(mat.sum(axis=0).tolist()))
print('RB1 only and other nonempty columns without TP53',[(i+1,[names[j] for j in np.flatnonzero(col)]) for i,col in enumerate(mat.T) if col.sum() and not col[10]])
with open('figure3.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['column',*names])
    w.writerows([i+1,*col] for i,col in enumerate(mat.T))
# Figure 2A, common grid endpoints correspond to 0 and 500 per Mb.
chart=doc[2].get_drawings()
axis=next(g for g in chart if len(g['items'])==7 and 83<g['rect'].x0<84 and 88<g['rect'].y0<89)
ys=sorted(l[1].y for l in axis['items'] if l[0]=='l' and l[2].x-l[1].x>130)
bars=sorted((g['rect'].x0,g['rect'].y0) for g in chart if 6<g['rect'].width<7 and 177.7<g['rect'].y1<178)
assert len(bars)==8 and len(ys)==6
print('Figure 2A per Mb, left to right', [round((ys[-1]-y)*500/(ys[-1]-ys[0]),3) for x,y in bars])
