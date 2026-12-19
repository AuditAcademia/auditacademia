"""Read the outlined and filled rectangles of Supplementary Figure 14b.
Run python figure14.py original-figures.pdf addendum-figures.pdf (PyMuPDF).
The axis runs downward. The axis labels changed sign in the addendum.
"""
import fitz, sys,csv,hashlib
from pathlib import Path
names=['Breast','Colorectal','Endometrium','Esophagus','Glioma','Liver','Lung NSC','Lung small cell','Lymphoma other','Melanoma','Multiple myeloma','Ovary','Pancreas','Soft tissue','Stomach','Urinary tract']
def read(path,page_no,axis,sign):
    print('Input SHA-256',hashlib.sha256(Path(path).read_bytes()).hexdigest())
    doc=fitz.open(path)
    p=doc[page_no-1]
    shapes=p.get_drawings()
    ticks=sorted(x['rect'].y0 for x in shapes if x['type']=='s' and x['rect'].height<.01 and abs(x['rect'].x1-axis)<.05 and 3<x['rect'].width<3.5 and 77<x['rect'].y0<169)
    assert len(ticks)==6
    zero=ticks[1]
    unit=ticks[-1]-ticks[0]
    def bars(kind):
        return sorted((x['rect'].x0,x['rect']) for x in shapes if x['type']==kind and x['items'][0][0]=='re' and 3.1<x['rect'].width<3.5 and x['rect'].x0>axis and min(abs(x['rect'].y0-zero),abs(x['rect'].y1-zero))<.05)
    outline=bars('s')
    solid=bars('f')
    assert len(outline)==2*len(names), len(outline)
    out={}
    left=outline[0][0]
    w=outline[0][1].width
    for x,r in outline:
        pos=round((x-left)/w)
        assert abs((x-left)/w-pos)<.05 and pos%3 in (0,1)
        val=sign*((r.y0 if abs(r.y0-zero)>.05 else r.y1)-zero)/unit
        out[(names[pos//3],('Irinotecan','Topotecan')[pos%3])]=(val,any(abs(x-j)<.03 for j,q in solid))
    print('Bars, solid, lineages with r>=.2, with solid bar, with both on same bar',len(out),len(solid),*[len({k[0] for k,(v,h) in out.items() if f(v,h)}) for f in [lambda v,h:v>=.2, lambda v,h:h, lambda v,h:h and v>=.2]])
    return out
orig=read(sys.argv[1],14,371.683,-1)
rev=read(sys.argv[2],4,382.069,1)
assert orig.keys()==rev.keys()
with open('lineages.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['lineage','compound','March_r_approx','November_r_approx','March_solid','November_solid','November_r_ge_0.2','November_solid_and_ge_0.2'])
    for k,(v,hit) in rev.items():
        u,old=orig[k]
        w.writerow([*k,round(u,4),round(v,4),int(old),int(hit),int(v>=.2),int(hit and v>=.2)])
print('Largest absolute change after sign reversal',max(abs(orig[k][0]+rev[k][0]) for k in rev))
print('Changes of hatching',sum(orig[k][1]!=rev[k][1] for k in rev))
print('Lineages without solid bar',[n for n in names if not any(h for (i,d),(v,h) in rev.items() if i==n)])
