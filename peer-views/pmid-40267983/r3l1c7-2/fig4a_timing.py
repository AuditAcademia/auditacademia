import pymupdf as fitz, numpy as np
from scipy.stats import binomtest
doc=fitz.open("inputs/pmc.pdf"); p=doc[7]
print([ (round((w[1]+w[3])/2,1),w[4]) for w in p.get_text("words") if 318<w[0]<342 and w[1]<170])
d=p.get_drawings()
pts=np.array([((r["rect"].x0+r["rect"].x1)/2,(r["rect"].y0+r["rect"].y1)/2) for r in d if r["type"]=="fs" and r["items"][0][0]=="c" and r["rect"].height<2.0 and r["rect"].y0<230])
def run(name, ytick_val, xlo, xhi, nexp_cols, pitch, cent, col):
    # linear map from tick strokes
    ys=np.array([y for y,_ in ytick_val]); vs=np.array([v for _,v in ytick_val])
    a,b=np.polyfit(ys,vs,1)
    resid=np.abs(a*ys+b-vs).max()
    sel=pts[(pts[:,0]>xlo)&(pts[:,0]<xhi)]
    g=np.rint((sel[:,0]-cent)/pitch).astype(int)
    cnt=np.bincount(g)
    print(name,"column counts",cnt.tolist(),"sum",cnt.sum(),"fit residual",resid)
    assert cnt.tolist()==nexp_cols
    fc=a*sel[g==col][:,1]+b
    print(name,"n",len(fc),"FC<1",(fc<1).sum(),"FC>1",(fc>1).sum(),"closest to 1: %.5f"%np.abs(fc-1).min(),"median %.4f"%np.median(fc))
    print("   two-sided exact sign test P %.3g"%binomtest(int((fc<1).sum()),len(fc)).pvalue)
run("SBS88",[(72.538,2.0),(100.484,1.5),(128.432,1.0),(156.38,0.5)],0,320,[574,386,89,565,92,141,174,150,317,217,179,223],17.78,77.2,2)
run("ID18",[(58.026,1.75),(78.755,1.5),(99.487,1.25),(120.218,1.0),(140.947,0.75),(161.678,0.5)],320,600,[26,88,430,174,95,430,93,44,379,23],20.93,355.5,1)
