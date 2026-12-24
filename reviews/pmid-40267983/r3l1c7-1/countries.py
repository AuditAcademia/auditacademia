"""Recover country means from the vector points in Fig 2e-f. No clinical covariates inferred."""
import sys
import numpy as np
import openpyxl
import pymupdf as fitz
from scipy.stats import linregress

w=openpyxl.load_workbook(sys.argv[2],read_only=True,data_only=True)
def rows(n):
    return list(w["Supplementary Table "+str(n)].values)
one=rows(1)
n=np.array(one[33][2:13])
country=np.array(one[2][2:13])
pdf=fitz.open(sys.argv[1])
d=pdf[3].get_drawings()
# Select filled/stroked circular paths. Calibration from vector ticks at the labelled y values.
# Physical axes in PDF points, in order CRC, colon, rectum.
ys=[[(546.0053,475.8375,300),(639.2300,573.7869,60)],
    [(542.7954,501.4980,200),(635.8770,594.9877,40)],
    [(551.3276,485.9797,400),(637.3142,590.6200,75)]]
recovered=[]
for col,(title,x0,x1) in enumerate([("CRC",60,220),("Colon",254,404),("Rectum",416,562)]):
    xx=np.array(one[3+col][2:13])
    out=[]
    for i,(name,(low,high)) in enumerate(zip(["SBS88","ID18"],[(474,551),(569,645)])):
        coords=[]
        for r in d:
            if r["type"]!="fs" or r["items"][0][0]!="c": continue
            x,y,a,b=r["rect"]
            if x0<(x+a)/2<x1 and low<(y+b)/2<high:
                coords.append(((x+a)/2,(y+b)/2))
        assert len(coords)==11
        # The plotted x values must be proportional to the 11 Table 1 rates, allowing translation.
        x,y=np.array(sorted(coords)).T
        x,y=x[xx.argsort().argsort()],y[xx.argsort().argsort()]
        xfit=np.polyval(np.polyfit(xx,x,1),xx)
        assert max(abs(xfit-x))<0.02
        y0,y1,value=ys[col][i]
        means=(y0-y)*value/(y0-y1)
        out.append(means)
        if col==0:
            data=rows(11+i)
            total=sum(r[data[2].index(name)] for r in data[3:])
            print(name,"country means times sample counts",round(n @ means,2),"workbook",total)
            assert abs(n @ means-total)<.05*n.sum()
        print(title,name,"mean activities in Table 1 order",np.round(means,2))
        fit=linregress(xx,means)
        print("11 country fit, slope %.5f, nominal two-sided P %.6g"%(fit.slope,fit.pvalue))
        idx=np.arange(11)
        loo=[linregress(xx[idx!=k],means[idx!=k]) for k in idx]
        vals=[m.slope for m in loo]
        print("Omit one country. Min %.4f (%s), max %.4f (%s), P<.05 in %d/11"%(min(vals),country[np.argmin(vals)],max(vals),country[np.argmax(vals)],sum(t.pvalue<.05 for t in loo)))
        if col==0:
            for k,wgt in enumerate([n,np.ones(11)]):
                print("sample-size weighted" if k==0 else "equal weights","slope %.4f"%np.polyfit(xx,means,1,w=np.sqrt(wgt))[0])
        # Per-mean uncertainty of +/-0.1 activity, larger than the tick and coordinate residuals.
        err=0.1*np.sum(abs(xx-xx.mean()))/np.sum((xx-xx.mean())**2)
        print("Maximum slope shift for that independent digitization allowance",round(err,5))
    recovered.append(np.array(out))
# Cross-panel control. Both mean pairs for each country should share one integer site split.
counts=[]
for i,total in enumerate(n):
    diff=[np.max(abs((j*recovered[1][:,i]+(total-j)*recovered[2][:,i])/total-recovered[0][:,i])) for j in range(1,total)]
    assert min(diff)<0.01
    counts.append(1+np.argmin(diff))
    print(country[i],"colon n",counts[-1],"rectal n",total-counts[-1],"residual %.4f"%min(diff))
assert sum(counts)==487 and sum(n)==802
print("Reconstructed total",sum(counts),sum(n)-sum(counts))
