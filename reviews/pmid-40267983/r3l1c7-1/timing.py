"""Count paths under the two published axes of Fig 4a. Direction check, not a repeat of the paired analysis."""
import pymupdf as fitz
import numpy as np
from scipy.stats import binomtest
import sys
doc = fitz.open(sys.argv[1])
xy=[]
for r in doc[7].get_drawings():
    if r["type"]=="fs" and r["items"][0][0]=="c" and r["rect"].height<2:
        x,y,a,b=r["rect"]
        xy.append(((x+a)/2,(y+b)/2))
assert len(xy)==4889
for right,cent,step,unit,origin,nums,col in [
    (False,77.2,17.78,55.897,128.432,[574,386,89,565,92,141,174,150,317,217,179,223],2),
    (True,355.5,20.93,82.923,120.218,[26,88,430,174,95,430,93,44,379,23],1)]:
    x,y=np.array([(x,y) for x,y in xy if (x>320)==right]).T
    groups=np.rint((x-cent)/step).astype(int)
    assert list(np.bincount(groups))==nums
    print("ID" if right else "SBS",np.bincount(groups))
    chosen=y[groups==col]
    v=1+(origin-chosen)/unit
    assert np.min(abs(origin-chosen))>.01
    print("ID18" if right else "SBS88","below one, above one, median, min distance in PDF points",
          sum(v<1),sum(v>1),round(np.median(v),5),round(min(abs(origin-chosen)),4))
    print("two-sided sign check vs half, conditional on the plotted points",binomtest(sum(v<1),len(v)).pvalue)
