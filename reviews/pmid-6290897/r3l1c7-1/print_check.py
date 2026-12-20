"""Read only sizes and tone from a published scan, without decoding sequence.
Usage: python -I print_check.py tabin.pdf
Tested with PyMuPDF 1.25.1 and NumPy 1.26.4. Locations are print coordinates.
"""
import csv,sys,itertools
from collections import Counter
import fitz,numpy as np

def save(name,fields,rows):
    with open(name+".csv","w",newline="")as f:
        w=csv.writer(f)
        w.writerow(fields.split())
        w.writerows(rows)
pdf=fitz.open(sys.argv[1])
assert len(pdf)==7 and abs(pdf[0].rect.width-581.1)<0.1
def gray(n,rect,scale):
    pm=pdf[n-1].get_pixmap(matrix=fitz.Matrix(scale,scale),clip=fitz.Rect(rect),colorspace=fitz.csGRAY)
    return np.frombuffer(pm.samples,dtype="uint8").reshape(pm.height,pm.width)
a=gray(6,[40,550,282,668],4.55)
lines=[(80,101),(190,211),(322,341),(373,391),(422,440),(471,489)]
def groups(y,z,t,gap):
    xs=np.where((a[y:z]<t).sum(0)>=2)[0]
    return [int(p[-1]-p[0]+1) for p in np.split(xs,np.where(np.diff(xs)>gap)[0]+1) if len(p)>3]
result=[]
for t,gap,pitch in itertools.product([90,110,130,150,170,190],[5,7,9],[11.8,12,12.2,12.3]):
    lengths=[sum(round(w/pitch) for w in groups(y,z,t,gap)) for y,z in lines]
    result.append([t,gap,pitch]+lengths+[sum(lengths)])
save("print_lengths","gray_threshold gap assumed_pitch line1 line2 line3 line4 line5 line6 total",result)
print("line counts",Counter(tuple(v[3:])for v in result))
# Figure 2b. Midpoints read visually, x positions in the crop.
# Antibody lanes 3,5 are EJ and 4,6 are the comparator. Each has a paired
# negative lane. The panel has visible streaks. No dose or loading calibration.
im=gray(3,[37,38,291,347],2.35)
centers=[253,284,315,346,377,408,438,469]
def vals(y,z,w):
    return np.array([im[y:z,j-w:j+w+1].mean() for j in centers])
def ratios(start,end,w,key):
    band=vals(start,end,w)
    if key=="paper_white": signal=255-band
    elif key=="negative_lane": signal=band[[0,1,0,1,6,7,6,7]]-band
    elif key=="above": signal=vals(247,264,w)-band
    else: raise ValueError(key)
    v=signal[[2,3,4,5]]
    assert np.all(v>0)
    return [*v,(v[0]+v[2])/(v[1]+v[3]),v[0]/v[1],v[2]/v[3]]
reads=[]
for k in ("paper_white","negative_lane","above"):
    for s,e,w in itertools.product([264,266,268],[287,289,291],[6,8,10]):
        v=ratios(s,e,w,k)
        reads.append([k,s,e,w]+[round(float(q),6)for q in v])
    x=[r[-3] for r in reads if r[0]==k]
    print(k,min(x),max(x))
save("print_contrast","reference top bottom_exclusive half_width lane3 lane4 lane5 lane6 EJ_over_comparator pair34 pair56",reads)
