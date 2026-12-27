import pymupdf as fitz, numpy as np
doc=fitz.open("inputs/pmc.pdf"); p=doc[5]; d=p.get_drawings()
ty={100:548.103,75:574.01,50:599.917,25:625.824}; slope=(ty[25]-ty[100])/75
pts=np.array([((r["rect"].x0+r["rect"].x1)/2,(r["rect"].y0+r["rect"].y1)/2) for r in d if r["type"]=="fs" and r["items"][0][0]=="c" and 2.3<r["rect"].height<2.4 and r["rect"].y0>500])
raw=25+(ty[25]-pts[:,1])/slope; age=np.rint(raw).astype(int); print("max rounding residual %.4f"%np.abs(raw-age).max())
g=np.digitize(pts[:,0],[441,466,492,516,543]); n=np.bincount(g); print("group sizes",n.tolist())
names=["proximal +","proximal -","distal +","distal -","rectum +","rectum -"]
for nm,k in zip(names,range(6)): print("  %-11s n %3d mean %.2f median %.1f"%(nm,n[k],age[g==k].mean(),np.median(age[g==k])))
for i,s in enumerate(["proximal","distal","rectum"]):
    a,b=age[g==2*i],age[g==2*i+1]; print("  %-9s mean gap (sig+ minus sig-) %.2f  median %.1f vs %.1f"%(s,a.mean()-b.mean(),np.median(a),np.median(b)))
