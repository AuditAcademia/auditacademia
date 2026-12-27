import pymupdf as fitz, numpy as np, collections
doc = fitz.open("inputs/pmc.pdf"); p = doc[7]
d = p.get_drawings()
# tick marks: short horizontal strokes just right of the axis labels of panel c (labels end at x~219.2)
ticks=[]
for r in d:
    for it in r["items"]:
        if it[0]=="l":
            a,b=it[1],it[2]
            if abs(a.y-b.y)<1e-3 and 1.0<abs(a.x-b.x)<8 and 205<min(a.x,b.x)<235 and 230<a.y<340:
                ticks.append((round(min(a.x,b.x),2),round(max(a.x,b.x),2),round(a.y,4)))
ticks=sorted(set(ticks), key=lambda t:t[2]); print("ticks near panel c y-axis:", ticks)
pts=[((r["rect"].x0+r["rect"].x1)/2,(r["rect"].y0+r["rect"].y1)/2) for r in d if r["type"]=="fs" and r["items"][0][0]=="c" and 2.3<r["rect"].height<2.4]
print("n points", len(pts))
xs=np.array([q[0] for q in pts]); print("x range", xs.min(), xs.max())
# histogram of x to find gaps between the four swarms
h,edges=np.histogram(xs,bins=np.arange(xs.min(),xs.max()+1,2)); 
print([(round(e,0),int(c)) for e,c in zip(edges[:-1],h)])
