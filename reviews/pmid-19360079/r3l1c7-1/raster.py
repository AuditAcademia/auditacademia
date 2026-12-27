"""Render and sample two figures independently of the path extraction.
Usage: python -I raster.py stratton09 . (write the two CSVs into a scratch folder)
"""
import csv
from pathlib import Path
import sys

import fitz
import numpy as np

root, work = map(Path,sys.argv[1:3])
paper = fitz.open(root/'beeren-p.pdf')
img = paper[2].get_pixmap(matrix=fitz.Matrix(4,4),colorspace=fitz.csGRAY)
pixels = np.frombuffer(img.samples,dtype=np.uint8).reshape(img.height,img.width)
# Grid limits measured at the outer edges of the panel in PDF points.
x = np.linspace(71.615,378.363,79)
y = np.linspace(53.820,199.490,36)
cols,rows = [(2*(v[1:]+v[:-1])).astype(int) for v in (x,y)]
votes = []
for dx in [-2,0,2]:
    for dy in [-2,0,2]:
        sample = pixels[np.ix_(rows+dy,cols+dx)]
        for threshold in (80,128,180):
            votes.append(sample<threshold)
assert all(np.array_equal(v,votes[0]) for v in votes)
np.savetxt(work/'fig2-raster.csv',votes[0].astype(int),fmt='%d',delimiter=',')
# Render narrow vertical swath at each bar centre. The black stroke straddles
# the value. Use the midpoint of its edges, separately from the outline data.
supplement = fitz.open(root/'beeren-sg001.pdf')
fig = supplement[0]
scale = 50
centres = 71.178 + (np.arange(47)+.5)*6.4563
heights = []
for c in centres:
    pm = fig.get_pixmap(matrix=fitz.Matrix(scale,scale),colorspace=fitz.csGRAY,
                        clip=fitz.Rect(c-.3,50,c+.3,334))
    v = np.frombuffer(pm.samples,dtype=np.uint8).reshape(pm.height,pm.width)
    ink = np.where(v[:,pm.width//2] < 100)[0]
    top = (ink.min()+.5+pm.y)/scale
    bottom = (ink.max()+.5+pm.y)/scale
    h = max(0, 2*332.05-bottom-top)
    value = h*1000/(332.05-74.70)
    heights.append(value)
print('Max count deviation from integer',max(abs(t-round(t)) for t in heights))
with (work/'s1-bars.csv').open('w',newline='',encoding='utf8') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['bin','count'])
    for i,h in enumerate(heights):
        w.writerow([i+1,round(h)])
print('47 bars, total',sum(round(h) for h in heights))
