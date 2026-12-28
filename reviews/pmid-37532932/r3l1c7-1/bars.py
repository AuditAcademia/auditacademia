"""Read ED4g Isg15 six bar heights from page 17 of the publisher PDF.
Usage: python bars.py ARTICLE.pdf. Requires PyMuPDF and numpy. No network.
"""
import sys
import numpy as np
import fitz

with fitz.open(sys.argv[1]) as doc:
    pic = doc[16].get_pixmap(matrix=fitz.Matrix(10, 10),
                             clip=fitz.Rect(285, 375, 355, 459), alpha=False)
im = np.frombuffer(pic.samples, dtype=np.uint8).reshape(pic.height, pic.width, 3)
assert im.shape == (840, 700, 3)


def runs(mask):
    indices = np.flatnonzero(mask)
    return np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)


# Locate tick centres through the solid black interior of the y-axis ticks.
dark = np.mean(im[:, 225:237].max(axis=2) < 100, axis=1) > .8
tick = [np.mean(r) for r in runs(dark) if len(r) >= 3]
assert len(tick) == 5, tick
slope, intercept = np.polyfit(tick, [4, 3, 2, 1, 0], 1)
print("ticks, top to bottom", tick, "units per vertical pixel", abs(slope))
# Narrow vertical stripes near left and right bar edges, away from central
# uncertainty bars. Read the continuous coloured area back from the baseline.
for label, left, right in [('21m young', 277, 307), ('21m vehicle', 330, 360),
                           ('21m H-151', 383, 414), ('26m young', 457, 486),
                           ('26m vehicle', 509, 540), ('26m H-151', 563, 593)]:
    channel = 1 if 'vehicle' in label else 0
    rows = []
    for x in [left, right]:
        stripe = im[:, x:x+4, channel].mean(axis=1)
        for threshold in [212, 223, 230]:
            area = next(r for r in runs(stripe < threshold) if int(tick[-1]) in r)
            rows.append(int(area[0]))
    print(label, "top rows", min(rows), max(rows), "height",
          round(float(intercept + slope*np.median(rows)), 3))
