"""Independent reading of Supplemental Figure 1 (Q-Q plot, embedded PNG 463 x 313) for check 6.7.
Written without reading the report's curve readings or constants. Calibration is derived here from the tick marks:
y ticks are short grey segments left of the y axis; x ticks are short grey segments below the x axis.
For a nominal cutoff a, the observed axis value is y = -log10(a); the curve's x at that height is the expected
-log10 of the rank fraction, so the fraction of simulated null P values at or below a is 10^(-x).
Usage: python supp_fig1.py supp_image1.png
"""
import sys, math
from statistics import median
from PIL import Image

im = Image.open(sys.argv[1]).convert('RGB'); W, H = im.size; px = im.load()


def grey(p, lo=150, hi=235):
    return max(p) - min(p) < 12 and lo <= p[0] <= hi


# y axis column: the column with the most grey pixels in the plot region
yaxis = max(range(30, 120), key=lambda x: sum(grey(px[x, y]) for y in range(10, 260)))
xaxis = max(range(150, 300), key=lambda y: sum(grey(px[x, y]) for x in range(60, 420)))
yt = [y for y in range(5, 280) if all(grey(px[x, y]) for x in range(yaxis - 4, yaxis - 1))]
xt = [x for x in range(40, 440) if all(grey(px[x, y]) for y in range(xaxis + 2, xaxis + 5))]


def centres(v):
    out, run = [], [v[0]]
    for a in v[1:]:
        if a - run[-1] <= 1:
            run.append(a)
        else:
            out.append(sum(run) / len(run)); run = [a]
    out.append(sum(run) / len(run))
    return out


yt, xt = centres(yt), centres(xt)
# keep only ticks on the regular spacing (drops e.g. the top frame/label pixels)
step = median([b - a for a, b in zip(sorted(yt), sorted(yt)[1:])])
yt = [y for y in yt if any(abs(abs(y - z) - step) < 2 for z in yt if z != y)]
print('y axis column %d, x axis row %d' % (yaxis, xaxis))
print('y tick rows (0..6 from bottom):', yt[::-1])
print('x tick columns (0..5):', xt)
y0, y6 = max(yt), min(yt); x0, x5 = min(xt), max(xt)
ypx = (y0 - y6) / 6; xpx = (x5 - x0) / 5
print('pixels per unit: y %.3f, x %.3f' % (ypx, xpx))
COL = {'CT': (90, 146, 195), 'LRT': (207, 95, 92), 'FCPT': (164, 195, 114), 'Expected': (147, 118, 172)}


def near(p, c, tol=40):
    return sum(abs(a - b) for a, b in zip(p, c)) <= tol


for a in (0.001, 0.01, 0.05, 0.10, 0.40):
    yv = -math.log10(a)
    row = round(y0 - yv * ypx)
    res = []
    for name, c in COL.items():
        xs = [x for x in range(int(x0), int(x5) + 30) if near(px[x, row], c)]
        if not xs:
            res.append('%s none' % name); continue
        xv = (median(xs) - x0) / xpx
        lo = min((median([x for x in range(int(x0), int(x5) + 30) if near(px[x, r], c)] or [x0]) - x0) / xpx
                 for r in (row - 1, row + 1))
        hi = max((median([x for x in range(int(x0), int(x5) + 30) if near(px[x, r], c)] or [x0]) - x0) / xpx
                 for r in (row - 1, row + 1))
        frac = 10 ** (-xv)
        res.append('%s frac %.4g%% (ratio %.2f; adjacent rows %.3g%%-%.3g%%)' % (
            name, 100 * frac, frac / a, 100 * 10 ** (-hi), 100 * 10 ** (-lo)))
    print('cutoff %.3f (row %d): %s' % (a, row, '; '.join(res)))
