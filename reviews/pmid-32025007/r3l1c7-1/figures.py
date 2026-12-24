"""PDF path audit. Use typeset Nature PDF whose hash is printed here."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import sys

import fitz

pdf = Path(sys.argv[1]) / 's41586-020-1969-6.pdf'
print('PDF SHA256', sha256(pdf.read_bytes()).hexdigest())
doc = fitz.open(pdf)
paths = doc[3].get_drawings()
bars = [a['rect'] for a in paths if a['type'] == 'f' and
        abs(a['rect'].x0-108) < .1 and 214 < a['rect'].y0 < 265]
dots = [a['rect'] for a in paths if a['type'] == 'fs' and
        168 < a['rect'].x0 < 202 and 214 < a['rect'].y0 < 265]
assert len(bars) == len(dots) == 6
# All, coding, noncoding, SV, CNA, germline. Coordinates in PDF points.
widths = [r.width for r in sorted(bars, key=lambda r: -r.y0)]
xs = [(r.x0+r.x1)/2 for r in sorted(dots, key=lambda r: -r.y0)]
scale = 152.9754-107.9934  # endpoints of % frame
means = [(x-168.8938)*7.5/(205.9818-168.8938) for x in xs]  # ticks 0, 7.5
print("Fig 2a widths, square centers, fraction, conditional mean, implied overall")
for w, x, mu in zip(widths, xs, means):
    print(*(round(v, 6) for v in (w, x, w/scale, mu, w/scale*mu)))


def fit(n):
    sizes = [round(w*n/scale) for w in widths]
    errors = [abs(w-scale*k/n) for w, k in zip(widths, sizes)]
    return max(errors), n, sizes, [round(k*mu, 3) for k, mu in zip(sizes, means)]


# Estimate from bars alone. Check against dot centers and the point totals on p. 85.
fits = sorted(fit(n) for n in range(1, 2584))
print("best three max absolute errors (pt), n, inferred positives, implied totals")
for row in fits[:3] + [fit(2583)]:
    print(row)
for tol in [.002, .005, .010]:
    print("max residual <=", tol, "admissible n", sum(row[0] <= tol for row in fits))
print("n estimates using coding and noncoding totals independently",
      [round(count/(widths[i]/scale*means[i]), 3) for i, count in [(1, 5913-785), (2, 785)]])

print("Fig 3a,b | paths are drawing operations, not unique subjects")
plots = defaultdict(list)
for a in doc[4].get_drawings():
    r = a['rect']
    if (a['type'] == 'f' and len(a['items']) == 8 and r.x0 < 370
            and abs(r.width-1.46) < .02 and abs(r.height-1.46) < .02):
        x, y = (r.x0+r.x1)/2, (r.y0+r.y1)/2
        if 55 < y < 170:
            plots['a' if y < 110 else 'b'].append((x, y))
for label, pts in plots.items():
    counts = Counter(round((x-95.26)/11.79) for x, y in pts)
    print(label, len(pts), "distinct centers to 0.01 pt", len({(round(x, 2), round(y, 2)) for x, y in pts}),
          "per slot left to right", [counts[k] for k in range(23)])
# y-axis 0 and 5 percent ticks. Snap to .01 percentage point for tiny PDF rounding.
rates = [(round((x-95.26)/11.79)+1, round(5*(105.53705-y)/(105.53705-90.89441), 2))
         for x, y in plots['a']]
print("slot, % above five", [(i, p) for i, p in rates if p > 5])
print("exactly five", sum(p == 5 for i, p in rates),
      "above five if dropping slots 2-4", sum(p > 5 and i not in (2, 3, 4) for i, p in rates))

print("Extended Data Fig 4a | scaled from first stack, 314 Liver-HCC in Table 1")
groups = defaultdict(lambda: [0., 0.])
for a in doc[26].get_drawings():
    r = a['rect']
    if len(a['items']) == 1 and abs(r.width-6.983) < .02 and r.y0 < 172 and r.x0 > 120:
        groups[round(r.x0)][int(a['fill'][0] > .9)] += r.height
unit = sum(groups[min(groups)])/314
pairs = [(round(sum(groups[k])/unit), round(groups[k][1]/unit)) for k in sorted(groups)]
print("total, red bars in displayed order", pairs)
print("totals in shown groups", *map(sum, zip(*pairs)))
