#!/usr/bin/env python3
"""Read the error bars of Figures 1 to 3 of Doyen et al. 2012 off the published PNG files
and compare each half-length with SD / sqrt(n) from the SDs printed in the text.

Usage: python3 -I figure_bars.py <folder with g001.png, g002.png, g003.png>
The files are not in this folder. Their addresses and sha256 are in review.json, m4 to m6.
Needs Pillow. Scale: the top and bottom gridlines of each chart, whose values are printed.
"""
import math
import sys
from PIL import Image

N = 12.5  # equal cells assumed; the paper does not print the cell sizes


def centres(rows):
    groups = []
    for y in rows:
        if groups and y - groups[-1][-1] <= 2:
            groups[-1].append(y)
        else:
            groups.append([y])
    return [sum(g) / len(g) for g in groups]


def chart(folder, name, top, bottom, grid_x, cap, bars):
    im = Image.open(f"{folder}/{name}.png").convert("L")
    px, (_, height) = im.load(), im.size
    grid = centres([y for y in range(height) if all(px[x, y] < 215 for x in range(grid_x, grid_x + 60))])
    lo, hi = grid[0], grid[-1]
    value = lambda y: top - (y - lo) * (top - bottom) / (hi - lo)
    print(f"{name}: gridlines read as {', '.join(f'{value(y):.2f}' for y in grid)}")
    for label, x, mean, sd, note in bars:
        dark = lambda a, b: sum(px[i, y] < 110 for i in range(a, b))
        rows = []
        for y in range(int(lo), int(hi)):
            half = cap - cap // 2
            if (dark(x - cap, x - cap // 2) >= .8 * half and dark(x + cap // 2, x + cap) >= .8 * half
                    and dark(x - 3 * cap, x - 2 * cap) < .3 * cap and dark(x + 2 * cap, x + 3 * cap) < .3 * cap):
                rows.append(y)
        ends = [value(y) for y in centres(rows)]
        # A cap counts for this mean only if its mirror image is there too, or (on a dark
        # bar, where the lower cap cannot be told from the fill) if it is the only one.
        off = [abs(v - mean) for v in ends if abs(v - mean) > .03]
        pairs = [(a + b) / 2 for i, a in enumerate(off) for b in off[i + 1:] if abs(a - b) < .012]
        bar = min(pairs) if pairs else (off[0] if len(off) == 1 else float("nan"))
        print(f"  {label:<16} mean {mean:.2f}  bar +/-{bar:.3f}  text SD {sd:.2f} gives SE {sd / math.sqrt(N):.3f}  ratio {bar / (sd / math.sqrt(N)):.1f}  {note}")


d = sys.argv[1]
print(f"Half-length of each error bar in seconds. SE from the text assumes {N} people per cell.\n")
chart(d, "g001", 7.5, 5, 1200, 12, [
    ("Slow, No-Prime", 837, 6.73, .32, ""), ("Slow, Prime", 2079, 7.25, .33, ""),
    ("Fast, No-Prime", 837, 6.43, .40, "with SD .73: SE %.3f" % (.73 / math.sqrt(N))),
    ("Fast, Prime", 2079, 5.80, .73, "with SD .40: SE %.3f" % (.40 / math.sqrt(N)))])
chart(d, "g002", 7.5, 5, 200, 9, [
    ("Slow, No-Prime", 582, 6.52, .31, ""), ("Slow, Prime", 1442, 6.95, .36, ""),
    ("Fast, No-Prime", 582, 6.01, .39, ""), ("Fast, Prime", 1442, 6.06, .57, "")])
chart(d, "g003", .9, 0, 200, 9, [
    ("Slow, No-Prime", 462, .48, .32, ""), ("Slow, Prime", 1330, .29, .17, ""),
    ("Fast, No-Prime", 711, .72, .24, "text prints mean .41"), ("Fast, Prime", 1578, .40, .38, "text prints mean .73")])
