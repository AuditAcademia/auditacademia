"""Measure the bars of Figure 2. Needs Pillow and the PNG listed in review.json.

Usage: python3 figure_bars.py g002.png
Axis pixel rows are found from the tick marks; bar tops from the black outline.
"""
import sys
from PIL import Image

im = Image.open(sys.argv[1]).convert("RGB")
W, Ht = im.size
dark = lambda p: max(p) < 90
# (name, axis x-range to search, top tick value, bar centre offsets found by scanning)
PANELS = [("L FFG", 120, 560, 4), ("L STG/MTG", 800, 1240, 2), ("L PrG/PoG", 1480, 1920, 3)]
for name, x0, x1, top in PANELS:
    rows = range(760, 1150)
    axis = max(range(x0, x0 + 80), key=lambda x: sum(dark(im.getpixel((x, y))) for y in rows))
    ys = [y for y in rows if dark(im.getpixel((axis, y)))]
    y_top, y_zero = ys[0] + 1, ys[-1] - 1
    val = lambda y: top * (y_zero - y) / (y_zero - y_top)
    # Bar outlines: long vertical dark runs right of the axis that reach the baseline.
    cols = [x for x in range(axis + 8, x1) if all(dark(im.getpixel((x, y))) for y in range(y_zero - 60, y_zero - 6))]
    edges = [x for i, x in enumerate(cols) if i == 0 or x - cols[i - 1] > 3]
    bars = []
    for l, r in zip(edges[::2], edges[1::2]):
        x = l + (r - l) // 4
        y = next(y for y in range(y_top - 20, y_zero) if dark(im.getpixel((x, y))))
        bars.append(val(y + 1))
    print(name, "Rn Un Rt Ut =", " ".join(f"{b:.2f}" for b in bars),
          f"| U-R normal {bars[1] - bars[0]:+.2f}, suggestion {bars[3] - bars[2]:+.2f}" if len(bars) == 4 else f"| found {len(bars)} bars")
