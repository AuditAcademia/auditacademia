"""Checks on embedded publisher images, in pixels from the top left."""

import csv
import hashlib
import sys
from io import BytesIO
from pathlib import Path

import fitz
import numpy as np
from PIL import Image

pdf = Path(sys.argv[1])
assert (
    hashlib.sha256(pdf.read_bytes()).hexdigest()
    == "6639a247bf127e0504f0cc5de75d3304b33f36334e97a2b138716f39341b50b1"
)
doc = fitz.open(pdf)
out = Path(sys.argv[2])
out.mkdir(exist_ok=True, parents=True)


def image(page):
    (ref,) = doc[page - 246].get_images()
    blob = doc.extract_image(ref[0])["image"]
    return np.asarray(Image.open(BytesIO(blob)).convert("RGB"), dtype=int)


def emit(name, header, rows):
    with (out / (name + ".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


u = image(250)
r, g, b = u.transpose(2, 0, 1)
dark = u.max(2) < 100


def bar(x, lo):
    # Wide horizontal black top edge, excluding the narrower SD cap.
    t = np.where(dark[lo:692, x - 6 : x + 6].sum(1) > 7)[0] + lo
    return t[t <= t.min() + 1].mean()


rows = []
for i in range(10):
    x = round(728.4 + i * 50.64)
    y = x + 15
    lo = 440 if i else 400
    a = bar(x, lo)
    z = bar(y, lo)
    mask = dark[lo:690, y - 4 : y + 5].sum(1) >= 3
    caps = lo + np.flatnonzero(mask)
    high = caps.min()
    low = caps.max() if i != 6 else 691  # lower edge meets the axis
    gap = max(high - a, a - low)  # positive if outside
    rows.append(
        [i + 1, x, y, a, z, high, low, gap, round(100 * (a - z) / (692 - a), 3)]
    )
emit(
    "panel2d",
    "signature blue_x red_x blue_top red_top upper_cap lower_cap_or_axis signed_gap_px relative_difference_pct",
    rows,
)
assert [x[0] for x in rows if x[-2] > 0] == [1, 3, 4, 5, 7, 8]
print("bar checks", rows)
# Recognition tops, allowing room for narrow error bars.
tops = []
for x in [722, 774, 827, 879, 931, 983, 1036, 1088, 1140, 1193]:
    t = np.where(dark[31:121, x - 5 : x + 5].sum(1) >= 7)[0]
    tops.append(t[0] + 31)
emit(
    "panel2b",
    "signature top_y approx_recognition",
    [(i + 1, y, round(1 - 0.1 * (y - 36) / (332 - 36), 4)) for i, y in enumerate(tops)],
)
print("recognition", tops, 1 - 0.1 * (max(tops) - 36) / (332 - 36))


# 2A, tick levels transcribed at pixel centers. Read center of marker
# from majority-color rows inside the two hand-selected windows.
def center(mask, x, guess):
    v = mask[guess - 10 : guess + 11, x - 5 : x + 6].sum(1)
    t = np.flatnonzero(v >= 7) + guess - 10
    return 0.5 * (t.min() + t.max())


a2 = []
for n, x, h, k in [(10, 380, 275, 90), (15, 550, 232, 309)]:
    be = center((b - r > 55) & (g < 95), x, h)
    rs = center((r - b > 85) & (g < 110), x, k)
    a2.append(
        [
            n,
            x,
            be,
            rs,
            round(800 + 3000 * (320 - be) / 250),
            round(0.3 + 0.7 * (317 - rs) / 240, 3),
        ]
    )
print(a2)
emit("panel2a", "rank x blue_y red_y approx_right_scale approx_left_scale", a2)
# 2F, manual circle centers. Confirm that corresponding colored dots
# exist in small windows. Test only a common unscaled squared sum.
f2 = []
for x, blue, red in [(752, 1018, 987), (925, 1104, 1094), (973, 935, 969)]:
    for y, mask in [(red, r - b > 55), (blue, b - r > 55)]:
        assert mask[y - 3 : y + 4, x - 3 : x + 4].sum() >= 12
    f2.append([x, blue, red, round(((blue - red) * 300 / (1115 - 788)) ** 2, 2)])
print("2F conditional sum", sum(t[-1] for t in f2))
emit("panel2f", "x blue_y red_y approx_squared_delta", f2)
# 3C and 3G, count grey grid or dark axis pixels around visually read labels.
r, g, b = image(252).transpose(2, 0, 1)


def grid(y, x0, x1):
    v = ((r < 230) & (abs(r - b) < 25) & (abs(r - g) < 25))[y - 2 : y + 3, x0:x1].sum(1)
    assert v.max() > 90
    return np.mean(np.where(v >= 0.90 * v.max())[0]) + y - 2


ticks = [grid(y, 75, 1098) for y in (786, 705, 624, 542, 462, 381)]
assert np.max(abs(np.diff(ticks) + 81)) <= 2
emit("panel3c", "label y", zip([0.7, 0.75, 0.8, 0.85, 0.90, 1.0], ticks))
levels = [grid(y, 730, 1249) for y in (1334, 1436, 1539, 1641)]
slope, intercept = np.polyfit(levels, [0, -1, -2, -3], 1)
v = (r - g > 50)[1449:1460, 730:1249].sum(1)
line = np.mean(np.where(v >= 0.90 * v.max())[0]) + 1449
true_y = (np.log10(0.05) - intercept) / slope
print("3C", ticks, "3G", levels, line, 10 ** (line * slope + intercept), true_y)
emit(
    "panel3g",
    "label y fitted_value",
    [
        (label, h, round(10 ** (h * slope + intercept), 6))
        for label, h in zip(
            [1, 0.1, 0.01, 0.001, 0.05, "expected_for_0.05"], [*levels, line, true_y]
        )
    ],
)
r, g, b = image(256).transpose(2, 0, 1)
# Figure 6A, both arrows read CpTpCpApG by eye. Colors do not identify sequence.
for x in (540, 556):
    t = np.where(r[55:350, x] - g[55:350, x] > 75)[0] + 55
    print("6A", x, t.min(), t.max())
    assert len(t) > 140
assert g[460, 585] > r[460, 585] and r[492, 585] > g[492, 585]
