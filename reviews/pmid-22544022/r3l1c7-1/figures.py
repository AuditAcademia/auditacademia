"""Read published image pixels and check group extrema. Run next to power.py."""

import csv
import hashlib
import sys
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import fitz
import numpy as np
from PIL import Image

from power import cutoff, prob, read_samples, write


def extract(file, page):
    with fitz.open(file) as doc:
        (entry,) = doc[page - 1].get_images()
        return np.asarray(
            Image.open(BytesIO(doc.extract_image(entry[0])["image"])).convert("RGB"),
            int,
        )


pdf, sup, docx, samples, out = map(Path, sys.argv[1:])
for path, digest in [
    (pdf, "9d2223c03b726e540c1397a5a73b33ede4597c2440835964a2fd466473754197"),
    (sup, "ab6a3b4e7097e1d44c3d41ba201b4a81f69e615894166e6f94a64a7b3b3b5d01"),
    (docx, "9f555fdbb8765472f8161d5603759e201f54089edaf45d10bd469e45af210cea"),
]:
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
img = extract(sup, 8)
with ZipFile(docx) as z:
    assert np.array_equal(
        img,
        np.asarray(Image.open(BytesIO(z.read("word/media/image7.png"))).convert("RGB")),
    )
f6 = extract(pdf, 33)
assert img.shape == (746, 1098, 3) and f6.shape == (1332, 1800, 3)


# Interpolate curve centers from the two columns bracketing the 50 tick.
# Component contrast against white is proportional to pixel coverage.
def tick_centers(line):
    return [
        np.average(g, weights=line[g])
        for g in np.split(
            np.flatnonzero(line > 10),
            np.flatnonzero(np.diff(np.flatnonzero(line > 10)) > 1) + 1,
        )
    ]


vertical = tick_centers(255 - img[60:288, 809:814].mean((1, 2)))
top, zero = np.array([vertical[0], vertical[-1]]) + 60
xx = 813 + tick_centers(255 - img[295:301, 813:1050].mean((0, 2)))[1]
print("S7c", xx, zero, top)
curves = []
for f, y1, y2 in [
    (0.1, 92, 105),
    (0.06, 165, 178),
    (0.04, 220, 230),
    (0.025, 258, 266),
    (0.02, 268, 274),
    (0.015, 275, 280),
    (0.01, 280, 284),
]:
    # Vertical windows selected by eye and color ordering in S7c.
    ys = np.arange(y1, y2)
    centers = [np.average(ys, weights=255 - img[ys, x].min(1)) for x in [853, 854]]
    y = np.interp(xx, [853, 854], centers)
    v = (zero - y) / (zero - top)
    k, d = cutoff(50, 0.001 / 3, 5e-7)
    literal = prob(f, 50, k, d, "printed")
    smooth = prob(f, 50, k, d, "boundary")
    tk, td = cutoff(50, 0.001, 1e-7)
    other = prob(f, 50, tk, td, "boundary")
    curves.append([f, xx, y, v, literal, smooth, other, abs(smooth - v) * (zero - top)])
    print(f, round(v, 5), round(smooth, 5), round(curves[-1][-1], 4))
write(
    out / "curves.csv",
    "effective_f x y graph printed boundary alternate boundary_gap_px",
    curves,
)
rows = read_samples(samples)
with (out / "first_crossings.csv").open() as fh:
    bounds = list(csv.DictReader(fh))
with (out / "thresholds.csv").open() as fh:
    thresholds = list(csv.DictReader(fh))


def predicted(row):
    m = 1 / (2 / float(row["purity"]) - 2 + float(row["ploidy"]))
    return next(int(t["depth"]) for t in thresholds if float(t["printed"]) <= m)


order = [
    "ALL",
    "Medulloblastoma",
    "TCGA - GBM",
    "Cell lines",
    "TCGA - HGS-OvCa",
    "MPD",
    "Liposarcoma",
    "Ovarian Cancer",
    "RCC",
    "Colorectal Cancer",
    "HCC",
    "Breast Cancer",
    "Esophageal adeno",
    "Lung adeno",
]
# Calibrate x in S7d against ticks at 10,20,...120. Rightmost dot
# has diameter about four pixels. Include either extreme even if dots touch.
ticks = np.array(tick_centers(255 - img[656:662, 145:351].mean((0, 2)))) + 145
print(ticks)
slope, intercept = np.polyfit(range(10, 121, 10), ticks, 1)
results = []
for j, group in enumerate(order):
    y = round(446.1 + 14.88 * j)
    mask = 255 - img[y - 3 : y + 4, 141:355].mean(2)
    end = np.flatnonzero((mask > 155).sum(0) >= 2)[-1]
    where = np.arange(end - 3, end + 1)
    center = 141 + np.average(where, weights=mask[:, where].sum(0))
    depth = (center - intercept) / slope
    recs = [
        (rows[int(r["line"]) - 2], r)
        for r in bounds
        if rows[int(r["line"]) - 2]["GROUP"] == group
    ]
    x, z = zip(*recs)
    literal = max(map(predicted, x))
    point, low, high = [
        max(int(r[key]) for r in z)
        for key in ("point_depth", "stated_interpolated_min", "stated_interpolated_max")
    ]
    tab = max(int(r["Coverage for 80% power"]) for r in x)
    results.append(
        [
            group,
            len(x),
            y,
            round(center, 4),
            round(depth, 4),
            round(depth),
            literal,
            point,
            low,
            high,
            tab,
        ]
    )
    print(group, round(depth, 3), literal, point, low, high, tab)
write(
    out / "depth_extremes.csv",
    "group rows y x depth_graph nearest printed_point boundary_point boundary_feasible_min boundary_feasible_max table_max",
    results,
)
print("matches", *[sum(r[5] == r[j] for r in results) for j in [6, 7, 10]])
# 6c. Determine the width of the zero-doubling (violet) bar.
order = [
    "MPD",
    "ALL",
    "TCGA - GBM",
    "RCC",
    "Prostate Cancer",
    "Other Sarcoma",
    "HCC",
    "Medulloblastoma",
    "Liposarcoma",
    "Colorectal Cancer",
    "Breast Cancer",
    "TCGA - HGS-OvCa",
    "Lung adeno",
    "Esophageal adeno",
]
denom = [55, 173, 168, 82, 42, 45, 92, 73, 61, 100, 84, 412, 297, 50]
with (out / "groups.csv").open() as fh:
    counts = {r["group"]: r for r in csv.DictReader(fh)}
res = []
for i, g in enumerate(order):
    y = round(101.5 + 24.38 * i)
    r, green, b = f6[y - 6 : y + 7, 1523:1753].mean(0).T
    length = ((b - green > 45) & (b - r > 40)).sum()
    rate = 1 - length / 230
    d = counts[g]
    assert int(d["n"]) == denom[i]
    expected = int(d["doubled"]) / denom[i]
    res.append(
        [
            g,
            y,
            length,
            rate,
            denom[i],
            int(d["doubled"]),
            expected,
            100 * (rate - expected),
        ]
    )
print("max bar gap in pp", max(abs(row[-1]) for row in res))
write(
    out / "bars.csv",
    "group y zero_width graph_rate n doubled calculated gap_percentage_points",
    res,
)
