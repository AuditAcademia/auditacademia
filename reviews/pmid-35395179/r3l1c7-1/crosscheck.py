"""Independent checks of plot geometry, group identities and workbook arithmetic."""

from collections import defaultdict
from math import comb, log10
from statistics import mean
from pathlib import Path
import sys

import openpyxl
import pdfplumber

base = Path(sys.argv[1])


def table(i):
    return list(
        openpyxl.load_workbook(base / f"s{i}.xlsx", read_only=True, data_only=True).active.values
    )[1:]


def center(o):
    return ((o["x0"] + o["x1"]) / 2, (o["top"] + o["bottom"]) / 2)


def strips(page, box):
    columns = defaultdict(dict)
    for o in page.rects + page.curves:
        x, y = center(o)
        color = o["non_stroking_color"]
        if not (o["fill"] and box[0] < x < box[2] and box[1] < y < box[3] and 2 < o["width"] < 19):
            continue
        if (
            not isinstance(color, tuple)
            or len(color) != 3
            or not (0.02 < min(color) and max(color) < 0.999)
        ):
            continue
        col = columns[round(x, 1)]
        assert color not in col
        col[color] = (o["height"], y)
    # Learn swatch order from the tallest instance of each segment.
    ranks = {}
    for col in columns.values():
        assert len(col) == 20
        for i, k in enumerate(sorted(col, key=lambda k: col[k][1])):
            if k not in ranks or col[k][0] > ranks[k][0]:
                ranks[k] = (col[k][0], i)
    order = sorted(ranks, key=lambda k: ranks[k][1])
    assert len(ranks) == 20
    return [
        [col[k][0] / sum(v[0] for v in col.values()) for k in order]
        for _, col in sorted(columns.items())
    ]


def dist(a, b):
    return 1 - sum(min(u, v) for u, v in zip(a, b))


with pdfplumber.open(base / "article.pdf") as src:
    main = strips(src.pages[13], (395, 100, 478, 195))
    small = strips(src.pages[42], (342, 569, 450, 682))
    assert len(main) == 4 and len(small) == 20
    mx = 0
    for target, lo, hi in zip(main, [0, 4, 9, 17], [4, 9, 17, 20]):
        vals = [mean(g) for g in zip(*small[lo:hi])]
        vals.pop(3)
        for v, w in zip(vals[:18], target[:18]):
            mx = max(mx, abs(v / sum(vals) - w))
    assert mx < 0.000061, mx
    upper = sum(main[2][j] for j in [1, 6, 8, 19])
    assert abs(upper - 0.43781) < 0.0001
    print("Maximum shared gap in percentage points", 100 * mx, "upper bound", upper)
    for group in [small[:4], small[4:9], small[9:17]]:
        print(
            "Node to group, average pair distance",
            mean(dist(t, s) for t in small[-3:] for s in group),
        )
    markers = []
    for c in src.pages[13].curves:
        x, y = center(c)
        rgb = c["non_stroking_color"]
        if (
            c["fill"]
            and 384 < x < 510
            and 240 < y < 384
            and abs(c["width"] - c["height"]) < 0.03
            and c["width"] > 0.2
            and rgb in ((0.68628,) * 3, (0.51373, 1, 0.16078), (0.79216, 0.094118, 0.10588))
            and abs(x - 494.928) > 0.01
        ):
            markers.append(y)
    assert len(markers) == 84, len(markers)
    for r, ix in [(0, 0), (1, 2)]:
        print(
            "7H height vs S5",
            (383.13 - sorted(markers)[ix]) * 3 / (383.13 - 244.95),
            -log10(table(5)[r][4]),
        )
    groups = defaultdict(list)
    for c in src.pages[6].curves:
        x, y = center(c)
        if (
            c["fill"]
            and 120 < x < 210
            and abs(c["width"] - 2.52) < 0.01
            and abs(c["height"] - 2.52) < 0.01
        ):
            if 306 < y < 370:
                groups["upper"].append(round((369.33 - y) * 150 / 63.02))
            if 398 < y < 462:
                groups["lower"].append(round((461.18 - y) * 200 / 63.02))
    assert len(groups["upper"]) == len(groups["lower"]) == 14
    assert set(groups["upper"]) ^ set(groups["lower"]) == {68, 109}
    print("Figure 3E common counts", len(set(groups["upper"]) & set(groups["lower"])))

# Exact integer arithmetic for the printed enrichment tails.
for r in table(4):
    k, n = map(int, r[2].split("/"))
    b, m = map(int, r[3].split("/"))
    prob = sum(comb(b, i) * comb(m - b, n - i) for i in range(k, min(n, b) + 1)) / comb(m, n)
    assert abs(prob / r[4] - 1) < 1e-10
for i, h in [(1, 132), (2, 122), (5, 138)]:
    s = sorted(table(i), key=lambda r: r[4])
    for j, v in enumerate(s):
        q = min(s[k][4] * h / (k + 1) for k in range(j, len(s)))
        assert abs(q / v[5] - 1) < 1e-10
# Equal 10% chance on both sides. Direct sum over possible numbers of positives.
for k in [4, 11, 16]:
    mass = sum(comb(16, j) * 9 ** (16 + k - j) for j in range(1, 17)) / 10 ** (16 + k)
    assert abs(mass - 0.9**k * (1 - 0.9**16)) < 1e-14
    first = next(j for j in range(1, 17) if comb(16, j) / comb(16 + k, j) < 0.05)
    print("Blanks, probability of zero against any, first Fisher hit count", k, mass, first)
print("Independent checks complete")
