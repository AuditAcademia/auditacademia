"""Screen the exact published cells. Consistency of recorded values is not specimen authentication."""

from collections import defaultdict, Counter
from decimal import Decimal
from itertools import combinations
from pathlib import Path
import hashlib
import json
import posixpath
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import openpyxl
import fitz
import numpy as np
from scipy import stats
from openpyxl.utils import get_column_letter as L, coordinate_to_tuple as rc

root = Path(sys.argv[1])
manifest = json.loads((Path(__file__).parent / "review.json").read_text(encoding="utf8"))
expected = {a["id"]: a["sha256"] for a in manifest["materials"]}


def read_book(n):
    (path,) = root.glob("*MOESM%d_ESM.xlsx" % n)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected["supp-" + str(n)]
    # Read the serialized decimals before any conversion to binary floats.
    raw = {}
    with ZipFile(path) as z:
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        links = {
            r.get("Id"): posixpath.normpath(posixpath.join("xl", r.get("Target"))).lstrip("/")
            for r in rels
        }
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        for sh in wb.findall(".//{*}sheet"):
            (rid,) = [v for k, v in sh.attrib.items() if k.endswith("}id")]
            sheet = ET.fromstring(z.read(links[rid]))
            raw[sh.get("name")] = {
                rc(c.get("r")): Decimal(c.findtext("{*}v"))
                for c in sheet.findall(".//{*}c")
                if c.get("t", "n") == "n" and c.findtext("{*}v")
            }
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    for sh in wb:
        sh.reset_dimensions()
        cells = {
            (i, j): str(x).strip()
            for i, row in enumerate(sh.values, 1)
            for j, x in enumerate(row, 1)
            if x is not None and str(x).strip()
        }
        cells.update(raw[sh.title])
        yield sh.title, cells
    wb.close()


def numeric(x):
    return isinstance(x, Decimal)


def coord(r, c):
    return L(c) + str(r)


books = {}
for n in range(3, 22):
    books[n] = dict(read_book(n))
    print(
        "MOESM",
        n,
        len(books[n]),
        "sheets, numeric cells",
        sum(numeric(v) for s in books[n].values() for v in s.values()),
    )
print("Spreadsheets", len(books), "sheets", sum(map(len, books.values())))
fig = {key: s for n in range(9, 22) for key, s in books[n].items()}
assert len(fig) == sum(len(books[n]) for n in range(9, 22))


# S1 and S2 are inventories, S3-S5 are statistical tables, S6 holds marker lists.
def rows_of(sheet):
    rows = defaultdict(dict)
    for (r, c), v in sorted(sheet.items()):
        rows[r][c] = v
    return rows


for n in (3, 4):
    (sheet,) = books[n].values()
    rows = rows_of(sheet)
    rows = {r: row for r, row in rows.items() if len(row) >= (2 if n == 3 else 3)}
    repeated = defaultdict(list)
    for r, row in rows.items():
        repeated[tuple(row.items())].append(r)
    print(
        "Inventory",
        n - 2,
        "full row repeats including headers",
        [rs for rs in repeated.values() if len(rs) > 1],
    )
    if n == 3:
        seq = [row[2].upper() for row in rows.values() if row.get(1) != "Name"]
        print("S1 entries", len(seq), "repeated sequences", len(seq) - len(set(seq)))
        assert len(seq) == len(set(seq))

profiles = defaultdict(list)
for n in (5, 6, 7):
    for name, s in books[n].items():
        rows = rows_of(s)
        del rows[1]
        names = [row[1] for row in rows.values()]
        assert len(names) == len(set(names))
        for i, row in rows.items():
            vector = tuple(row[j] for j in range(2, 7))
            assert all(numeric(x) for x in vector)
            profiles[vector].append((n, name, i))
print(
    "S3-S5 total rows, distinct five-field profiles",
    sum(map(len, profiles.values())),
    len(profiles),
)
print("Repeated profiles", [v for v in profiles.values() if len(v) > 1])

for key, s in books[8].items():
    entries = defaultdict(list)
    for (r, c), v in sorted(s.items()):
        entries[v].append(coord(r, c))
    print(
        "S6",
        key,
        "entries, unique, repeats",
        len(s),
        len(entries),
        [(name, ls) for name, ls in entries.items() if len(ls) > 1],
    )

# Exact equality of all stored numeric entries, including ties. Report complete
# rows and columns independent of spacing, and then ordered sub-sequences.
value_index = defaultdict(list)
whole = defaultdict(list)
for key, s in fig.items():
    lines = defaultdict(list)
    for (r, c), v in sorted(s.items()):
        if numeric(v):
            value_index[v].append((key, coord(r, c)))
            lines["row", r].append(v)
            lines["column", L(c)].append(v)
    for (kind, i), line in lines.items():
        if len(line) >= 2 and len(set(line) - {0, 1}) >= 2:
            whole[tuple(line)].append((key, kind, i))
print(
    "Figure numeric cells, distinct numbers and repeated numbers",
    sum(map(len, value_index.values())),
    len(value_index),
    sum(len(x) > 1 for x in value_index.values()),
)
print(
    "Excluding 0 and 1, repeated numbers",
    sum(v not in (0, 1) and len(x) > 1 for v, x in value_index.items()),
)
for v, locs in whole.items():
    if len(locs) > 1:
        print("Whole line match", locs, "length", len(v))
if "--all-ties" in sys.argv:
    for v, locs in sorted(value_index.items()):
        if len(locs) > 1:
            print("Value", v, locs)


def windows(length):
    idx = defaultdict(list)
    for key, s in fig.items():
        if not s:
            continue
        for (i, j), v in s.items():
            if not numeric(v):
                continue
            for dx, dy in [(1, 0), (0, 1)]:
                limit = (maxima[key][dy] - (j if dy else i)) // (length - 1)
                for step in range(1, limit + 1):
                    at = tuple((i + dx * step * k, j + dy * step * k) for k in range(length))
                    vals = tuple(s.get(p) for p in at)
                    if all(numeric(x) for x in vals) and len(set(vals) - {0, 1}) >= 3:
                        idx[vals].append((key, at))
    return idx


maxima = {key: (max(i for i, j in s), max(j for i, j in s)) for key, s in fig.items()}


def positions(paths):
    return " ".join(
        key.replace("Ext. Fig. ", "ED").replace("Fig. ", "F")
        + " "
        + ",".join(coord(*ij) for ij in locs)
        for key, locs in paths
    )


for length in (3, 4):
    idx = windows(length)
    # Count only disjoint matches. Long blocks produce many overlapping hits.
    families = Counter()
    for vals, paths in idx.items():
        hits = set()
        for a, b in combinations(paths, 2):
            if a[0] == b[0] and set(a[1]) & set(b[1]):
                continue
            hits.add(tuple(sorted({a[0], b[0]})))
        families.update(sorted(hits))
        if hits and (
            "--all-ties" in sys.argv
            or any(
                k in ("Fig. 1a", "Ext. Fig. 2a", "Ext. Fig. 2f", "Ext. Fig. 8c") for k, x in paths
            )
        ):
            print("Window", positions(paths), [float(v) for v in vals])
    print(
        "Length",
        length,
        "distinct matching windows per sheet combination",
        sorted(families.items()),
    )


def plot_8c():
    article = root / "article.pdf"
    assert hashlib.sha256(article.read_bytes()).hexdigest() == expected["pdf"]
    with fitz.open(article) as doc:
        pic = doc[20].get_pixmap(
            matrix=fitz.Matrix(10, 10), clip=fitz.Rect(410, 90, 500, 155), alpha=False
        )
    im = np.frombuffer(pic.samples, dtype=np.uint8).reshape(pic.height, pic.width, 3)
    assert im.shape == (650, 900, 3)
    for key, tick_x, top, grey, pink, coords in [
        ("Fibroblasts", 80, 3000, 135, 209, "CDEF"),
        ("Splenocytes", 630, 15000, 690, 773, "MNOP"),
    ]:
        # Independent calibration for each of the two axes.
        ticks = np.where(im[:, tick_x : tick_x + 10].max(axis=(1, 2)) < 100)[0]
        mids = [
            float(np.mean(v))
            for v in np.split(ticks, np.where(np.diff(ticks) > 1)[0] + 1)
            if len(v) > 2
        ]
        assert len(mids) == 4
        m, b = np.polyfit(mids, np.linspace(top, 0, 4), 1)
        print("ED8c", key, "tick centers", mids, "units/pixel", round(abs(m), 3))
        numbers = [float(fig["Ext. Fig. 8c"][rc(c + "13")]) for c in coords]
        print("Sheet", coords, numbers, "means", np.mean(numbers[:2]), np.mean(numbers[2:]))
        for x in (grey, pink):
            tops = []
            for off in (0, 3, 6):
                stripe = im[:, x + off : x + off + 3, 1].mean(axis=1)
                for cut in (210, 220, 230):
                    yy = round(mids[-1])
                    while yy > 0 and stripe[yy - 1] < cut:
                        yy -= 1
                    tops.append(yy)
            print(
                "Bar top pixel range",
                min(tops),
                max(tops),
                "estimated pg/mg",
                round(b + m * np.median(tops), 1),
                "plus/minus 2 pixel range",
                sorted(round(b + m * y, 1) for y in (min(tops) - 2, max(tops) + 2)),
            )


plot_8c()


def pull(tab, row, cols):
    s = fig[tab]
    return [
        float(s.get(rc(c + str(row)), np.nan)) if numeric(s.get(rc(c + str(row)))) else np.nan
        for c in cols
    ]


def rtest(x):
    return stats.ttest_1samp(np.log(x), 0).pvalue


tests = [
    ("Fig. 1a", 12, "UVWXYZ", [1]),
    ("Fig. 1a", 13, "UVWXYZ", [1, 2, 3]),
    ("Ext. Fig. 2a", 11, "OPQR", [2]),
    ("Ext. Fig. 2a", 24, "LMN", [1]),
    ("Ext. Fig. 2a", 39, "OPQR", [3, 4]),
    ("Ext. Fig. 2f", 10, "IJK", [2]),
    ("Ext. Fig. 2f", 10, "LMN", [2]),
    ("Ext. Fig. 2f", 12, "IJK", [2]),
    ("Ext. Fig. 2f", 12, "LMN", [2]),
]


def ratio_check(v, indexes):
    w = np.delete(v, np.array(indexes, dtype=int) - 1)
    w = w[np.isfinite(w)]
    gm = np.exp(np.log(w).mean())
    return (len(w), round(float(gm), 6), round(float(rtest(w)), 8) if len(w) > 1 else "undefined")


# All comparators here are normalized to 1 by experiment. One ratio per pair.
for tab, row, cols, targets in tests:
    v = np.array(pull(tab, row, cols))
    control = "FGH" if tab.endswith("2f") else "".join(L(rc(c + "1")[1] - len(cols)) for c in cols)
    assert all(x == 1 for x in pull(tab, row, control))
    print(tab, fig[tab][row, 2], cols, "matching positions", targets, "ratios", v)
    print("n, geometric mean, two-sided paired log ratio P", ratio_check(v, []))
    for i in range(1, len(v) + 1):
        if np.isfinite(v[i - 1]):
            print("omit pair", i, ratio_check(v, [i]))
    if row == 13 and tab == "Fig. 1a":
        for a, b in combinations(range(1, len(v) + 1), 2):
            print("omit IFI44 pairs", a, b, ratio_check(v, [a, b]))


def vals(key, coords):
    return np.array([float(fig[key][rc(c)]) for c in coords])


def pvals(samples):
    if len(samples) == 2:
        return np.array([stats.ttest_ind(*samples).pvalue])
    out = stats.tukey_hsd(*samples)
    return out.pvalue[1, [k for k in range(len(samples)) if k != 1]]


def all_ties(key, sets):
    labs = [v for s in sets for v in s]
    gs = [vals(key, s) for s in sets]
    counts = Counter(fig[key][rc(c)] for c in labs)
    for pair, n in counts.items():
        if n < 2 or pair in (0, 1):
            continue
        refs = [c for c in labs if fig[key][rc(c)] == pair]
        print(
            key,
            " ".join(refs),
            float(pair),
            "means",
            np.round([x.mean() for x in gs], 6),
            "P",
            pvals(gs).round(6),
        )
        for c in refs:
            out = [vals(key, [m for m in group if m != c]) for group in sets]
            print(" omit", c, np.round([x.mean() for x in out], 6), pvals(out).round(6))


def partition(key, rows, cols):
    for row in rows:
        all_ties(key, [[c + str(row) for c in g] for g in cols.split()])


print(
    "Selected scalar ties. P order is second versus each other group in sheet order, or single two-group test."
)
partition("Fig. 1d", range(11, 21), "CDEF GHIJKL MNOPQR")
partition("Fig. 1e", range(11, 21), "CDE FGHI JKLMNO")
partition("Ext. Fig.4b", range(8, 15), "CDEF GHIJKLM NOPQR")
partition("Ext. Fig. 4h", range(10, 19), "DEFG HIJK LMNO")
partition("Ext. Fig. 8i", range(10, 21), "DEFG HIJK")
all_ties("Fig. 4k", [[c + str(i) for i in [12, 13, 14]] for c in "CDEF"])
all_ties("Fig. 3e", [[c + str(i) for i in range(9, top)] for c, top in [("C", 22), ("D", 19)]])

# Compare each individual omission to the same contrast in the original
# Tukey family. Removing one observation affects the common residual variance.
for name, sets, target in [
    ("ED4b Il1b", [[c + "8" for c in cs] for cs in ["CDEF", "GHIJKLM", "NOPQR"]], 1),
    ("ED4b Gbp2", [[c + "14" for c in cs] for cs in ["CDEF", "GHIJKLM", "NOPQR"]], 1),
    ("Fig 4k anti-TNF", [[c + str(i) for i in [12, 13, 14]] for c in "CDEF"], 1),
]:
    key = "Fig. 4k" if name.startswith("Fig") else "Ext. Fig.4b"

    # Studentized range for one preselected contrast of the family.
    def tukey(groups):
        x, y = groups[1:3]
        df = sum(len(u) - 1 for u in groups)
        mse = sum(((u - u.mean()) ** 2).sum() for u in groups) / df
        q = abs(x.mean() - y.mean()) / np.sqrt(mse * (1 / len(x) + 1 / len(y)) / 2)
        return stats.studentized_range.sf(q, len(groups), df)

    full = [vals(key, g) for g in sets]
    assert abs(pvals(full)[target] - tukey(full)) < 1e-8
    pv = {
        c: round(float(tukey([vals(key, [w for w in group if w != c]) for group in sets])), 6)
        for g in sets
        for c in g
    }
    print(
        name,
        "single omissions",
        pv,
        "at least .05",
        sum(p >= 0.05 for p in pv.values()),
        "of",
        len(pv),
    )


# Compare aligned, contiguous numeric blocks across panels after a single
# multiplicative rescaling. This is an exploratory match criterion, not a test.
def rescale_scan(size=6, tol=0.005):
    blocks = []
    for key, s in fig.items():
        for (i, j), v in s.items():
            if not numeric(v) or v <= 0:
                continue
            for step in ((0, 1), (1, 0)):
                vals = [s.get((i + step[0] * k, j + step[1] * k)) for k in range(size)]
                if not all(numeric(val) and val > 0 for val in vals) or len(set(vals)) < 4:
                    continue
                blocks.append((key, coord(i, j), step, vals))
    x = np.array([v[-1] for v in blocks], float)
    norm = x / x[:, :1]
    hits = Counter()
    for i in range(len(x)):
        q = norm[i + 1 :] / norm[i]
        good = q.max(1) / q.min(1) <= 1 + tol
        for j in np.where(good)[0] + 1 + i:
            a, b = blocks[i][:3], blocks[j][:3]
            hits[a[0], b[0]] += 1
            if "--all-ties" in sys.argv:
                print("Aligned blocks", a, b)
    print("Scaled blocks", size, len(blocks), sorted(hits.items()))


rescale_scan()
for gr, hr in [(13, 14), (19, 12), (26, 15), (32, 17)]:
    g, h = fig["Ext. Fig. 4g"], fig["Ext. Fig. 4h"]
    assert g[gr - 3, 2] == h[hr, 3]
    x = np.array([float(g[gr, c]) for c in range(3, 15)])
    y = np.array([float(h[hr, c]) for c in range(4, 16)])
    pred = x / x[4:8].mean()
    assert np.array_equal(np.round(pred, 6), y)
    print(
        "ED4g to ED4h",
        g[gr - 3, 2],
        gr,
        hr,
        "matched at 6 places",
        sum(np.round(pred, 6) == y),
        "max absolute difference",
        float(max(abs(pred - y))),
    )

for er, fr in [(8, 18), (22, 15), (29, 14)]:
    a = fig["Ext. Fig. 4a"]
    x = np.array([float(a[er, c]) for c in range(3, 20) if c != 7])
    y = vals("Fig. 1d", [c + str(fr) for c in "CDEFGHIJKLMNOPQR"])
    pred = x / x[4:10].mean()
    print(
        "ED4a to Fig 1d",
        er,
        fr,
        "matched at 6 decimal places",
        sum(np.round(pred, 6) == y),
        "max difference",
        max(abs(pred - y)),
    )
for panel, row, groups in [
    ("Ext. Fig. 4a", 15, "CDEF GHIJ KLMN"),
    ("Fig. 1d", 17, "CDEF GHIJKL MNOPQR"),
]:
    series = [vals(panel, [c + str(row) for c in g]) for g in groups.split()]
    print(
        "Kidney Cxcl9",
        panel,
        [len(g) for g in series],
        [np.mean(g) for g in series],
        "treated/vehicle",
        series[2].mean() / series[1].mean(),
        "young/vehicle per individual",
        series[0] / series[1].mean(),
        "Tukey within these three groups",
        pvals(series),
    )

a = vals("Ext. Fig. 4a", [c + "15" for c in "CDEF"])
b = vals("Fig. 1d", [c + "17" for c in "CDEF"])
print("Cxcl9 range ratios for four young controls", max(a) / min(a), max(b) / min(b))
# Repeating a marker name affects a naive row-weighted average. The set
# intersection in the archived AddModuleScore path instead removes repeats.
markers = list(books[8]["Microglia"].values())
print(
    "Microglia list weight of either duplicated name, row versus unique",
    2 / len(markers),
    1 / len(set(markers)),
)
