"""Zhang et al. (Cancer Med 2021). Statistical checks on published tables and figure scales only."""

from pathlib import Path
import math, itertools, sys, re, zipfile, collections
from xml.etree import ElementTree as ET
import numpy as np
import scipy.ndimage as ndi
from scipy.stats import fisher_exact, false_discovery_control, chi2_contingency
import openpyxl, pymupdf

root, *cites = map(Path, sys.argv[1:])


def txt(x):
    return "".join(x.itertext()).strip()


def word(f):
    with zipfile.ZipFile(f) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    return [
        [
            [
                "".join(u.text or "" for u in c.iter() if u.tag.endswith("}t")).strip()
                for c in r.findall("{*}tc")
            ]
            for r in t.findall("{*}tr")
        ]
        for t in doc.findall(".//{*}tbl")
    ]


H, E, S, I, C = "heli_pos", "ebv_pos", "GS", "MSI", "CIN"
n = {E: 47, H: 200, I: 59, C: 380, S: 1017}


def p(a, b, c, d):
    return fisher_exact([[a, b - a], [c, d - c]]).pvalue


def contrast(a, b, c, d):
    print(
        f"{a}/{b} ({a / b:.4%}) v {c}/{d} ({c / d:.4%}), RR {(a / b) / (c / d):.5f}, Fisher {p(a, b, c, d):.9g}"
    )


def xl(number):
    book = openpyxl.load_workbook(
        root / f"CAM4-10-2461-s00{number}.xlsx", read_only=True, data_only=True
    )
    assert len(book.sheetnames) == 1
    rows = list(book.worksheets[0].values)
    book.close()
    print(number, len(rows) - 1, "records", len(rows[0]), "columns")
    return rows[1:]


a, b, c, u = map(xl, range(1, 5))
assert len(a) == 11032 and len(set(a)) == len(a)
trio = ["ARID1A", "PIK3CA", "TP53"]
focus = [r for r in a if r[1] in (H, E) and r[2] in trio]
assert collections.Counter(focus) == collections.Counter(u)
for data, freq in [(a, c), (u, b)]:
    counts = collections.Counter(x[8] for x in data)
    assert counts == {k: v for k, v, w in freq}
    off = [
        (k, v, w, v / len(data))
        for k, v, w in freq
        if abs(v / len(data) - w) > 0.00050001
    ]
    print(len(counts), "types, exact counts. Outside display rounding", off)
    print("Most common", counts.most_common(7))
print("Table 2 vs file 002", b[4:6])
for i in [10, 13, 14]:
    values = collections.Counter(r[i] for r in u)
    print(
        "Table 3 or prediction",
        i + 1,
        values.most_common(),
        f"damaging {values['D'] / len(u):.3%}, available {len(u) - values['.']}",
    )
print(
    "sample-gene multiplicities",
    sorted(
        collections.Counter(
            collections.Counter((r[0], r[2]) for r in u).values()
        ).items()
    ),
    "unique samples",
    len(set(r[0] for r in u)),
)
unequal = [
    (i, str(r[2]), r[3].split(":")[0])
    for i, r in enumerate(a, 2)
    if str(r[2]) != r[3].split(":")[0]
]
print("Gene vs Gene.ID prefix", len(unequal), unequal[:10])
assert unequal == [(2068, "2021-09-09 00:00:00", "SEPT9")]
a = [r if isinstance(r[2], str) else r[:2] + (r[3].split(":")[0],) + r[3:] for r in a]
universe = sorted(set(r[2] for r in a))
membership = collections.defaultdict(set)
samples = collections.defaultdict(set)
events = collections.Counter()
for r in a:
    i, x, g = r[:3]
    samples[x].add(i)
    membership[g, x].add(i)
    events[g, x] += 1
assert sum(len(v) for v in samples.values()) == len(set(r[0] for r in a))


def count(g, x):
    return len(membership[g, x])


print(
    len(universe),
    "genes. Group, Fig 1 n, represented sample IDs, missing from mutation rows, mutation rows, ID range",
)
for x in n:
    print(
        x,
        n[x],
        len(samples[x]),
        n[x] - len(samples[x]),
        sum(1 for r in a if r[1] == x),
        min(samples[x]),
        max(samples[x]),
    )
print("Figure 1 percentages, including both meanings of positive")
print(
    "EBV alone, EBV including dual, H category, H incl dual",
    *[round(z / 1703 * 100, 4) for z in (37, 47, 200, 210)],
)
print("Distinct IDs and raw rows in selected genes")
for g in trio + ["PTEN", "EPAS1", "AKT3", "BTK", "MLH1", "CDH1", "POLE", "RHOA"]:
    print(g, *[f"{x} {count(g, x)}/{events[g, x]}" for x in n])
print(
    "EPAS1 H Excel rows",
    [i for i, r in enumerate(a, 2) if r[1] == H and r[2] == "EPAS1"],
)
z = word(root / "CAM4-10-2461-s005.docx")
docrows = {}
shown = []
mismatch = []
for tab, y in zip(z, [E, S], strict=True):
    kind = "mutation"
    for row in tab:
        if row[0] == "CNV difference":
            kind = "CNV"
        if not row[1].isdigit():
            continue
        g, ah, ay, pub, q, rh, ry, fc, sign = row
        v, w = int(ah), int(ay)
        F = p(v, n[H], w, n[y])
        assert abs(float(pub) - F) < max(0.0006 * F, 1e-14)
        assert (
            abs(v / n[H] - float(rh)) < 0.00006 and abs(w / n[y] - float(ry)) < 0.00006
        )
        fold = (v / n[H]) / (w / n[y]) if w else math.inf
        assert (np.isinf(fold) and fc == "Inf") or abs(float(fc) - fold) <= 0.001 * fold
        assert (sign == "increase") == (fold > 1)
        docrows[y, kind, g] = (v, w, F, float(q))
        shown.append((y, kind, g, sign, F, float(q)))
        if kind == "mutation" and (v, w) != (count(g, H), count(g, y)):
            mismatch.append((y, g, v, w, count(g, H), count(g, y)))
for x in shown:
    print("DOCX", *x[:4], f"P={x[4]:.8g} q={x[5]:g} q<.20 {x[5] < 0.20}")
print("Mismatches DOCX and XLSX pairs", len(mismatch), mismatch)
for y, k, N in [
    (E, "mutation", 11),
    (E, "CNV", 9),
    (S, "mutation", 154),
    (S, "CNV", 29),
]:
    vals = sorted((pv, q, g) for yy, kk, g, sg, pv, q in shown if (yy, kk) == (y, k))
    # A first-rank implied test count under BH. Only the low-P rows are printed.
    print(y, k, "first q/p", round(vals[0][1] / vals[0][0], 4), "illustrative m", N)
    qb = false_discovery_control([r[0] for r in vals] + [1.0] * (N - len(vals)))
    for (pv, q, g), qmax in zip(vals, qb):
        print(" ", g, "q if all hidden P=1", f"{qmax:.8g}", "printed", q)
print(
    "Eight enrichments at nominal .05 and adjusted .20",
    [
        (g, round(q, 5))
        for y, k, g, s0, f, q in shown
        if y == S and s0 == "increase" and f < 0.05
    ],
)
print(
    "Among those, q<.20",
    [
        g
        for y, k, g, s0, f, q in shown
        if y == S and s0 == "increase" and f < 0.05 and q < 0.20
    ],
)

print(
    "XLSX screen. Keep the denominators of Fig 1. The three comparator definitions answer different questions."
)
for groups in [(E,), (S,), (I, C, S)]:
    ytot = sum(n[x] for x in groups)

    def ct(g):
        return sum(count(g, x) for x in groups)

    for cut in [10, 11, 0]:
        sel = [g for g in universe if count(g, H) + ct(g) >= cut]
        pv = [p(count(g, H), n[H], ct(g), ytot) for g in sel]
        q = false_discovery_control(pv)
        rec = sorted(zip(pv, sel, q))
        print(
            "comparator",
            groups,
            "min carriers",
            cut,
            "tested",
            len(sel),
            "q<.20",
            [(gg, f"{qq:.7g}") for pp, gg, qq in rec if qq < 0.2],
            "min q",
            f"{min(q):.7g}",
        )
        if cut == 10:
            for pp, gg, qq in rec:
                if pp < 0.05 or gg in trio + ["MLH1", "BTK", "AKT3", "PTEN", "EPAS1"]:
                    print(gg, count(gg, H), ct(gg), f"P={pp:.9f} q={qq:.9f}")
print("EPAS1 comparison if forced into screen")
contrast(count("EPAS1", H), 200, count("EPAS1", S), 1017)
print(
    "Contrast for TP53, all other non-EBV samples, then dual-positive bounds if bacterial detection defines group"
)
tpOthers = sum(count("TP53", x) for x in (S, I, C))
contrast(count("TP53", H), 200, tpOthers, 1456)
for i in range(11):
    contrast(count("TP53", H) + i, 210, tpOthers + count("TP53", E) - i, 1493)
print("Bounds restricting H to low CIS AND MSS under the two printed margins")
for shared in [161, 171]:
    for g in ["TP53", "AKT3", "TERC", "NFE2L2", "MCL1", "TOP1"]:
        j = count(g, H) if g in ["TP53", "AKT3"] else docrows[S, "CNV", g][0]
        print(shared, g, max(j - 200 + shared, 0), min(j, shared))
print(
    "Implied microsatellite and chromosome comparisons, pooled comparator or MSI excluded for low CIS"
)
contrast(10, 200, 59, 1456)
contrast(171, 200, 1017, 1397)
for x in [E, S]:
    print(
        "PTEN" if x == E else "EPAS1",
        x,
        "joint IDs",
        sum(count("PTEN" if x == E else "EPAS1", v) for v in [H, x]),
    )
print("Male proportions using whole categories")
gender = [76.6, 71.5, 69.5, 73.2, 65.5]
totals = list(n.values())


def possible(j, goal):
    return [k for k in range(j + 1) if abs(100 * k / j - goal) < 0.049999999]


male = [possible(j, goal) for j, goal in zip(totals, gender)]
print(male)


def chi(cases, sizes):
    return chi2_contingency([[k, j - k] for k, j in zip(cases, sizes)]).pvalue


mc = [x[0] for x in male]
print(
    sum(mc),
    chi(mc, totals),
    "BH for four tests if other P values are .0003, .0001, .0001",
    false_discovery_control([chi(mc, totals), 0.0003, 0.0001, 0.0001])[0],
)
# If variable-specific denominators differ, search on the printed percentages only.
found = False
for omitted in range(1, 150):
    for j in range(5):
        newtot = totals.copy()
        newtot[j] -= omitted
        if newtot[j] < 1:
            continue
        for a1 in possible(newtot[j], gender[j]):
            newmc = mc.copy()
            newmc[j] = a1
            out = chi(newmc, newtot)
            if round(out, 3) == 0.063:
                print(
                    "one-column sensitivity, only if missing sex data",
                    newmc,
                    newtot,
                    out,
                )
                found = True
                break
        if found:
            break
    if found:
        break
print("Figure 3 literal fractions, including Others")
for label, xs in zip(
    [E, H, I, C, S],
    [
        [0.448, 0.232, 0.0714, 0.0988, 0.078, 0.0732],
        [0.494, 0.205, 0.0699, 0.0698, 0.0668, 0.0982],
        [0.207, 0.224, 0.0478, 0.0618, 0.0504, 0.412],
        [0.541, 0.216, 0.0661, 0.0661, 0.0529, 0.0766],
        [0.516, 0.236, 0.0398, 0.0835, 0.0484, 0.0781],
    ],
):
    print(label, round(sum(xs), 6))
print("MSI signatures 6+15+20", 0.412 + 0.0478 + 0.0618)
book = pymupdf.open(root / "article.pdf")


def fig(pg):
    img = pymupdf.Pixmap(book, book[pg - 1].get_images()[0][0])
    return (
        np.frombuffer(img.samples, dtype=np.uint8)
        .reshape(img.height, img.width, -1)[:, :, :3]
        .astype(int)
    )


def blocks(a):
    return [
        (x.start, x.stop, y.start, y.stop, int(a[y, x].sum()))
        for y, x in ndi.find_objects(ndi.label(a)[0])
    ]


def mids(v):
    return np.array(
        [(b[0].start + b[0].stop - 1) / 2 for b in ndi.find_objects(ndi.label(v)[0])]
    )


A = fig(6)
B = fig(7)
assert A.shape[:2] == (1768, 2079) and B.shape[:2] == (2309, 2079)
print("Figure 4, pixel centers, measured axis, natural and decimal logs")
for xpos, lim, y0, y1, y, kind, pts in [
    (
        237,
        20,
        182,
        728,
        E,
        "mutation",
        [
            ("PIK3CA", 276, 161),
            ("ARID1A", 296, 224),
            ("TP53", 861, 568),
            ("PTEN", 312, 622),
        ],
    ),
    (1125, 3, 148, 729, E, "CNV", [("CCNE1", 1792, 160)]),
    (
        222,
        6,
        990,
        1555,
        S,
        "mutation",
        [
            ("AKT3", 860, 985),
            ("ARID1A", 312, 1084),
            ("EPAS1", 774, 1159),
            ("POLE", 258, 1201),
            ("MLH1", 687, 1201),
            ("BTK", 568, 1239),
        ],
    ),
    (
        1125,
        6,
        990,
        1555,
        S,
        "CNV",
        [
            ("NFE2L2", 1763, 985),
            ("TERC", 1353, 1103),
            ("MCL1", 1293, 1225),
            ("TOP1", 1375, 1236),
        ],
    ),
]:
    ticks = mids(A[y0:y1, xpos].max(1) < 170) + y0
    print("ticks", ticks)
    scale = (ticks[-1] - ticks[0]) / lim

    def level(ycoord):
        return (ticks[-1] - ycoord) / scale

    window = A[y0:y1, 245:886] if xpos < 1000 else A[y0:y1, 1150:1783]
    dash = mids(((window[:, :, 0] - window[:, :, 1]) > 52).sum(axis=1) > 220) + y0
    print("P=.05 guide", level(dash), "targets", -math.log(0.05), -math.log10(0.05))
    for g, xx, yy in pts:
        sign = 1 if docrows[y, kind, g][0] * n[y] > docrows[y, kind, g][1] * 200 else -1
        zone = A[yy - 18 : yy + 19, xx - 11 : xx + 12]
        pix = (zone[:, :, 1] - zone[:, :, 0]) * sign > 52
        center = np.nonzero(pix)[0].mean() + yy - 18
        v = docrows[y, kind, g][2]
        print(
            g,
            round(center, 2),
            round(level(center), 4),
            round(-math.log(v), 4),
            round(-math.log10(v), 4),
        )

print("Figure 3, published fractions vs shares of pixels inside printed pie charts")
# Palette sampled from the legend. Count interior pixel area at three radii.
chart = fig(5)
pal = [
    (1234, 922),
    (1234, 972),
    (1234, 1033),
    (1234, 1096),
    (1234, 1146),
    (1234, 1197),
    (1234, 1258),
    (1234, 1309),
    (1672, 920),
    (1672, 970),
    (1672, 1030),
    (1672, 1089),
    (1672, 1149),
]
labels = ["other", "2", "1", "20", "10", "21", "13", "3", "15", "6", "17", "7", "18"]
colors = np.array([chart[y, x] for x, y in pal])
print("colors", list(zip(labels, colors.tolist())))
for name, col, row in [
    (E, 283, 483),
    (H, 861, 486),
    (I, 1451, 492),
    (C, 279, 1146),
    (S, 861, 1144),
]:
    for r in [97, 120, 135]:
        iy, ix = np.ogrid[-r : r + 1, -r : r + 1]
        pix = chart[row - r : row + r + 1, col - r : col + r + 1][
            iy**2 + ix**2 <= r * r
        ]
        ix0 = ((pix[:, None, :] - colors[None, :, :]) ** 2).sum(2).argmin(1)
        weights = np.bincount(ix0, minlength=len(labels)) / len(ix0)
        print(
            name, r, [(g, round(wt, 5)) for g, wt in zip(labels, weights) if wt > 0.004]
        )
# Move the estimated center three pixels each way and vary the interior area sampled.
est = []
for dy, dx, r in itertools.product([-3, 0, 3], [-3, 0, 3], [97, 120, 135]):
    col, row = 279 + dx, 1146 + dy
    iy, ix = np.ogrid[-r : r + 1, -r : r + 1]
    pix = chart[row - r : row + r + 1, col - r : col + r + 1][iy**2 + ix**2 <= r * r]
    ix0 = ((pix[:, None, :] - colors[None, :, :]) ** 2).sum(2).argmin(1)
    est.append(float((ix0 == labels.index("13")).mean()))
print(
    "CIN green sector changing center +/- 3 and radius",
    min(est),
    max(est),
    "residual with other five labels",
    1 - 0.541 - 0.216 - 0.0766 - 0.0529 - 0.0661,
)
print(
    "Figure 5A. Estimate bars in samples from tick positions, compare public IDs and published counts"
)
barset = blocks(np.ptp(B, axis=2) > 65)
for xloc0, xloc1, series, inc, y0, space in [
    (
        190,
        899,
        trio
        + ["ERBB3", "PTEN", "CDH1", "RHOA", "KMT2B", "PKHD1", "ERBB4", "RNF43", "APC"],
        20,
        227,
        33.12,
    ),
    (
        1230,
        1799,
        [
            "MCL1",
            "ZNF217",
            "ERBB2",
            "GNAS",
            "CD274",
            "TERC",
            "MYC",
            "PTPRD",
            "CCNE1",
            "CDK4",
        ],
        10,
        231,
        39.73,
    ),
]:
    ticks = mids(B[2210, xloc0:xloc1].max(1) < 130) + xloc0
    mul, zero = np.polyfit(np.arange(len(ticks)) * inc, ticks, 1)
    print(
        "axis ticks", ticks, "pixels per point, origin", round(mul, 4), round(zero, 4)
    )
    boxes = [box for box in barset if xloc0 < box[0] < xloc1 and box[-1] > 55]
    print("nonempty bars", len(boxes))
    for ix, (k, g) in enumerate(itertools.product(n, series)):
        yc = y0 + space * ix
        matches = [t for t in boxes if abs((t[2] + t[3] - 1) / 2 - yc) < space * 0.45]
        assert len(matches) <= 1, (ix, matches)
        if matches:
            t = matches[0]
            dx = t[1] - 0.5 - zero
        else:
            dx = 0
        rate = dx / mul
        cols = [k, g, f"{rate:.3f}%", f"{rate * n[k] / 100:.3f}"]
        if inc == 20:
            actual = count(g, k)
            cols.extend(
                [f"IDs={actual}", f"delta_px={dx - actual * 100 / n[k] * mul:.3f}"]
            )
        print(*cols)
print(
    "Zhou et al., later cohort comparison. New pipeline and case definitions are possible."
)
later = word(cites[13] / "1498053.f1.docx")
print("S1", later[0][2:])
for g, y, z1 in later[1][2:13]:
    g = g.rstrip("*")
    target = int(y.split()[0]) + int(z1.split()[0])
    print(
        g,
        "Zhou sum",
        target,
        "Zhang IDs",
        sum(count(g, x) for x in n),
        "Zhang rows",
        sum(events[g, x] for x in n),
    )
print("Later articles, human reading checked separately")
for base in cites:
    doc = ET.parse(base / "article.xml")
    refs = [r for r in doc.findall(".//ref") if "10.1002/cam4.3765" in txt(r).lower()]
    tags = [r.get("id") for r in refs]
    links = [u for u in doc.findall(".//xref") if u.get("rid") in tags]
    print(
        doc.findtext(".//article-meta//contrib/name/surname"),
        doc.findtext(".//article-id[@pub-id-type='doi']"),
        tags,
        "direct xrefs",
        len(links),
    )
    if base == cites[1]:
        para = [
            txt(u)
            for u in doc.findall(".//body//p")
            if any(v.get("rid") in tags for v in u.findall(".//xref"))
        ]
        print(
            "Repeated labels",
            [
                (g, g in " ".join(para))
                for g in [
                    "AKT3",
                    "EPAS1",
                    "MLH1",
                    "BKT",
                    "NFE2L2",
                    "TERC",
                    "MCL1",
                    "TOP1",
                ]
            ],
        )


# Check that the cited paper, PubMed identifier and journal pagination agree.
def references(folder, num_files):
    rec = {
        r.findtext(".//PMID"): r
        for i in range(1, num_files + 1)
        for r in ET.parse(folder / f"reference{i}.xml").findall(".//PubmedArticle")
    }

    def normalize(t):
        return "".join(c for c in t.lower() if c.isalnum())

    ids = []
    for i, r in enumerate(ET.parse(folder / "article.xml").findall(".//ref"), 1):
        no = r.findtext(".//pub-id[@pub-id-type='pmid']")
        if not no:
            continue
        ids.append(no)
        if no not in rec:
            print(i, "missing record", no)
            continue
        src = rec[no]
        p = src.findtext(".//MedlinePgn") or ""
        m = re.fullmatch(r"(\d+)-(\d+)", p)
        a = r.findtext(".//fpage")
        b = r.findtext(".//lpage")
        if m and a and b:
            x, y = m.groups()
            end = x[: max(0, len(x) - len(y))] + y
            if a != x or b != end:
                print("Pagination", i, no, a, b, p)
        d = r.findtext(".//pub-id[@pub-id-type='doi']")
        key = src.findtext(".//ArticleId[@IdType='doi']")
        if d and key and key.lower() != d.lower():
            print("DOI", i, no, d, key)
        if (
            r.find(".//article-title") is not None
            and src.find(".//ArticleTitle") is not None
        ):
            s = normalize(txt(r.find(".//article-title")))
            t = normalize(txt(src.find(".//ArticleTitle")))
            if min(len(s), len(t)) and (s not in t and t not in s):
                print("Title for manual check", i, no, s[:46], t[:46])
    print(
        "References with PMIDs, unique PMIDs, PubMed matches",
        len(ids),
        len(set(ids)),
        sum(no in rec for no in ids),
    )
    return rec


ref = references(root, 1)
for no in ["23243425", "20601685"]:
    print(
        "Check bibliographic locations",
        no,
        ref[no].findtext(".//Volume"),
        ref[no].findtext(".//MedlinePgn"),
    )
# Compare the conference record. This tests the denominators and makes no linkage assumption.
import json

aacr = json.loads((root / "aacr.json").read_text(encoding="utf-8"))["message"][
    "abstract"
]
assert all(str(i) in aacr for i in (1759, 37, 200, 10, 59, 380, 1017))
print(
    "Conference six-category sum",
    37 + 200 + 10 + 59 + 380 + 1017,
    "gap",
    1759 - sum(n.values()),
)
for den in [1759, 1703]:
    print(
        den,
        "exclusive EBV and EBV including dual, H alone, dual, MSI, CIN, GS",
        [round(x / den * 100, 3) for x in [37, 47, 200, 10, 59, 380, 1017]],
    )
print(
    "Rounding interval half-width for the six CIN labels, sum in excess of one",
    2 * 0.0005 + 4 * 0.00005,
    0.541 + 0.216 + 0.0766 + 0.0529 + 0.0661 + 0.0661 - 1,
)
print(
    "Conditional sensitivity. Without any alteration information on the 178 unrepresented samples, exact range."
)
for y in [E, S]:
    print(
        "TP53",
        y,
        [
            (
                count("TP53", x) / n[x],
                (count("TP53", x) + n[x] - len(samples[x])) / n[x],
            )
            for x in (H, y)
        ],
    )
for x, g in ((H, "TP53"), (S, "TP53"), (S, "ARID1A")):
    print(
        "if restricted to represented IDs, sensitivity only",
        x,
        g,
        count(g, x),
        len(samples[x]),
        count(g, x) / len(samples[x]),
    )
print("TP53 among mutation-listed samples")
contrast(93, 150, 11, 45)
contrast(93, 150, 554, 895)
contrast(93, 150, tpOthers, 59 + 376 + 895)
from scipy.stats import binomtest

print(
    "Separate exact binomial 95% intervals for marginal fractions, without multiplicity adjustment"
)
for x, N in [(7, 200), (6, 1017), (93, 200), (11, 47), (554, 1017), (881, 1456)]:
    z = binomtest(x, N).proportion_ci(method="exact")
    print(x, N, round(z.low, 6), round(z.high, 6))
print("Listing disparity. Fractions of samples with any row")
contrast(len(samples[H]), n[H], len(samples[S]), n[S])
contrast(len(samples[H]), n[H], len(samples[E]), n[E])
print(
    "MCL1 rough visual sensitivity. Substitute estimated MSI and CIN counts from Fig 5B and add GS count."
)
for shift in [-1, 0, 1]:
    contrast(29, 200, 7 + 134 + 94 + shift, 1456)
