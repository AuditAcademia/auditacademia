"""Audit published summary tables, patient counts, chart ranges and later citations.
No network, patient-level inputs or study code. See README for interpretation.
"""

import sys
from pathlib import Path
from xml.etree import ElementTree as ET
import pymupdf as fitz

root, *later = map(Path, sys.argv[1:])


def airy(n):
    return fitz.open(root / f"TCA-13-858-s00{n}.pdf")


f1 = airy(1)
f2 = airy(2)
paper = fitz.open(root / "article.pdf")
import numpy as np, math, re, itertools
from scipy.stats import chi2_contingency, fisher_exact, ttest_ind_from_stats, t, norm


def probs(x, y):
    n, m = sum(x), sum(y)
    total = np.add(x, y)

    # All possible first rows with fixed margins, summing over no more probable tables.
    def weight(z):
        return math.prod(math.comb(a, int(b)) for a, b in zip(total, z))

    w = weight(x)
    num = 0
    for zz in itertools.product(*(range(1 + min(n, int(j))) for j in total[:-1])):
        k = n - sum(zz)
        if not 0 <= k <= total[-1]:
            continue
        v = weight(zz + (k,))
        if v <= w:
            num += v
    return np.array(
        [
            num / math.comb(n + m, n),
            *(
                float(chi2_contingency([x, y], correction=q).pvalue)
                for q in (False, True)
            ),
        ]
    )


def tcalc(n, m, data):
    x, s, y, z = data
    return np.array(
        [
            ttest_ind_from_stats(x, s, n, y, z, m, equal_var=q).pvalue
            for q in (True, False)
        ]
    )


def pool(s):
    N = sum(n for n, x, a in s)
    mu = sum(n * x for n, x, a in s) / N
    sd = math.sqrt(sum((n - 1) * a * a + n * (x - mu) ** 2 for n, x, a in s) / (N - 1))
    return np.array([N, mu, sd])


def rem(s0, *subs):
    N, x, sd = s0
    n = N - sum(z[0] for z in subs)
    m = (N * x - sum(z[0] * z[1] for z in subs)) / n
    v = (
        (N - 1) * sd**2
        - sum((k - 1) * z * z + k * (y - x) ** 2 for k, y, z in subs)
        - n * (m - x) ** 2
    ) / (n - 1)
    return n, m, v, math.sqrt(v) if v >= 0 else None


print("Recruitment", sum([1, 13, 2, 3, 3, 1, 2, 1, 3]), 116 - 2 - 29)
print("S2 BMI uses a rank test. The t results on that row are illustrative only.")


def numtab(page):
    rows = [
        r.strip().replace("\uf0b1", "±")
        for r in page.get_text().splitlines()
        if re.match(r"^\d", r.strip())
    ]
    return [[float(w) for w in re.findall(r"\d+(?:\.\d+)?", v)] for v in rows]


s1, s2, s3, s4, s5 = map(numtab, f2)
spec = [
    (s2, 2, [2, 2, 2, 2, 3, 3]),
    (s3, 3, [2, 2, 2, 2, 2, 3, 3]),
    (s4, 4, [2, 2, 2, 2, 2, 3]),
    (s5, 5, [2, 2, 2, 2, 5, 3]),
]
groups = {}
validated = 0
for rows, i, widths in spec:
    n, m = int(rows[0][0]), int(rows[1][0])
    print("S", i, n, m)
    a = 2
    groups[i] = {}
    for j, (name, w) in enumerate(
        zip(
            [
                "Age",
                "sex",
                "BMI",
                "smoking",
                "stage" if i == 5 else "pathology",
                "antibiotics",
                "nodes",
            ],
            widths,
        )
    ):
        v = rows[a : a + 1 + (2 if j in [0, 2] else 2 * w)]
        a += len(v)
        if j in (0, 2):
            p = v[2][0]
            pr = tcalc(n, m, v[0] + v[1])
            groups[i][name] = [(n, *v[0]), (m, *v[1])]
            vals = np.array(
                [
                    tcalc(
                        n,
                        m,
                        np.array(v[0] + v[1])
                        + np.array(signs) * (0.0005 if i == 2 else 0.005),
                    )
                    for signs in itertools.product([-1, 1], repeat=4)
                ]
            )
            lo, hi = vals.min(axis=0), vals.max(axis=0)
            print(
                name, p, "pooled/Welch", pr.round(6), "range", lo.round(5), hi.round(5)
            )
        else:
            p = v[0][0]
            x = [int(x[0]) for x in v[1::2]]
            y = [int(x[0]) for x in v[2::2]]
            assert sum(x) == n and sum(y) == m
            print(
                name,
                p,
                x,
                y,
                "Fisher, Pearson, corrected where df=1",
                probs(x, y).round(6),
            )
            if i >= 3:
                assert round(probs(x, y)[0], 3) == p
                validated += 1
            groups[i][name] = [x, y]
            for c, part in enumerate(v[1:]):
                if (
                    len(part) > 1
                    and abs(part[0] * 100 / [n, m][c % 2] - part[1]) > 0.051
                ):
                    print(
                        "percentage",
                        c // 2,
                        "cell",
                        part,
                        "of",
                        [n, m][c % 2],
                        round(part[0] * 100 / [n, m][c % 2], 3),
                    )
            if name == "antibiotics" or name == "stage":
                print("w/o unknowns", probs(x[:-1], y[:-1]).round(6))
    assert a == len(rows)
print("S3 vs S4 nonmetastatic")
for k in ["Age", "BMI"]:
    print(k, groups[3][k][1], pool(groups[4][k]))
print(s1)
print(
    "Residuals",
    rem((85, *s1[1]), *groups[2]["Age"]),
    rem((85, *s1[4]), *groups[2]["BMI"]),
)

print("S1 counts", s1)
print("Non-M categories in S3, S4")
for v in ["sex", "pathology", "smoking", "antibiotics"]:
    print(v, groups[3][v][1], np.sum(groups[4][v], axis=0))
print(
    "S2 dropping Others, continuity corrected",
    probs(*[s[:2] for s in groups[2]["pathology"]]),
)
print("Fisher matches", validated)
print("S1 minus S2. Others assumed equivalent to unspecified only for this check")
for v, ix in [("sex", 2), ("smoking", 5), ("antibiotics", 7), ("pathology", 10)]:
    tab = groups[2][v]
    a = np.sum(tab, axis=0)
    overall = np.array([int(v0[0]) for v0 in s1[ix : ix + len(a)]])
    if v == "pathology":
        overall = overall[[1, 0, 2]]  # squamous then adenocarcinoma in S2
    b = overall - a
    print(
        v,
        a,
        b,
        "Fisher" if min(b) >= 0 else "cannot be negative",
        probs(b, a)[0] if min(b) >= 0 else "if groups have identical labels",
    )
stages = np.sum(groups[5]["stage"], axis=0)
print(
    "S5 EGFR negative/positive by stage", groups[5]["stage"], "total by stage", stages
)
unk5 = sum(r[2] for r in groups[5]["antibiotics"])
unk2 = sum(r[2] for r in groups[2]["antibiotics"])
print(
    "Unknown antibiotics, S5, minimum staged S5, all staged S2",
    unk5,
    unk5 - stages[-1],
    unk2,
)
print(
    "S5 staged / tested, fraction of 66 vs 65 with EGFR result",
    sum(stages[:-1]),
    44 / 66,
    44 / 65,
)
print("S5 female count bounds in never smokers from margins")


def female(n, w, never):
    return range(max(0, w + never - n), min(w, never) + 1)


fm = [
    female(n, s[1], v[1])
    for n, s, v in zip((23, 21), groups[5]["sex"], groups[5]["smoking"])
]
possf = [b / 19 - a / 14 for a, b in itertools.product(*fm)]
print(
    "negative range, positive range, min and max share difference",
    [(min(z), max(z)) for z in fm],
    min(possf),
    max(possf),
)
print(
    "All 44 raw sex comparison",
    probs([17, 4], [11, 12])[0],
    "smoking",
    probs([19, 2], [14, 9])[0],
)
print(
    "S1 under ordinary nearest rounding of age in years, S2 age check with integer ages."
)
for n, x, y in [(85, 59.21, 2), (22, 62.818, 3), (51, 60.235, 3)]:
    print(
        n,
        x,
        [
            k
            for k in range(round(n * x) - 2, round(n * x) + 3)
            if abs(k / n - x) < 0.5 * 10 ** (-y)
        ],
    )

from PIL import Image
import numpy as np, io, math
from scipy import ndimage as nd


def raster(file, page, ix=0):
    return np.array(
        Image.open(
            io.BytesIO(file.extract_image(file[page - 1].get_images()[ix][0])["image"])
        ).convert("RGB")
    ).astype(float)


def components(mask, area=20):
    labels, n = nd.label(mask, structure=np.ones((3, 3), int))
    size = np.bincount(labels.ravel())
    boxes = nd.find_objects(labels)
    return sorted(
        [
            (
                round((x.stop + x.start - 1) / 2, 1),
                round((y.stop + y.start - 1) / 2, 1),
                max(x.stop - x.start, y.stop - y.start) / 2,
                int(size[t]),
            )
            for t, (y, x) in enumerate(boxes, 1)
            if size[t] >= area
        ],
        key=lambda r: r[1],
    )


main = raster(paper, 6)
s8a = raster(f1, 7)
s6a = raster(f1, 5)
s3b = raster(f1, 3, 1)
s4a = raster(f1, 3)
# Coordinates in original rasters, calibrated from labeled ticks. Values of the black
# diamonds agree with averages in Figure 3 within a few units, but are not relied
# on for the basic range comparison. Whisker centers corroborate maximum dots.
specs = [
    ("Fig3", main, [(119, 261), (262, 405)], 20, 570, (58, 300, 551, 100)),
    ("S3", s3b, [(516, 566), (566, 616)], 74, 270, (87.5, 250, 266.5, 100)),
    ("S4", s4a, [(198, 262), (262, 327)], 32, 289, (27, 400, 216, 200)),
    ("S6", s6a, [(65, 172), (172, 280)], 35, 454, (31.5, 400, 440.5, 150)),
    ("S8", s8a, [(70, 169), (169, 275)], 20, 414, (145.5, 300, 297.5, 200)),
]


def observe(z, threshold):
    name, im, ranges, top, bottom, (t1, v1, t2, v2) = z

    def scale(y):
        return v1 + (v2 - v1) * (y - t1) / (t2 - t1)

    row = []
    for x1, x2 in ranges:
        sub = im[top:bottom, x1:x2]
        mask = np.ptp(sub, axis=2) > threshold
        high = np.flatnonzero(mask.sum(axis=1) >= 3)[0] + top
        dark = components(sub.max(axis=2) < 80, 6)
        # Omit the black asterisk and bracket in Figure 3.
        d = [r[1] + top for r in dark if name != "Fig3" or r[1] + top > 140]
        row.append([high, round(scale(high), 2), *[round(scale(y), 2) for y in d]])
    return row


for z in specs:
    print(z[0], "first color row, top-edge reading, diamond. Left and right.")
    for th in [27, 34, 42] if z[0] == "S3" else [52, 75, 95]:
        print(th, observe(z, th))


def peaks(im, box, k, w):
    x, y, X, Y = box
    m = im[y:Y, x:X, :]
    d = nd.distance_transform_edt(np.pad(np.ptp(m, axis=2) > k, 1))[1:-1, 1:-1]
    raw = (d == nd.maximum_filter(d, size=5)) & (d >= w)
    return [
        (round(z + x, 2), round(t + y, 2), round(float(d[round(t), round(z)]), 1))
        for z, t, r, s in components(raw, 1)
    ]


print(
    "Fig 3a colored pixels at or above the 300 tick",
    int((np.ptp(main[18:59, 102:405], axis=2) > 60).sum()),
)
print(
    "S8a local colored centers above 300. The symbol radius is approximately four pixels."
)
for k in [90, 110, 125]:
    for side, box in [
        ("negative", (87, 60, 152, 145)),
        ("positive", (183, 57, 248, 145)),
    ]:
        centers = peaks(s8a, box, k, 2.45)
        print(
            k,
            side,
            len(centers),
            [(x, y, round(300 + (145.5 - y) / 1.52, 1)) for x, y, _ in centers],
        )
print("S8a upper edge of positive box near 137 px. Value", 300 + (145.5 - 137.5) / 1.52)
print("Maximum possible unknown-stage positives", groups[5]["stage"][1][-1])
print(
    "S3 pooled diamond check. 40 stage IV plus 11 stage III. Fig 3 AS reported 198.752398"
)
print((187.57 * 40 + 185.89 * 11) / 51)
print(
    "S6 pooled diamond check. 16 node-negative and 12 positive. S4 Non-M diamond about 273.5"
)
print((299.76 * 16 + 253.0 * 12) / 28)

from itertools import combinations

net = raster(paper, 7, 1)


def nodelist(th=20):
    bl = components(np.ptp(net, axis=2) > th, 70)
    return [
        [
            a
            for a in bl
            if int(a[0] > 1000) == s
            and (a[1] < 695 or a[0] < 840 or 1000 < a[0] < 1680)
        ]
        for s in range(2)
    ]


def nscore(ns, width=1, ink=16, quiet=False):
    im = net.mean(axis=2)
    mask = im < 255 - ink
    if quiet:
        mask &= (np.ptp(net, axis=2) < 15) & (im > 136)
    mask = nd.maximum_filter(mask, size=2 * width + 1)
    result = []
    for i, j in combinations(range(len(ns)), 2):
        a, b = ns[i], ns[j]
        u, v = np.array(a[:2]), np.array(b[:2])
        d = np.linalg.norm(v - u)
        n = max(1, round(d - a[2] - b[2] - 12))
        ar = u[:, None] + (v - u)[:, None] * np.linspace(a[2] + 6, d - b[2] - 6, n) / d
        x, y = np.rint(ar).astype(int)
        result.append((round(float(np.mean(mask[y, x])), 4), i, j))
    return sorted(result, reverse=True)


# Names read in ascending order of centroid y in the PDF. Skip legends using nodelist rectangles.
labels = [
    "Fusobacterium Parvimonas Leptotrichia Prevotella Campylobacter Porphyromonas Selenomonas Tannerella Veillonella Neisseria Aggregatibacter TG5 Eikenella Peptostreptococcus Megasphaera Filifactor Treponema Kingella Catonella Abiotrophia Actinomyces Haemophilus Capnocytophaga Oribacterium Dialister Moryella Atopobium Granulicatella Rothia Shuttleworthia Corynebacterium Scardovia Desulfobulbus".split(),
    "Porphyromonas Prevotella Peptostreptococcus Streptococcus Haemophilus Rothia Granulicatella Atopobium Leptotrichia Neisseria Capnocytophaga Veillonella Megasphaera Treponema Bulleidia Selenomonas Actinomyces Mycoplasma Oribacterium".split(),
]
for threshold in (10, 16, 20):
    print(
        "Figure 5 displayed taxa at threshold",
        threshold,
        [len(a) for a in nodelist(threshold)],
    )
for panel, (ns, genes, pub) in enumerate(zip(nodelist(), labels, [78, 44])):
    print(
        "Panel",
        panel,
        "taxa and pixel centers",
        [(gene, c[0], c[1]) for gene, c in zip(genes, ns)],
    )
    assert len(ns) == len(genes)
    for width, ink, quiet in [
        (0, 18, False),
        (1, 11, False),
        (1, 18, False),
        (1, 25, False),
        (1, 12, True),
        (1, 22, True),
    ]:
        edges = nscore(ns, width, ink, quiet)
        print(
            "Count at 85/90/95 percent coverage",
            width,
            ink,
            quiet,
            *[sum(q >= t for q, a, b in edges) for t in (0.85, 0.90, 0.95)],
        )
        pairs = {frozenset((genes[a], genes[b])): q for q, a, b in edges}
        print(
            "Actinomyces coverage, Granulicatella Veillonella Prevotella Streptococcus, controls Rothia Atopobium",
            *[
                pairs.get(frozenset(("Actinomyces", name)), "node absent")
                for name in (
                    "Granulicatella",
                    "Veillonella",
                    "Prevotella",
                    "Streptococcus",
                    "Rothia",
                    "Atopobium",
                )
            ],
        )
    edges = nscore(ns, 1, 18)
    hits = sorted([(x, y) for q, x, y in edges if q >= 0.95])
    print("High-coverage center lines, zero-based", hits)
    for total in (pub, len(hits)):
        print(
            "Links, possible, mean degree and density",
            total,
            math.comb(len(ns), 2),
            2 * total / len(ns),
            total / math.comb(len(ns), 2),
        )


def adjust(p):
    q = np.array(p, dtype=float)
    order = q.argsort()
    holm = np.minimum(1, np.maximum.accumulate(q[order] * np.arange(len(q), 0, -1)))
    return holm[np.argsort(order)]


# Printed Chao1/Simpson/Shannon/Bray-Curtis tests. S3 prose lists Shannon first.
diversities = np.array(
    [
        [0.038, 0.705, 0.815, 0.045],
        [0.783, 0.261, 0.519, 0.905],
        [0.6192, 0.1668, 0.2193, 0.197],
        [0.0593, 1.0, 0.9818, 0.091],
        [0.1054, 0.1532, 0.082, 0.212],
    ]
)
print("Diversity matrix", diversities)
print(
    "Holm within 3 alpha measures, within four endpoints and across 20",
    adjust(diversities[0, :3]),
    adjust(diversities[0]),
    adjust(diversities.ravel()).reshape(-1, 4),
)


def rankp(n, m, u):
    return float(
        2
        * norm.sf(
            max(0, abs(u - n * m / 2) - 0.5) / math.sqrt(n * m * (n + m + 1) / 12)
        )
    )


def exactu(n, m, u):
    # Integer counts for rank allocations with no ties. Recurrence for a new largest rank.
    q = [[1] for k in range(n + 1)]
    for b in range(1, m + 1):
        for a in range(1, n + 1):
            r = q[a] + [0] * a
            for k, x in enumerate(q[a - 1]):
                r[k + b] += x
            q[a] = r
    assert sum(q[n]) == math.comb(n + m, n)
    return min(1, 2 * sum(q[n][: min(u, n * m - u) + 1]) / sum(q[n]))


candidates = [a for a in range(562, 1123) if round(rankp(22, 51, a), 3) == 0.038]
print("No ties and continuity correction only, early higher, U candidates", candidates)
for u in candidates:
    for n, m, v, label in [
        (22, 51, u, "full"),
        (21, 51, u - 51, "remove early maximum"),
        (
            21,
            51,
            u - 2,
            "remove one early value beating only two advanced observations",
        ),
        (22, 50, u - 22, "remove advanced minimum"),
        (22, 50, u - 1, "remove advanced maximum if one early observation beats it"),
    ]:
        print(label, n, m, v, rankp(n, m, v), exactu(n, m, v))
print(
    "Summary moment check for Chao1. Different test of means",
    tcalc(22, 51, [221.529, 42.976, 198.752398, 42.20770]),
)
for rho, n, p in [(0.547, 73, 0.0001), (0.5779, 43, 0.017), (0.468, 28, 0.012)]:

    def spp(i, v):
        return float(2 * t.sf(abs(v) * math.sqrt((i - 2) / (1 - v * v)), i - 2))

    nearby = min(range(4, n + 1), key=lambda i: abs(spp(i, rho) - p))
    print("Spearman ordinary two-sided approximation", rho, n, spp(n, rho))
    if n == 43:
        print(
            "Case counts compatible to three decimal places",
            [(i, spp(i, rho)) for i in range(4, 44) if round(spp(i, rho), 3) == p],
        )
        print(
            "16,17",
            spp(16, rho),
            spp(17, rho),
            "p .017 would imply rho under full n",
            math.sqrt(t.isf(0.017 / 2, 41) ** 2 / (41 + t.isf(0.017 / 2, 41) ** 2)),
        )
# The testing universe is unknown. This restriction to the published rows is diagnostic.
paths = [
    (
        "4D",
        [
            0.000705,
            0.00159,
            0.00159,
            0.003,
            0.00422,
            0.00552,
            0.010,
            0.011,
            0.014,
            0.014,
            0.016,
            0.016,
            0.016,
            0.018,
            0.018,
            0.020,
            0.022,
            0.023,
            0.023,
            0.027,
            0.029,
            0.029,
            0.034,
            0.035,
            0.039,
            0.040,
            0.047,
            0.047,
            0.048,
        ],
    ),
    (
        "S5D",
        [
            0.00221,
            0.00251,
            0.00398,
            0.00580,
            0.00915,
            0.012,
            0.012,
            0.016,
            0.019,
            0.020,
            0.021,
            0.021,
            0.022,
            0.027,
            0.027,
            0.027,
            0.028,
            0.029,
            0.029,
            0.032,
            0.033,
            0.033,
            0.034,
            0.036,
            0.038,
            0.040,
            0.042,
            0.042,
            0.044,
            0.049,
            0.049,
        ],
    ),
    (
        "S7D labeled corrected",
        [
            0.00821,
            0.014,
            0.014,
            0.016,
            0.018,
            0.018,
            0.018,
            0.019,
            0.019,
            0.019,
            0.020,
            0.021,
            0.022,
            0.029,
            0.031,
            0.032,
            0.033,
            0.035,
            0.039,
            0.040,
            0.041,
            0.041,
            0.042,
        ],
    ),
    (
        "6E",
        [
            0.015,
            0.016,
            0.017,
            0.019,
            0.026,
            0.029,
            0.030,
            0.030,
            0.030,
            0.034,
            0.036,
            0.040,
            0.042,
            0.046,
            0.046,
            0.047,
            0.047,
            0.047,
            0.047,
            0.048,
        ],
    ),
]
for z, pv in paths:
    print(z, len(pv), min(pv), max(pv))
    if "corrected" not in z:
        print(
            "Hypothetical Holm with displayed rows as the only tests",
            np.round(adjust(pv), 5),
        )

for im, xx, (name, ps) in zip(
    [raster(paper, 7), raster(f1, 4, 3), raster(f1, 6, 4), raster(paper, 8)],
    [1680, 540, 575, 1720],
    paths,
):
    for th in [34, 70]:
        dots = [
            a for a in components(abs(im[:, :, 0] - im[:, :, 1]) > th, 5) if a[0] > xx
        ]
        red = sum(
            im[round(y), round(x), 0] > im[round(y), round(x), 1] for x, y, _, _ in dots
        )
        print(
            "Pathway plot",
            name,
            th,
            "rows",
            len(dots),
            "red green",
            red,
            len(dots) - red,
        )
        assert len(dots) == len(ps)
print(
    "Spearman df 41 restricted to full n. Missing pairs, a different test, ties or multiple comparisons need original output."
)


def txt(e):
    return " ".join("".join(e.itertext()).split())


# Check that the cited paper, PubMed identifier and journal pagination agree.
def references(folder, num_files):
    rec = {
        r.findtext(".//PMID"): r
        for i in range(1, num_files + 1)
        for r in ET.parse(folder / f"reference{i}.xml").findall(".//PubmedArticle")
    }

    def normalize(t):
        return "".join(c for c in t.lower().replace("γδ", "gammadelta") if c.isalnum())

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
            if a != x or b not in (y, end) and x[: max(0, len(x) - len(b))] + b != end:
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


refs = references(root, 1)
row = refs["25024367"]
print(
    "Reference 64, PubMed abstract mentions EGFR, DNA damage, reactive oxygen",
    *[
        w.lower() in txt(row.find(".//Abstract")).lower()
        for w in ("EGFR", "DNA damage", "reactive oxygen")
    ],
)


def normtext(s):
    return re.sub(
        r"\s+", " ", re.sub(r"(?<=[a-z])-\s*\n\s*(?=[a-z])", "", s.replace("‐", "-"))
    )


def context(filename, pg):
    f = fitz.open(filename)
    return normtext(f[pg - 1].get_text()).lower()


x = ET.parse(root / "article.xml")
abst = txt(x.find(".//abstract"))
for node in [
    abst,
    *[txt(p) for p in x.findall(".//body//p") if "NAD salvage" in txt(p)],
]:
    print(
        "Genus named in sentence with NAD salvage",
        [
            (w, w in s)
            for s in re.split(r"\. ", node)
            if "NAD salvage" in s
            for w in ("Granulicatella", "Actinomyces")
        ],
    )
print(
    "Paper pages 1, 4, 5 and 8",
    *[
        w in context(root / "article.pdf", pg)
        for w, pg in [
            ("granulicatella", 1),
            ("0.547", 4),
            ("exclusive in as", 5),
            ("0.212", 8),
        ]
    ],
)
print(
    "Search citations in selected later PubMed Central articles. True if linked paragraph or table mentions feature. Manual citation reading still required."
)
for i, folder in enumerate(later):
    doc = ET.parse(folder / "article.xml")
    pmid = doc.findtext(".//article-id[@pub-id-type='pmid']")
    pat = (
        r"35142041|1759-7714.14340|The airway microbiota of non"
        if i < 23
        else r"39171127|pccm.2023.08.003|Exploring the microbiome: Uncovering"
    )
    ids = [a.get("id") for a in doc.findall(".//ref") if re.search(pat, txt(a), re.I)]
    ss = [
        txt(p)
        for p in doc.findall(".//body//p") + doc.findall(".//body//tr")
        if any(
            ref in a.get("rid", "").split() for a in p.findall(".//xref") for ref in ids
        )
    ]
    print(
        "Huang" if i < 23 else "Yi",
        pmid,
        ids,
        len(ss),
        *[
            any(w.lower() in p.lower() for p in ss)
            for w in ("Actinomyces", "Granulicatella", "NAD salvage", "EGFR")
        ],
    )
    if pmid in ("39171127", "39263011", "36555915", "42352482"):
        if pmid == "39171127":
            print(
                "Yi p3",
                *[
                    t0 in context(folder / "article.pdf", 3)
                    for t0 in (
                        "exclusive to patients with early",
                        "veillonella",
                        "actinomyces",
                    )
                ],
            )
        elif pmid == "39263011":
            print(
                "Guardamagna table p7",
                *[
                    t0 in context(folder / "article.pdf", 7)
                    for t0 in ("differences in beta", "activated metabolic")
                ],
            )
        elif pmid == "36555915":
            print(
                "Huang review p6",
                *[
                    t0 in context(folder / "article.pdf", 6)
                    for t0 in ("decreased α", "β-diversity at advanced")
                ],
            )
        else:
            print("Ali later description", any("salivary Parvimonas" in s for s in ss))
