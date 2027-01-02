"""Recount Li et al. (BMC Microbiology 2026). Read public files locally."""

import sys, collections, datetime, re, math, itertools as it, json
from pathlib import Path
from io import BytesIO
import fitz
import numpy as np
from bs4 import BeautifulSoup
from scipy import stats as st
from PIL import Image

folder = Path(sys.argv[1])
pd = fitz.open(folder / "article.pdf")
article = BeautifulSoup((folder / "article.xml").read_bytes(), "xml")
t1, t2, t3, t4, t5, t6 = [
    [[v.get_text(" ", strip=True) for v in r.select("th,td")] for r in t.select("tr")]
    for t in article.select("table-wrap")
]


def fig(n):
    pg = pd[[3, 4, 6, 9][n - 1] - 1]
    im = pg.get_images()[0]
    return np.asarray(
        Image.open(BytesIO(pd.extract_image(im[0])["image"])).convert("RGB")
    ).astype(int)


def num(x):
    return int(x.split("(")[0]) if x.strip() else 0


def pc(x):
    return float(x.split("(")[1].split("%")[0].split(")")[0])


def fp(x):
    return float(re.sub(r"\s+", "", x).replace("×10−", "e-"))


def f(*z):
    return " ".join("%.7g" % k for k in z)


def binary(a, m, b, n):
    return np.array([[a, m - a], [b, n - b]])


def tests(a, m, b, n):
    t = binary(a, m, b, n)
    return np.array(
        [
            st.chi2_contingency(t, correction=False).pvalue,
            st.chi2_contingency(t).pvalue,
            st.fisher_exact(t).pvalue,
        ]
    )


def logci(r, se):
    return np.array(
        [
            r,
            r * math.exp(-1.95996398 * se),
            r * math.exp(1.95996398 * se),
            2 * st.norm.sf(abs(math.log(r) / se)),
        ]
    )


def ratios(a, m, b, n):
    return logci(a / m / (b / n), math.sqrt(1 / a + 1 / b - 1 / m - 1 / n)), logci(
        a * (n - b) / (m - a) / b, math.sqrt(sum(1 / v for v in [a, m - a, b, n - b]))
    )


def bh(ps):
    return st.false_discovery_control(ps, method="bh")


def holm(ps):
    o = np.argsort(ps)
    p = np.array(ps)[o]
    h = np.maximum.accumulate(p * np.arange(len(p), 0, -1))
    return np.minimum(1, h[np.argsort(o)])


def matches(p, q):
    return [s for s, v in zip(("Pearson", "Yates", "Fisher"), p) if round(v, 3) == q]


def check_exclusive(page):
    s = re.sub(r"\s+", " ", page).lower()
    return (
        re.search(
            r"candida albicans and pseudomonas aeruginosa.{1,35}exclusively in cases.{1,30}egfr mutations",
            s,
        )
        is not None
    )


print(
    "Exclusive occurrence in EGFR-mutant cases, publisher PDF, PMC abstract, citation on page 14"
)
later = fitz.open(folder / "acr.pdf")
assert (
    check_exclusive(later[13].get_text())
    and check_exclusive(pd[0].get_text())
    and check_exclusive(article.select_one("abstract").get_text(" ", strip=True))
)
print(
    check_exclusive(pd[0].get_text()),
    check_exclusive(article.select_one("abstract").get_text(" ", strip=True)),
    check_exclusive(later[13].get_text()),
)
for i, p in enumerate(later, 1):
    s = re.sub(r"\s+", " ", p.get_text())
    for pat in (
        r"Li et al\. \[52\]",
        r"chromosome 11 \[52\]",
        r"exclusively in cases.{1,26}EGFR mutations \[52\]",
        r"microbiome and EGFR in human lung cancer",
        r"52\] Li T, Ye Z",
    ):
        if re.search(pat, s, re.I):
            print("Zhao PDF page", i, pat)
print(
    "Group tests are two-sided. Three tests throughout are Pearson, Yates-corrected, Fisher exact."
)
print(
    "Table 6. Raw order is wild type vs mutation for both genes, high vs low for burden."
)
rows = []
for i in range(2, 17, 3):
    for j, name in zip((1, 4, 7), ("EGFR", "TP53", "TMB")):
        a, b = map(num, t6[i + 2][j : j + 2])
        m, n = a + num(t6[i + 1][j]), b + num(t6[i + 1][j + 1])
        vals = (a, m, b, n)
        orig = fp(t6[i + 1][j + 2])
        for idx, x, total in ((j, a, m), (j + 1, b, n)):
            assert (
                abs(pc(t6[i + 2][idx]) - 100 * x / total) < 0.05001
                and abs(pc(t6[i + 1][idx]) - 100 * (total - x) / total) < 0.05001
            )
        rows.append((t6[i][0], name, vals, orig, tests(*vals)))
published = [x[3] for x in rows]
exact = [x[4][2] for x in rows]
print(
    "Organism marker positive/N positive/N printed P, recomputed P values, match, printed BH, Fisher BH, Fisher Holm, RR and 95% log interval where defined"
)
for (s, k, c, p, x), b, q, h in zip(rows, bh(published), bh(exact), holm(exact)):
    print(
        s,
        k,
        *c,
        p,
        f(*x),
        "/".join(matches(x, p)),
        f(b, q, h),
        f(*ratios(*c)[0][:3]) if c[0] * c[2] else "zero",
    )
for ii in (0, 9):
    s, k, (a, m, b, n), p, x = rows[ii]
    print(
        s,
        "wild type percent, mutant percent, difference pp",
        f(a / m * 100, b / n * 100, (a / m - b / n) * 100),
    )
    print(
        "Additional positive mutants needed to reach WT rate with 191 fixed",
        math.ceil(a * n / m) - b,
    )
    print(
        "If up to 13 additional people missing from 421, all positive mutant, rates WT, mutant",
        f(a / m, (b + 13) / (n + 13)),
    )
print(
    "Number of unique WT positives for either organism, intersection unknown",
    max(rows[0][2][0], rows[9][2][0]),
    min(sum(rows[i][2][0] for i in (0, 9)), 217),
)
print(
    "Sensitivity to TP53 denominator. Reclassify one wild type to mutated, leave microbe unchanged."
)
for delta in (0, 1):
    z = rows[4][2]
    c = (z[0] - delta, z[1] - 1, z[2] + delta, z[3] + 1)
    print("Klebsiella", c, f(*tests(*c)))

print("Figure 1. Patient flow and genomic selection")
print(
    798 - sum([52, 4, 15, 3]),
    "NGS exclusions",
    112 - 105,
    "assayed if independent",
    105 + 316,
    "proportion",
    f(105 / 724, (105 + 316) / 724),
)
print(
    "Figure 2. Pie slice totals transcribed from both pies, preserving separate denominators"
)
main = [136, 59, 44, 33, 24, 19, 13, 11, 11, 11, 138]
other = [5, 5, 5, 5, 6, 6, 7, 9, 10, 80]
assert sum(other) == main[-1] and sum(main) == 499
print(sum(main), sum(other), f(*(100 * c / sum(main) for c in main + other)))
print(
    "Figure 2. Labels over all detections vs per 297 positives or 724 patients, conditional on at most one per species per person"
)
for v in main[:10]:
    print(v, f(v / 499, v / 297, v / 724))
print("Table 1. complete margins and Pearson tests")
groups = []
for i, j in (
    (2, 5),
    (5, 8),
    (8, 11),
    (11, 14),
    (14, 18),
    (18, 21),
    (21, 25),
    (25, 29),
    (29, 34),
):
    z = t1[i + 1 : j]
    m = [num(r[1]) for r in z]
    a = [num(r[2]) for r in z]
    assert (sum(a), sum(m)) == (297, 724)
    diff = max(abs(pc(r[2]) - 100 * x / y) for r, x, y in zip(z, a, m))
    test = st.chi2_contingency(np.array([a, np.subtract(m, a)]), correction=False)
    orig = fp(z[0][-1])
    groups.append(test.pvalue)
    print(
        t1[i][0],
        a,
        m,
        "printed, Pearson, largest rate gap pp",
        f(orig, test.pvalue, diff),
    )
print("Table 1 BH", f(*bh(groups)))
print(
    "Stage I vs II-IV RR and 95% interval, P",
    f(*ratios(112, 339, 297 - 112, 724 - 339)[0]),
)
qs = [fp(row[-1]) for row in t2[1:]]
print(
    "Table 2. Printed P, BH, Holm within eight biomarkers. Medians do not identify test results."
)
for row, x, b, h in zip(t2[1:], qs, bh(qs), holm(qs)):
    print(row[0], f(x, b, h))
print("Table 4. OR, bounds and reported P vs SE and reconstructed Wald P")
for row in t4[2::2]:
    o, l, u = map(float, re.findall(r"\d+\.\d+", row[2]))
    se = math.log(u / l) / (2 * 1.95996398)
    print(row[1], f(o, l, u, fp(row[3]), se, logci(o, se)[3]))

print(
    "Age median diagnostic. Positions 362 and 363 both exceed 60 if n=724 and 359 are at most 60."
)
print("Above 60", num(t1[3][1]), "half", 724 // 2, "excess", num(t1[3][1]) - 724 // 2)

print("Table 3. Assess 25 gene rows independently. Infection positive first.")
gp = []
for row in t3[2:]:
    a, b = num(row[1]), num(row[2])
    assert (
        abs(pc(row[1]) - 100 * a / 45) < 0.0051
        and abs(pc(row[2]) - 100 * b / 60) < 0.0051
    )
    gp.append((row[0], a, b, fp(row[3])))
ps = [h[3] for h in gp]
fe = [tests(a, 45, b, 60)[2] for gene, a, b, p in gp]
print(
    "Gene events+,events-, printed P, tests at 45/60, tests at 46/60, BH printed, BH exact"
)
for (gene, a, b, p), q, e in zip(gp, bh(ps), bh(fe)):
    print(gene, a, b, p, f(*tests(a, 45, b, 60)), f(*tests(a, 46, b, 60)), f(q, e))
# Every integer pair within the enrolled population. No gene-specific tuning.
m, n = np.indices((724, 724)) + 1
keep = (m >= 32) & (n >= 34) & (m + n <= 724)
m, n = m[keep], n[keep]
score = np.zeros_like(m)
scoreall = np.zeros_like(m)
for gene, a, b, p in gp:
    v = (
        (m + n)
        * (np.maximum(0, abs(a * n - b * m) - 0.5 * (m + n))) ** 2
        / (m.astype(float) * n * (a + b) * (m + n - a - b))
    )
    hit = np.round(st.chi2.sf(v, 1), 3) == p
    scoreall += hit
    if gene not in ("TP53", "EGFR"):
        score += hit
for k, u in (("All 25", scoreall), ("23 excluding TP53 and EGFR", score)):
    print(
        k,
        "Yates matches at 45/60",
        int(u[(m == 45) & (n == 60)][0]),
        "at 46/60",
        int(u[(m == 46) & (n == 60)][0]),
        "best",
        u.max(),
        "pairs",
        list(zip(m[u == u.max()].tolist(), n[u == u.max()].tolist()))[:25],
    )
    print("best subject to total 105", u[m + n == 105].max())
print("Total pairs evaluated", len(m))
print("Checks mixing Pearson for TP53 and Yates for genes after EGFR")
for m, n in ((45, 60), (46, 60)):
    print(
        m,
        n,
        sum(bool(matches(tests(a, m, b, n), p)) for g, a, b, p in gp),
        "any of three tests",
    )
    print("Continuity correction at EGFR", f(*tests(16, m, 34, n)))
print(
    "Stage 2. Exhaust denominators summing to 316, 32.2 and 44.7 percent by ordinary rounding"
)
possible = []
for m in range(1, 316):
    n = 316 - m
    for a in range(m + 1):
        # Half-up rounding at one decimal for percentages.
        if not 643 * m <= 2000 * a < 645 * m:
            continue
        for b in range(n + 1):
            if 893 * n <= 2000 * b < 895 * n:
                possible.append((a, m, b, n))
oi, lo, hi = map(float, re.findall(r"\d+\.\d+", t4[-1][2]))
semax = math.log((hi + 0.0005) / (lo - 0.0005)) / (2 * 1.95996398)
print("Largest log SE from rounding both Wald interval limits", f(semax))
for a, m, b, n in possible:
    # Intercept and binary predictor scores fix fitted success totals in both groups.
    # The sum of p(1-p) in each group cannot exceed successes * failures / size.
    se = math.sqrt(1 / a + 1 / (m - a) + 1 / b + 1 / (n - b))
    print(
        a,
        m,
        b,
        n,
        "three P",
        f(*tests(a, m, b, n)),
        "stage 2 mutations",
        a + b,
        "plus stage 1",
        a + b + 50,
        "ordinary adjusted SE lower bound",
        f(se),
    )
print(
    "Max EGFR mutation count under same definitions and people",
    50 + max(a + b for a, m, b, n in possible),
    "vs Table 6",
    191,
    "and treatment response",
    186,
)
print(
    "Pairs reproducing P=.023 by at least one of the three tests",
    [z for z in possible if matches(tests(*z), 0.023)],
)
print(
    "Table 4 weaker lower bound for any 316 with the reported margins on total EGFR positives"
)
print(f(*(math.sqrt(4 / (a + b) + 4 / (316 - a - b)) for a, m, b, n in possible)))
print(
    "Concordance of both stages by fixed-effect log odds. Conditional on distinct people and comparable endpoints."
)
for a, m, b, n in possible:
    logors = []
    w = []
    for i, r, j, s in [(16, 45, 34, 60), (a, m, b, n)]:
        logors.append(math.log((j / (s - j)) / (i / (r - i))))
        w.append(1 / (1 / i + 1 / (r - i) + 1 / j + 1 / (s - j)))
    ratio = math.exp(np.average(logors, weights=w))
    print(
        (a, m, b, n),
        "OR for sputum negative vs positive, CI, P",
        f(*logci(ratio, 1 / math.sqrt(sum(w)))),
    )

print(
    "Table 5. Per-chromosome gene multiplicities and event counts. Without then with."
)
counts = []
for line in t5[2:]:
    a, b = num(line[2]), num(line[5])
    p = fp(line[-1])
    counts.append((line[0], a, b, p))
    assert all(
        sum(map(int, re.findall(r"\((\d+)\)", s))) == v
        for s, v in ((line[1], a), (line[4], b))
    )
print(
    "Sum over visible rows",
    sum(a for _, a, b, p in counts),
    sum(b for _, a, b, p in counts),
)
print(
    "Location, without events, with events, printed percentages, percentages on 28/53, printed P, tests on 28/53, Yates on 26/54, printed BH"
)
for (chrom, a, b, p), line, q in zip(counts, t5[2:], bh([x[-1] for x in counts])):
    print(
        chrom,
        a,
        b,
        line[3],
        line[6],
        f(a * 100 / 28, b * 100 / 53),
        p,
        f(*tests(a, 28, b, 53), tests(a, 26, b, 54)[1], q),
    )
print(
    "Chromosome 7 rates compatible with denominators 27 and 53",
    f(200 / 27, 400 / 53, *tests(2, 27, 4, 53)),
)
print("Chromosome 8 rates from 6/27 and 5/53", f(600 / 27, 500 / 53))
for pos in (45, 46):
    print("Any amplification", 17, pos, 11, 60, f(*tests(17, pos, 11, 60)))
    print("Chr11 patient-positive", 3, pos, 0, 60, f(*tests(3, pos, 0, 60)))
    print("Chr9 affected people range 2-5 by gene counts, if JAK2(2) is two people")
    for v in range(2, 6):
        print(v, 60, 0, pos, f(*tests(v, 60, 0, pos)))
print(
    "Conditional on at least one amplification, chr11 carrier tests",
    f(*tests(3, 17, 0, 11)),
)
print(
    "TMB high in 24/105. All integer allocations consistent with 37% vs 11.9% by nearest displayed digits."
)
for m in range(1, 105):
    for a in range(max(0, 24 - (105 - m)), min(24, m) + 1):
        if 365 * m <= 1000 * a < 375 * m and 237 * (105 - m) <= 2000 * (
            24 - a
        ) < 239 * (105 - m):
            q = a, m, 24 - a, 105 - m
            print(q, f(*tests(*q)))
print("Pooled objective response to EGFR inhibitors")
rr, od = ratios(41, 57, 111, 129)
rrf, odf = ratios(16, 57, 18, 129)
print(
    "Rate difference pp",
    f(100 * (41 / 57 - 111 / 129)),
    "tests",
    f(*tests(41, 57, 111, 129)),
)
for title, values in zip(
    ("response RR", "response OR", "nonresponse RR", "nonresponse OR"),
    (rr, od, rrf, odf),
):
    print(title, "estimate, 95% bounds, Wald P", f(*values))
print(
    "If responses are nested within the two Figure 4 treatment groups, bounds on percentages positive vs negative"
)
print(f(100 * 41 / 90, 100 * (41 + 33) / 90, 100 * 111 / 136, 100 * (111 + 7) / 136))

print("Figure 3. Verify grid sizes from the vertical lines and read the native pixels.")
pic = fig(3)
assert pic.shape[:2] == (2185, 1985)
panels = [
    (
        "without",
        361,
        1626,
        236,
        984,
        57,
        16,
        189,
        165.2,
        "EGFR TP53 LRP1B KRAS STK11 APC RBM10 PIK3CA NOTCH4 CDKN2A SETD2 PTPRD NOTCH3 MYC KEAP1 JAK2 SMARCA4 RB1 PTEN OR4C6 NSD1 NF1 MLL3 MLL2 MDM2",
    ),
    (
        "with",
        347,
        1626,
        1330,
        2079,
        46,
        1112,
        1284,
        145.4,
        "TP53 EGFR LRP1B KRAS RET PIK3CA NF1 FAT2 APC STK11 PTPRD PIK3CG NTRK3 NOTCH2 MLL2 GRIN2A FGFR1 CDKN2A ARID1A TGFBR2 SETD2 ROS1 RB1 PTEN POLE",
    ),
]
categories = [
    "5UTR",
    "CN_Amp",
    "CN_Del",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Fusion",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Intron",
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Splice_Site",
    "blank",
]


def midpoint(lo, hi, count):
    return np.linspace(lo, hi, 2 * count + 1)[1::2].round().astype(int)


def sample(r, c, radius=2):
    return np.median(
        np.stack(
            [
                pic[r[:, None] + a, c[None, :] + b]
                for a, b in it.product(range(-radius, radius + 1), repeat=2)
            ]
        ),
        axis=0,
    )


colors = sample(433 + np.arange(12) * 46, np.array([1694]))[:, 0, :]
colors = np.vstack([colors, [255, 255, 255]])


def cells(ys, xs):
    cols = sample(ys, xs)
    dist = ((cols[:, :, None, :] - colors[None, None, :, :]) ** 2).sum(axis=3)
    return dist.argmin(2), math.sqrt(dist.min(2).max())


def bars(x, y, Y, thr):
    b = pic[y:Y, x]
    return (b[:, :, 2] - b[:, :, 0] > thr).sum(axis=0)


res = []
grids = []
for k, (nm, x, X, y, Y, n, yy, YY, px, names) in enumerate(panels):
    names = names.split()
    density = (pic[y:Y, :, 1] < 238).mean(0)

    def aligned(m):
        edges = np.linspace(x, X, m + 1).round().astype(int)[1:-1]
        return sum(max(density[h - 3 : h + 4]) > 0.7 for h in edges)

    print(
        nm,
        "all interior edges align, candidate widths 35 to 70",
        [m for m in range(35, 71) if aligned(m) == m - 1],
    )
    print(
        "Aligned edges, drawn N vs Table 3 N",
        n,
        aligned(n),
        [60, 45][k],
        aligned([60, 45][k]),
    )
    xs = midpoint(x, X, n)
    ys = midpoint(y, Y, 25)
    lab, maxdist = cells(ys, xs)
    print(
        "Largest color distance",
        f(maxdist),
        "maximum category changes at four +/-4 pixel offsets",
        max(
            (lab != cells(ys + dy, xs + dx)[0]).sum()
            for dy, dx in it.product((-4, 4), repeat=2)
        ),
    )
    t3vals = {g: (b, a)[k] for g, a, b, p in gp}
    print("Drawn cells", lab.size, "nonblank", int((lab != 12).sum()), "class totals")
    print(
        " ".join(
            c + "=" + str(int((lab == i).sum())) for i, c in enumerate(categories[:-1])
        )
    )
    print("Gene, Table 3, Figure 3, visible classifications")
    print(
        "Comparable gene rows, matching totals",
        sum(g in t3vals for g in names),
        sum(int((row != 12).sum()) == t3vals.get(g) for g, row in zip(names, lab)),
    )
    for gene, row in zip(names, lab):
        print(
            gene,
            t3vals.get(gene, "-"),
            int((row != 12).sum()),
            " ".join(
                c + "=" + str(int((row == i).sum()))
                for i, c in enumerate(categories[:-1])
                if i in row
            ),
        )
    eg = lab[names.index("EGFR")]
    tp = lab[names.index("TP53")]
    print(
        "EGFR amplification and TP53 overlap",
        int(((eg == 1) & (tp != 12)).sum()),
        "of",
        int((eg == 1).sum()),
    )
    print(
        "EGFR calls excluding visible amplifications",
        int(((eg != 12) & (eg != 1)).sum()),
    )
    print(
        "Each figure cell can display just one classification. These are the displayed classes."
    )
    grids.append((eg, tp, n))
    samples = []
    for dx, thr in it.product((-5, 0, 5), (50, 77, 105)):
        u = bars(xs + dx, yy, YY, thr)
        samples.append(u / px)
    heights = bars(xs, yy, YY, 77)
    scaled = heights / px
    print("Blue heights in native pixels", *heights.tolist())
    print(
        "Pixels per mutation per Mb, min, max, mean, median in axis units",
        f(px, scaled.min(), scaled.max(), scaled.mean(), np.median(scaled)),
    )
    print(
        "Means under color and position sensitivity",
        f(min(v.mean() for v in samples), max(v.mean() for v in samples)),
    )
    print(
        "Under 44.1 Mb display default, implied integer counts rounded to nearest",
        *np.rint(scaled * 44.1).astype(int).tolist(),
    )
    print(
        "Maximum height gap to nearest multiple of 1/44.1 in pixels",
        f(np.abs(heights - np.rint(scaled * 44.1) * px / 44.1).max()),
    )
    print(
        "Visible CN cells in the grid. Contribution to blue bars is unknown.",
        int(np.isin(lab, [1, 2]).sum()),
    )
    res.append(samples)
print("Compare blue bar heights with and without infection")
for mode in [False, True]:
    rr = []
    for a, b in it.product(*res):
        if mode:
            a, b = np.rint(a * 44.1), np.rint(b * 44.1)
        rr.append(
            st.mannwhitneyu(a, b, method="asymptotic", alternative="two-sided").pvalue
        )
    print(
        "rounded to counts under package default" if mode else "axis units",
        "central P, 81-setting range",
        f(rr[40], min(rr), max(rr)),
    )
print("Printed TMB mean ratio vs bar mean ratios")
ratios_plot = [b.mean() / a.mean() for a, b in it.product(*res)]
print(f(6.72 / 2.88, min(ratios_plot), max(ratios_plot)))
print(
    "EGFR differences in displayed columns only. A cell shows a single class. Distinct genomic definitions."
)
for excl in (False, True):

    def key(gene):
        return (gene != 12) & ((gene != 1) if excl else True)

    z = [(int(key(eg).sum()), n) for eg, tp, n in grids[::-1]]
    args = tuple(z[0] + z[1])
    print("Exclude visible amplifications", excl, *args, f(*tests(*args)))

print(
    "Figure 4. Risk counts copied from the four panels, negative then positive. Positions are printed order, not assumed to be the tick marks."
)
km = fig(4)
print(km.shape)
# Plot starts (x,y at 1), y at 0, pixels per month, right crop, printed HR, CI, P, risk sets
specs = [
    (
        "OS all",
        206,
        40,
        376,
        2.43,
        650,
        1.87,
        1,
        3.47,
        0.051,
        [426, 14, 5, 2, 0],
        [297, 13, 0, 0, 0],
    ),
    (
        "PFS all",
        892,
        38,
        374,
        4.06,
        1331,
        1.36,
        1.01,
        1.82,
        0.035,
        [426, 16, 10, 3, 1],
        [297, 20, 4, 0, 0],
    ),
    (
        "OS inhibitors",
        206,
        624,
        960,
        4.15,
        646,
        2.64,
        1.05,
        6.63,
        0.033,
        [136, 17, 6, 3, 1],
        [90, 11, 2, 2, 0],
    ),
    (
        "PFS inhibitors",
        892,
        620,
        955,
        4.65,
        1332,
        1.62,
        1.04,
        2.54,
        0.026,
        [136, 5, 2, 1, 0],
        [90, 4, 1, 0, 0],
    ),
]
for i, (title, xx, y, Y, k, end, h, lo, hi, pv, neg, pos) in enumerate(specs):
    print(
        title,
        neg,
        pos,
        neg[0] + pos[0],
        "P logrank, inferred Wald P",
        f(pv, logci(h, math.log(hi / lo) / (2 * 1.96))[3]),
    )
    region = km[y - 8 : Y + 4, xx:end]
    red, green, blue = region.transpose(2, 0, 1)
    times = [12, 24, 48, 60]
    print(
        "Group, rightmost colored mark in months and 12/24/48/60 month survival estimates, dash beyond curves"
    )
    for j, sign in enumerate([blue - red, red - blue]):
        vals = []
        for thr in [28, 42, 55]:
            ys, xs = np.nonzero(sign > thr)
            # Exclude color keys at the top right, above the late plateaux.
            valid = ~((xs >= (380 if i % 2 == 0 else 385)) & (ys < 33))
            ys, xs = ys[valid], xs[valid]
            vals.append(float(xs.max() / k))
            if thr == 42:
                survival = []
                for m in times:
                    z = ys[np.abs(xs - k * m) <= 2.8]
                    survival.append(
                        f(min(1, max(0, 1 - (np.median(z) - 8) / (Y - y))))
                        if len(z)
                        else "-"
                    )
        print("positive" if j else "negative", f(*vals), *survival)
print(
    "Max months from earliest sputum date to acceptance",
    f((datetime.date(2026, 1, 16) - datetime.date(2020, 1, 1)).days / 30.436875),
)
print(
    "Response vs survival N gaps",
    136 - 129,
    90 - 57,
    "Rates of inclusion if nested and tests",
    f(129 / 136, 57 / 90, *tests(129, 136, 57, 90)),
)
print(
    "Response bounds if nested. Extra response count pairs with negative-group response no higher than positive-group response"
)
print([(i, j) for i in range(34) for j in range(8) if (41 + i) * 136 >= (111 + j) * 90])

print("Cross-check 25-gene test statistics using the original integer tables")
for m, n in ((45, 60), (46, 60)):
    errs = []
    for g, a, b, v in gp:
        tab = binary(a, m, b, n)
        expected = np.outer(tab.sum(axis=1), tab.sum(axis=0)) / tab.sum()
        direct = (np.maximum(0, abs(tab - expected) - 0.5) ** 2 / expected).sum()
        shortcut = (
            (m + n)
            * max(0, abs(a * n - b * m) - 0.5 * (m + n)) ** 2
            / (m * n * (a + b) * (m + n - a - b))
        )
        errs.append(abs(direct - shortcut))
    assert max(errs) < 1e-10
    print(m, n, "all 25 agree within 1e-10")
print("Exact patient tail for three carriers, all in sputum-positive group")
for positive in (45, 46):
    q = math.comb(positive, 3) / math.comb(positive + 60, 3)
    assert abs(tests(3, positive, 0, 60)[2] - q) < 1e-10
    print(positive, 60, f(q))
print("Manual two-sided conditional tail for 12/217 vs 1/191")
weights = [math.comb(217, x) * math.comb(191, 13 - x) for x in range(14)]
manual = sum(v for v in weights if v <= weights[12]) / sum(weights)
assert abs(manual - exact[9]) < 1e-12
print(f(manual))
