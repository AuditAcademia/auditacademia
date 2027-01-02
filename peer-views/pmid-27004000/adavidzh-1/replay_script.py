"""Li et al., World J Gastroenterol 2016. Audit Table 1 and the 101 Figure 1
bars against the common-patient assumptions of the text. Public files only.
PDF geometry identifies estimates at plotted precision, never patient IDs.
"""

import math, sys, re, itertools
from pathlib import Path
from collections import Counter
import pymupdf as fitz
import numpy as np
from PIL import Image
from bs4 import BeautifulSoup
from scipy.stats import binomtest, fisher_exact, chi2_contingency
from statsmodels.stats.proportion import confint_proportions_2indep

root, chen, wang, mima, ranj, ran, singh, viljoen, *other = map(Path, sys.argv[1:])


def clean(a):
    return " ".join(a.split())


def txt(t):
    return clean(t.get_text(" ", strip=True))


def load(d):
    return BeautifulSoup((d / "article.xml").read_bytes(), "xml")


def html(file):
    return BeautifulSoup((root / file).read_bytes(), "lxml")


def read_table(z):
    t = next(t for t in z.select("table") if "212.87" in t.get_text())
    return [[txt(c) for c in row.select("th,td")] for row in t.select("tr")]


z = html("liw.html")
trows = read_table(z)
assert read_table(html("table.html")) == trows
pdf = fitz.open(root / "article.pdf")
p = next(
    q
    for q in pdf
    if "1045.11" in q.get_text()
    and "Figure 1" in q.get_text()
    and "Table 1" in q.get_text()
)
article = clean(" ".join(a.get_text() for a in pdf))
print("Table 1 checked in full HTML, standalone table and PDF page", p.number + 1)
groups = {}
for row in trows[1:]:
    if len(row) == 1:
        current = row[0]
        groups[current] = []
        continue
    label, n, values, *rest = row
    assert values in article, values
    # The 196,36 punctuation in T3/T4 affects no median. Interpret as 196.36.
    m, q1, q3 = map(float, re.findall(r"\d+\.\d+", values.replace("196,36", "196.36")))
    assert q1 < m < q3
    groups[current].append((label, int(n), q1, m, q3))
assert len(groups) == 7 and sum(map(len, groups.values())) == 16
for name, rows in groups.items():
    assert sum(x[1] for x in rows) == 101
    print(name, "n / Q1 / median / Q3", rows)
print(
    "The 25th and 75th percentiles refer to the same fold measurement by Methods and Table 1."
)
# Median constraints for an ordinary sample median (includes any interpolation
# between middle observations for even n).
ranges = {}
for name, rows in groups.items():
    a = min(x[3] for x in rows)
    b = max(x[3] for x in rows)
    needed = sum((x[1] + 1) // 2 for x in rows)
    assert needed >= 51
    ranges[name] = [a, b]
    print("Median envelope", name, a, b, "at least", needed, "each side")
for n1, n2 in itertools.permutations(ranges, 2):
    if ranges[n1][1] + 0.005 < ranges[n2][0] - 0.005:
        print(
            "Disjoint even with rounding:",
            n1,
            "upper",
            ranges[n1][1],
            n2,
            "lower",
            ranges[n2][0],
        )
print(
    "If really means, implied overall means",
    [(k, round(sum(y[1] * y[3] for y in v) / 101, 4)) for k, v in groups.items()],
)
# Select PDF primitives by item count/type. Use only fills, never outlines as
# duplicate observations. Verify that all 101 outlined endpoints agree.
paths = p.get_drawings()


def path(kind, number, typ):
    sel = [
        q
        for q in paths
        if q["type"] == kind
        and len(q["items"]) == number
        and all(w[0] == typ for w in q["items"])
    ]
    assert len(sel) == 1
    return sel[0]["items"]


fill = path("f", 101, "re")
outline = path("s", 101, "qu")
axis = path("s", 112, "l")
rects = [u[1] for u in fill]
assert (
    max(abs(a - b) for u, o in zip(rects, outline) for a, b in zip(u, o[1].rect))
    < 0.003
)
assert all(a.x1 < b.x0 for a, b in zip(rects, rects[1:]))
ticks = [
    y.y for _, x, y in axis if x.x < 95 and 2 < y.x - x.x < 3 and abs(x.y - y.y) < 0.01
]
assert len(ticks) == 8 and np.all(np.diff(ticks) < -20)
words = [q[4] for q in p.get_text("words") if q[2] < 94.9 and 77 < q[1] < 224]
assert all(
    v in words for v in ["0.01", "0.1", "1", "10", "100", "1000", "10000", "100000"]
)
base = Counter(x for r in rects for x in (r.y0, r.y1)).most_common(1)[0]
assert sum(abs(x - base[0]) < 0.002 for r in rects for x in (r.y0, r.y1)) == 101
tips = np.array([q.y1 if abs(q.y0 - base[0]) < 0.002 else q.y0 for q in rects])


def decode(ends):
    return 10 ** np.interp(ends, ticks[::-1], np.arange(5, -3, -1))


val = decode(tips)
assert (np.diff(val) >= 0).all()
print(
    "Figure 1 | baseline y, y-axis ticks (0.01 to 100000)",
    round(base[0], 4),
    np.round(ticks, 4).tolist(),
)
print("Rank | tip at PDF page y | approximate fold change")
for i, (t0, v) in enumerate(zip(tips, val), 1):
    print("%3d  %.4f  %.6g" % (i, t0, v))
print(
    "Below / above common baseline, by geometry",
    sum(tips > base[0]),
    sum(tips < base[0]),
)
print("Order stats 1,13,14,26,51,76,101", val[[0, 12, 13, 25, 50, 75, 100]].round(5))
print(
    "Two adjacent 1-boundary bars extend by",
    np.round(tips[[12, 13]] - base[0], 4),
    "points. Threshold classification comes from the reported counts.",
)


# Generous stress test on all tips relative to the calibration. The largest
# normal drawn stroke spans 0.283 point. A whole point is appreciably larger.
L = decode(tips + 1)
H = decode(tips - 1)
print("Median with +/-1 point perturbations", round(L[50], 4), round(H[50], 4))
assert H[50] < min(a for a, b in ranges.values())
print("Mean, sample SD, sum", np.round([val.mean(), val.std(ddof=1), val.sum()], 4))
print(
    "Top 5 fraction and top 10 fraction",
    round(val[-5:].sum() / val.sum(), 5),
    round(val[-10:].sum() / val.sum(), 5),
)
print(
    "Arithmetic center, sensitivity to 1 point", round(L.mean(), 4), round(H.mean(), 4)
)
# Check the separately hosted JPEG at its middle bar. The 1.0 baseline and
# successive decades are around y=236,192,147 and 103, measured by hand.
mono = np.asarray(Image.open(root / "f1.jpg").convert("L"))
assert mono.shape == (336, 974)
for cutoff in (32, 96, 160):
    y = [i for i in range(16, 237) if np.count_nonzero(mono[i, 516:525] < cutoff) >= 2][
        0
    ]
    print(
        "Figure 1 JPEG median, threshold, first ink y, fold",
        cutoff,
        y,
        round(10 ** ((236 - y) / 44.2), 3),
    )
assert Image.open(root / "f2.jpg").size == (784, 637)
methods = (
    "inverted_cdf",
    "averaged_inverted_cdf",
    "closest_observation",
    "interpolated_inverted_cdf",
    "hazen",
    "weibull",
    "linear",
    "median_unbiased",
    "normal_unbiased",
)


def ranks(n, prob):
    return [float(np.quantile(np.arange(1, n + 1), prob, method=q)) for q in methods]


print("Order positions at Q1 of 49", np.round(ranks(49, 0.25), 4).tolist())
assert max(ranks(49, 0.25)) <= 13
print(
    "Number of observations forced below/above a cutoff, conservative over nine common quantile conventions"
)


def guarantees(n, q):
    return math.floor(min(ranks(n, q)) + 1e-7), n + 1 - math.ceil(
        max(ranks(n, q)) - 1e-7
    )


# The two marginal distributions place a bound on individual ratios if they
# are the numerator and denominator of that measurement.
u, v = guarantees(101, 0.75)[0], guarantees(101, 0.25)[1]
cap = (0.276 + 0.0005) / (0.023 - 0.0005)
print(
    "Paired bound. Tumor <= .2765:",
    u,
    "normal >= .0225:",
    v,
    "overlap at least",
    u + v - 101,
    "ratios <=",
    round(cap, 6),
)
print(
    "Figure count up to that cap",
    int((val <= cap).sum()),
    "with one-point stress up to",
    int((L <= cap).sum()),
)
assert sum(L <= cap) < u + v - 101
N0, NP = groups["Lymph node metastasis"]
print("All 13 below one in the N0 group, printed Q1", N0[2])
for nm, rows in groups.items():
    low = min(row[2] for row in rows)
    above = sum(guarantees(row[1], 0.25)[1] for row in rows)
    print(
        nm,
        "requires >=",
        above,
        "at least",
        round(low - 0.005, 4),
        "possible under one-point stress",
        int(sum(H >= low - 0.005)),
    )
    assert sum(H >= low - 0.005) < above
print("N0 upper quartile requires", guarantees(49, 0.75)[0], "at or below 257.375")
# Exact checks on the published dichotomy and paired signs.
assert all(s in txt(z) for s in ["88/101", "52/88", "0/13", "0.242", "0.276", "0.023"])
event = [[52, 36], [0, 13]]
print(
    "Direction check 88/101, two-sided sign test",
    format(binomtest(88, 101).pvalue, ".8g"),
)
# Largest possible negative rank sum among 13 decreases for a signed-rank test
# on untied non-zero differences, exact distribution by subset sums.
bound = sum(range(89, 102))
coef = [1] + [0] * bound
for q in range(1, 102):
    for j in range(bound, q - 1, -1):
        coef[j] += coef[j - q]
print(
    "Untied signed-rank P upper bound at", bound, format(2 * sum(coef) / 2**101, ".9g")
)
fe = fisher_exact(event).pvalue
print(
    "52/88 vs 0/13 Pearson P",
    format(chi2_contingency(event, correction=False).pvalue, ".8g"),
    "Fisher",
    format(fe, ".8g"),
    "Bonferroni x 7",
    round(7 * fe, 8),
)
print(
    "Difference and Newcombe 95% CI",
    np.round(
        [52 / 88, *confint_proportions_2indep(52, 88, 0, 13, method="newcomb")], 6
    ),
)
for j in range(6):
    print(
        "Swap node labels of",
        j,
        "pairs, fixed group sizes, Fisher P",
        round(fisher_exact([[52 - j, 36 + j], [j, 13 - j]]).pvalue, 9),
    )

# A post hoc diagnostic. NO edits to the source table or claim about its history.
# For a partition into two groups, total sum of squares splits into within-
# group and between-group terms. If one common graph is available and group
# means are given, the pooled t test is determined by the aggregate variance.
from scipy.stats import t as tdist, mannwhitneyu, ttest_ind, f


def prob(a, h, l, sd):
    B = a * (101 - a) / 101 * (h - l) ** 2
    if 100 * sd**2 <= B:
        return math.nan
    return 2 * tdist.sf(math.sqrt(99 * B / (100 * sd**2 - B)), 99)


def implied(a, h, l, p):
    B = a * (101 - a) / 101 * (h - l) ** 2
    return math.sqrt(B * (1 + 99 / tdist.isf(p / 2, 99) ** 2) / 100)


# first n / first candidate mean / second candidate mean / reported P
pairs = [
    (55, 1029.19, 734.874, 0.539),
    (52, 1100.68, 677.03, 0.375),
    (59, 1045.11, 684.472, 0.456),
    (42, 524.95, 1158.67, 0.412),
    (25, 1069.20, 837.89, 0.676),
    (49, 212.87, 1538.05, 0.005),
]
s0 = val.std(ddof=1)
P = [float(q[-1]) for q in trows[1:] if len(q) == 4]
assert P[:6] == [t0[3] for t0 in pairs]
SD = []
print(
    "If the centers were means. Row / unaltered weighted mean and t P / proposed n and centers / weighted mean / published P / reconstructed P / SD range matching P"
)
for i, (a, h, l, pr) in enumerate(pairs):
    name = list(groups)[i]
    a0, b0 = groups[name]
    org = (a0[1] * a0[3] + b0[1] * b0[3]) / 101
    mu = (a * h + (101 - a) * l) / 101
    lo, hi = [implied(a, h, l, u) for u in [pr - 0.0005, pr + 0.0005]]
    score = prob(a, h, l, s0)
    print(
        name,
        round(org, 6),
        round(prob(a0[1], a0[3], b0[3], s0), 6),
        (a, h, l),
        round(mu, 6),
        pr,
        round(score, 7),
        round(lo, 4),
        round(hi, 4),
    )
    if i != 3:
        SD.append((lo, hi))
    assert abs(mu - 895.143) < 0.005 and (round(score, 3) == pr) == (i != 3)
print(
    "Common SD range for five fits with candidate centers held fixed",
    round(max(x for x, y in SD), 5),
    round(min(y for x, y in SD), 5),
    "graph",
    round(s0, 5),
)
duke = groups["Duke stages"]
gmu = sum(r[1] * r[3] for r in duke) / 101
ss = sum(r[1] * (r[3] - gmu) ** 2 for r in duke)
print(
    "Dukes unaltered diagnostics: implied mean, reported P, one-way ANOVA P at graph SD",
    round(gmu, 7),
    P[6],
    round(f.sf((ss / 3) / ((100 * s0 * s0 - ss) / 97), 3, 97), 7),
)
# Synthetic witnesses. The index sets below are constructions, never labels
# observed in patient data. They were found by subset-sum search around the
# plotted totals and desired rank sums, then checked independently below.


# 1-based rank IDs, hypothetical N0 assignments only. All contain ranks 1..13.
def span(a, b):
    return list(range(a, b + 1))


nodes = [
    span(1, 44) + [46, 47, 48, 94, 96],
    span(1, 13)
    + [25, 29, 30, 37, 39, 40, 41]
    + span(44, 61)
    + span(63, 68)
    + [75, 81, 82, 83, 97],
    span(1, 13)
    + [44]
    + span(49, 70)
    + [72, 73, 75, 77, 80, 81, 82, 83, 84, 85, 86, 88, 89],
]

demo = [
    [
        1,
        2,
        4,
        5,
        9,
        10,
        11,
        12,
        13,
        14,
        15,
        16,
        17,
        18,
        21,
        23,
        26,
        27,
        28,
        29,
        31,
        32,
        33,
        35,
        37,
        38,
        41,
        46,
        52,
        53,
        55,
        59,
        60,
        61,
        62,
        64,
        65,
        66,
        70,
        71,
        74,
        76,
        77,
        82,
        83,
        84,
        85,
        89,
        93,
        94,
        95,
        97,
        98,
        99,
        100,
    ],
    [
        4,
        7,
        11,
        13,
        14,
        15,
        17,
        18,
        19,
        20,
        21,
        22,
        25,
        26,
        27,
        28,
        32,
        33,
        37,
        38,
        41,
        42,
        43,
        44,
        45,
        47,
        48,
        52,
        54,
        56,
        58,
        59,
        60,
        61,
        63,
        64,
        66,
        69,
        72,
        73,
        78,
        80,
        83,
        84,
        87,
        93,
        94,
        96,
        97,
        98,
        99,
        101,
    ],
    [
        2,
        3,
        4,
        7,
        10,
        12,
        13,
        14,
        16,
        18,
        19,
        20,
        22,
        25,
        28,
        29,
        30,
        32,
        37,
        39,
        40,
        43,
        44,
        45,
        47,
        49,
        52,
        53,
        55,
        58,
        59,
        60,
        62,
        63,
        64,
        66,
        67,
        68,
        70,
        72,
        73,
        74,
        75,
        76,
        77,
        81,
        82,
        84,
        85,
        86,
        87,
        90,
        92,
        94,
        95,
        97,
        98,
        99,
        101,
    ],
    [
        2,
        4,
        5,
        7,
        9,
        12,
        13,
        14,
        15,
        16,
        18,
        24,
        28,
        31,
        32,
        37,
        39,
        40,
        43,
        44,
        51,
        52,
        56,
        58,
        61,
        63,
        65,
        66,
        69,
        70,
        72,
        74,
        76,
        78,
        79,
        80,
        87,
        88,
        90,
        92,
        95,
        96,
    ],
    [
        5,
        9,
        15,
        17,
        20,
        26,
        28,
        30,
        33,
        38,
        53,
        67,
        69,
        70,
        73,
        77,
        79,
        80,
        81,
        85,
        89,
        90,
        92,
        94,
        101,
    ],
]


def indicator(q):
    return np.isin(np.arange(1, 102), q)


# All three node allocations use the exact same synthetic series.
u = val.copy()
for i in range(1, 101):
    if u[i] <= u[i - 1]:
        u[i] = u[i - 1] * 1.000008
C = np.stack([np.ones(101)] + [indicator(q) for q in nodes + demo])
grand = 895.143 * 101
target = np.array(
    [grand]
    + [49 * 212.872] * 3
    + [
        grand - 46 * 734.874,
        52 * 1100.6765,
        grand - 42 * 684.472,
        42 * 524.95,
        25 * 1069.198,
    ]
)
# Constrain group sums exactly, and linearize the sum-of-squares constraint
# once for a target SD of 2383.5. Check the achieved values directly.
sel = np.arange(101) >= 75
A = np.vstack([C[:, sel] * u[sel], u[sel] ** 2 / 10000])
resid = np.r_[target - C @ u, (2383.5**2 * 100 + grand**2 / 101 - u @ u) / 20000]
u[sel] *= 1 + np.linalg.lstsq(A, resid, rcond=None)[0]
dist = max(abs(np.interp(np.log10(u), np.arange(-2, 6), ticks) - tips))
assert (
    dist < 0.09
    and min(np.diff(u)) > 0
    and max(abs(C @ u - target)) < 0.00001
    and sum(u < 1) == 13
)
print(
    "HYPOTHETICAL values. Max plot shift in points / mean / SD",
    round(dist, 6),
    round(u.mean(), 6),
    round(u.std(ddof=1), 6),
)
for i, q in enumerate(demo):
    m = indicator(q)
    n, h, l, pub = pairs[i]
    pval = ttest_ind(u[m], u[~m]).pvalue
    assert (
        m.sum() == n and abs(u[m].mean() - h) < 0.005 and abs(u[~m].mean() - l) < 0.005
    )
    print(
        "Synthetic",
        list(groups)[i],
        int(m.sum()),
        round(u[m].mean(), 6),
        round(u[~m].mean(), 6),
        "pooled t P",
        round(pval, 7),
    )
    assert (round(pval, 3) == pub) == (i != 3)
for q in nodes:
    m = indicator(q)
    a, b = u[m], u[~m]
    assert (
        len(a) == 49
        and sum(a < 1) == 13
        and round(a.mean(), 2) == 212.87
        and round(b.mean(), 2) == 1538.05
    )
    exact = mannwhitneyu(a, b, method="exact")
    print(
        "Synthetic N0 rank sum",
        sum(q),
        "medians",
        round(np.median(a), 4),
        round(np.median(b), 4),
        "U",
        int(exact.statistic),
        "exact P",
        format(exact.pvalue, ".9g"),
        "ordinary pooled t P",
        round(ttest_ind(a, b).pvalue, 8),
    )


# Verify the second graphical extraction independently of PyMuPDF's path grouping.
import pdfplumber

with pdfplumber.open(root / "article.pdf") as fd:
    bpg = fd.pages[3]
    bars = sorted(
        [q for q in bpg.rects if q["width"] < 2 and q["bottom"] < 230 and q["fill"]],
        key=lambda b: b["x0"],
    )
    refs = sorted([q["top"] for q in bpg.lines if q["x0"] < 96 and 2 < q["width"] < 3])
    ends = [q["bottom"] if abs(q["top"] - 183.401) < 0.003 else q["top"] for q in bars]
    assert len(ends) == 101 and len(refs) == 8
    second = 10 ** np.interp(ends, refs, np.arange(5, -3, -1))
    assert max(abs(np.array(ends) - tips)) < 0.001
    print(
        "Alternate PDF engine, rects, median, mean, SD",
        len(bars),
        round(float(second[50]), 4),
        round(second.mean(), 4),
        round(second.std(ddof=1), 4),
    )
print("SOURCES AND LATER USE")
bib = BeautifulSoup((root / "reference1.xml").read_bytes(), "xml")
assert len(bib.select("PubmedArticle")) == len(z.select("div.article-ref")) == 37
assert "22 patients with the highest" in txt(z)
assert "6, 25" in txt(z)
for d0, refid, phrase in [
    (chen, "R32", "52 out of 88"),
    (wang, "ref24", "87.1%"),
    (ranj, "CR50", "87.1%"),
    (ran, "CR48", "positively correlated with lymph node"),
    (singh, "bib64", "associated with advanced tumour"),
    (other[0], "B52", "87.13%"),
]:
    src = load(d0)
    assert re.search(r"3227|27004000", str(src.find("ref", id=refid)))
    matches = [
        txt(c.find_parent(["tr", "p"]))
        for c in src.select("xref")
        if c.get("rid") == refid and c.find_parent(["tr", "p"])
    ]
    assert any(phrase.lower() in para.lower() for para in matches), (
        d0.name,
        refid,
        phrase,
    )
    print(
        src.select_one("article-id[pub-id-type=pmid]").text,
        refid,
        "linked text verified",
    )
assert "76 (13%) of 598" in txt(load(mima))
assert "58/71" in txt(load(viljoen)) and "48/59" in txt(load(viljoen))
print(
    "Reference 31 estimates detection at genus level",
    round(58 / 71, 6),
    round(48 / 59, 6),
)
print(
    "Li higher than paired tissue",
    round(88 / 101, 6),
    "Mima detected in tumor",
    round(76 / 598, 6),
)
print("Tissue imaging restricted to top 22 / 101 =", round(22 / 101, 6))
print(
    "Conclusions: paired direction and binary node table conditional on group counts. Continuous patient links, units and causal ordering unresolved."
)
