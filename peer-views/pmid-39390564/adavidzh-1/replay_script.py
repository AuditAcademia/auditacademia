"""Independently reconstruct the published group comparisons in Dregelies et al. (2024)."""

import itertools
import json
from collections import Counter
from math import comb, prod, sqrt, ceil
from pathlib import Path
import sys
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import pymupdf as fitz
import numpy as np
from scipy import stats as st
from bs4 import BeautifulSoup

root, takeda, tong, prior = map(Path, sys.argv[1:])


def article(p):
    return BeautifulSoup((p / "article.xml").read_text(encoding="utf-8"), "xml")


def tables(s):
    return [
        [
            [e.get_text(" ", strip=True) for e in row.select("th,td")]
            for row in t.select("tr")
        ]
        for t in s.select("table-wrap")
    ]


def vec(r):
    return np.array([int(a) for a in r[-9:]])


def rstr(r):
    return " ".join(f"{v:.7g}" for v in r)


def cv(x):
    return tuple(map(int, x))


def ht(a, m, b, n):
    a, m, b, n = map(int, (a, m, b, n))
    assert 0 <= a <= m and 0 <= b <= n
    return [[a, m - a], [b, n - b]]


def weights(m, n, s):
    return {k: comb(m, k) * comb(n, s - k) for k in range(max(0, s - n), min(m, s) + 1)}


def f(a, m, b, n):
    a, m, b, n = map(int, (a, m, b, n))
    w = weights(m, n, a + b)
    p = sum(v for v in w.values() if v <= w[a]) / sum(w.values())
    assert abs(p - st.fisher_exact(ht(a, m, b, n)).pvalue) < 1e-10
    return p


def holm(ps):
    idx = np.argsort(ps)
    out = np.empty(len(ps))
    out[idx] = np.minimum(
        1, np.maximum.accumulate(np.array(ps)[idx] * np.arange(len(ps), 0, -1))
    )
    assert np.all(out >= np.array(ps) - 1e-13)
    return out


def ci(x, n):
    return st.binomtest(x, n).proportion_ci(confidence_level=0.95, method="exact")


def tests(*args):
    tab = ht(*args)
    a, m, b, n = map(int, args)
    if a + b in [0, m + n]:
        return f(*args), 1.0, 0.0, 1.0
    x = st.chi2_contingency(tab, correction=False)
    return (
        f(*args),
        x.pvalue,
        sqrt(x.statistic / (m + n + x.statistic)),
        st.fisher_exact(
            tab, alternative="greater" if a * n >= b * m else "less"
        ).pvalue,
    )


def series(name, genes, a, m, b, n):
    print(
        "\n"
        + name
        + ": gene, counts, Fisher two-sided, Pearson, contingency C, Fisher observed-direction tail, Holm on gene-wise Fisher"
    )
    ps = [f(x, m, y, n) for x, y in zip(a, b, strict=True)]
    for gene, x, y, adj in zip(genes, a, b, holm(ps), strict=True):
        tt = tests(x, m, y, n)
        print(gene, f"{x}/{m}", f"{y}/{n}", rstr([*tt, adj]))
    return ps


def event(name, x):
    print(name, ht(*x), rstr(tests(*x)))


def exact_pair(t1, t2):
    # Condition on each stratum's margins. Test common effect by convolution.
    # Under equal odds ratios, fix the sum as well. The common odds cancel.
    wa, wb = [weights(int(m), int(n), int(a + b)) for a, m, b, n in (t1, t2)]
    u, v = int(t1[0]), int(t2[0])
    total = Counter()
    for i, x in wa.items():
        for j, y in wb.items():
            total[i + j] += x * y
    null = {i: x * wb[u + v - i] for i, x in wa.items() if u + v - i in wb}

    def exact(w, k):
        return sum(z for z in w.values() if z <= w[k]) / sum(w.values())

    a, m, b, n = map(int, t1)
    c, r, d, s = map(int, t2)
    up = sum(
        a * (n - b) / (m + n)
        for a, m, b, n in (tuple(map(int, t1)), tuple(map(int, t2)))
    )
    down = sum(
        (m - a) * b / (m + n)
        for a, m, b, n in (tuple(map(int, t1)), tuple(map(int, t2)))
    )
    return up / down if down else float("inf"), exact(total, u + v), exact(null, u)


def interacting(title, names, A, B):
    v = [exact_pair(a, b) for a, b in zip(A, B, strict=True)]
    print(
        "\n"
        + title
        + ": common MH odds ratio, exact P at OR=1, equality of ORs P, Holm common test, Holm interaction"
    )
    for name, w, p, h in zip(
        names, v, holm([i[1] for i in v]), holm([i[2] for i in v]), strict=True
    ):
        print(name, rstr([*w, p, h]))


s = article(root)
text = s.get_text(" ", strip=True)
tab1, tab2, tab3, tab4 = tables(s)
names = tab3[0][3:]
assert names == tab4[0][3:] and len(names) == 8
n = [int(v.split("=")[1].split(")")[0]) for v in tab1[0][1:]]
assert n == [14, 38, 15, 26]


def head(r):
    return np.array([int(x.split()[0]) for x in r[1:]])


males, females, younger, older = [head(tab1[i]) for i in [2, 3, 5, 6]]
assert np.array_equal(males + females, n) and np.array_equal(younger + older, n)
print(
    "Table 1 totals in UC, CAC, healthy, sporadic order",
    cv(n),
    sum(n),
    "male",
    sum(males),
    "female",
    sum(females),
)
with ZipFile(next(root.glob("*.docx"))) as z:
    tiff = z.read("word/media/image1.tiff")
    figure = fitz.open(stream=tiff, filetype="tiff")
    assert len(figure) == 1
    print("Supplementary flow diagram, embedded TIFF pages", len(figure))
# Visual readings in the single supplementary image, with diagnosis boxes reordered to Table 1.
assert [14, 38, 15, 26] == n and "Three samples in the UC group" in text
print(
    "Flow: 96 at recruitment, 96 sequenced, diagnosis boxes add to",
    sum(n),
    "after UC exclusions",
    96 - 3,
)
for label, x, y in [("under 60", 20, 7), ("male", 24, 8), ("right", 8, 12)]:
    event("CAC v sporadic " + label, (x, 38, y, 26))
print("Group-specific variant claims. Counts are uniquely implied by the percentages.")
for idx in range(3, len(tab2)):
    if idx == 7:
        continue
    gene, exon, cdna, protein, freq = tab2[idx]
    den = 38 if idx < 7 else 26
    (k,) = [i for i in range(den + 1) if round(100 * i / den, 1) == float(freq)]
    print(
        gene, cdna, protein, k, den, "Fisher vs zero", round(f(k, den, 0, 64 - den), 7)
    )
assert tab2[10][2].replace(" ", "").replace("\xa0", "") == "c.844C>T"
print("TP53 check, printed row", tab2[10])
for num in (12347, 12364):
    rec = json.loads((root / f"summary{num}.json").read_text(encoding="utf-8"))[
        "result"
    ][str(num)]
    print("ClinVar", num, rec["title"])
for base in (742, 743, 844):
    print("Coding position", base, "is in codon", ceil(base / 3))
assert "R248W" in tab2[10][3] and ceil(844 / 3) == 282
print(
    "Discussion codon 282. If the denominator is 15 sporadic TP53 carriers, 26.7% implies",
    round(0.267 * 15),
    "carriers versus 3 for Table 2 R248W.",
)

# Read heights directly off plotted bars. Coordinates refer to scaled image rectangles in the PDF.
doc = fitz.open(root / "article.pdf")


def panel(p):
    page = doc[p - 1]
    rect = fitz.Rect(max(page.get_image_info(), key=lambda q: q["width"])["bbox"])
    a = page.get_pixmap(
        clip=rect,
        matrix=fitz.Matrix(1110 / rect.width, 1110 / rect.width),
        colorspace=fitz.csGRAY,
    )
    return np.frombuffer(a.samples, dtype="uint8").reshape(a.height, a.width)


def readbars(img, x0, step, base, top, pct, den, span=9):
    out = []
    heights = []
    for i in range(8):
        x = round(x0 + i * step)
        ys = np.flatnonzero(img[: base - 3, x - span : x + span + 1].min(axis=1) > 196)
        y = int(ys[-1]) + 1
        height = 0 if y >= base - 4 else base - y
        value = height * pct / (base - top)
        k = round(value * den / 100)
        delta = height - k * (base - top) * 100 / (pct * den)
        heights.append((y, k, round(delta, 2)))
        out.append(k)
    print("Read", den, "baseline", base, "x", x0, heights)
    assert max(abs(r[2]) for r in heights) < 3.1
    return np.array(out)


fig2 = panel(5)
uc, cac, sp, hc = [
    readbars(fig2, x, 129.0, 461, 62, 60, den)
    for x, den in [(111, 14), (137, 38), (163, 26), (189, 15)]
]
fig3 = panel(6)
cf, cm, sf, sm = [
    readbars(fig3, x, 64.1, b, b - 237, 80, den, 10)
    for x, b, den in [(56, 298, 14), (78, 298, 24), (56, 650, 18), (77, 650, 8)]
]
for x, b, den, a in [
    (621, 298, 14, cf),
    (643, 298, 18, sf),
    (621, 650, 24, cm),
    (643, 650, 8, sm),
]:
    v = readbars(fig3, x, 64.1, b, b - 237, 80, den, 10)
    assert np.array_equal(a, v)
print(
    "Figure 3A/B repeat exactly in C/D. Compare to Figure 2",
    cv(cac - cf - cm),
    cv(sp - sf - sm),
)
assert np.array_equal(cac, cf + cm) and np.array_equal(sp, sf + sm)
series("Figure 2 CAC v sporadic", names, cac, 38, sp, 26)
series("Figure 2 CAC v colitis", names, cac, 38, uc, 14)
series("Figure 2 sporadic v controls", names, sp, 26, hc, 15)
sensitivity = []
for title, x, m, y, t in [
    ("3A", cf, 14, cm, 24),
    ("3B", sf, 18, sm, 8),
    ("3C", cf, 14, sf, 18),
    ("3D", cm, 24, sm, 8),
]:
    sensitivity += series(title, names, x, m, y, t)
print(
    "Across all 32 Figure 3 contrasts, survivors under Holm",
    [
        (i // 8, names[i % 8], round(a, 6))
        for i, a in enumerate(holm(sensitivity))
        if a < 0.05
    ],
)
interacting(
    "Cancer type, sporadic v colitis-associated, by sex",
    names,
    [(x, 18, y, 14) for x, y in zip(sf, cf)],
    [(x, 8, y, 24) for x, y in zip(sm, cm)],
)

# Figure 4 transcribed counts. Groups are mutually exclusive if each carrier contributed one call.
variants = ["G12D", "G12A", "G12S", "G12V", "G13D", "G13C", "A146T"]
g = [5, 0, 1, 3, 1, 0, 1]
h = [0, 3, 0, 3, 3, 1, 1]
assert sum(g) == sum(h) == 11 and cac[1] == sp[1] == 11 and g[0] / 11 * 100 > 45.4
print(
    "KRAS codons 12 and 13 in CAC and sporadic",
    sum(g[:4]),
    sum(h[:4]),
    sum(g[4:6]),
    sum(h[4:6]),
)
probs = series("KRAS carriers only", variants, g, 11, h, 11)
series("All cancers", variants, g, 38, h, 26)
print(
    "G12D sensitivity and specificity in the same selected series, with individual exact 95% intervals"
)
for k, t in [(5, 38), (26, 26), (5, 11), (11, 11)]:
    print(k, t, rstr([k / t, *ci(k, t)]))
print(
    "Negative result, fraction CAC",
    33,
    59,
    round(33 / 59, 5),
    "initial",
    38,
    64,
    round(38 / 64, 5),
)
print(
    "Apparent accuracy if every negative classified as sporadic",
    31,
    64,
    "versus always CAC",
    38,
    64,
)
print(
    "G12D remove one carrier from either group or reclassify a sporadic carrier, two-sided Fisher P",
    rstr([f(4, 10, 0, 11), f(5, 10, 0, 11), f(5, 11, 0, 10), f(5, 11, 1, 11)]),
)


def global_calc(x, y):
    # Enumerate all assignments, weighting each by how many patient permutations produce it.
    total = [i + j for i, j in zip(x, y, strict=True)]
    cut = prod(comb(n, i) for n, i in zip(total, x))
    m = sum(x)
    assert m == sum(y)
    grid = [[f(i, m, t - i, m) for i in range(t + 1)] for t in total]
    den = comb(sum(total), m)
    count = 0
    freeman = minp = 0
    pearson = 0
    cutoff = min(grid[j][i] for j, i in enumerate(x))

    def chi(row):
        return sum((2 * i - t) ** 2 / t for i, t in zip(row, total))

    for group in itertools.product(*(range(t + 1) for t in total)):
        if sum(group) != m:
            continue
        weight = prod(comb(t, i) for t, i in zip(total, group))
        count += weight
        if weight <= cut:
            freeman += weight
        if min(grid[j][i] for j, i in enumerate(group)) <= cutoff + 1e-13:
            minp += weight
        if chi(group) >= chi(x) - 1e-10:
            pearson += weight
    assert count == den
    print(
        "All carrier allocations, 2x7 probability-ordering tail, Pearson-statistic tail, minimum Fisher P tail"
    )
    print(den, freeman, pearson, minp, rstr([freeman / den, pearson / den, minp / den]))


global_calc(g, h)
tong_t2 = tables(article(tong))[1]
assert tong_t2[2][:2] == ["G12D", "252"]
print("Tong 2014 Table 2 calls:", tong_t2[2], "out of", 672, "in 1506 patients")
print(
    "Diagnostic zero under illustrative independent sporadic occurrence rates, P(no observations out of 26)"
)
for r in (0.01, 0.05, 0.10, 0.132, 252 / 1506):
    print(rstr([r, (1 - r) ** 26]))
print("All eight genes: test the totals by sex, morphology and bacterial status")


def counts(freq, den):
    # Interpret a printed percentage as one decimal round-half-up.
    (k,) = [k for k in range(den + 1) if abs(100 * k / den - freq) < 0.050000001]
    return k


male = counts(90.6, 32)
female = counts(81.3, 32)
male_c = counts(87.5, 24)
female_c = counts(71.4, 14)
assert (
    "87.5%" in text
    and "71.4%" in text
    and "90.6%" in text
    and "81.3%" in text
    and "85.9%" in text
)
total_c = male_c + female_c
total_s = male + female - total_c
assert counts(85.9, 64) == male + female
print(
    "Male and female totals, CAC and sporadic subtotals",
    male,
    female,
    male_c,
    female_c,
    male - male_c,
    female - female_c,
    "total",
    total_c,
    total_s,
)
for k, obs in [
    ("male and female", (male, 32, female, 32)),
    ("CAC", (male_c, 24, female_c, 14)),
    ("sporadic", (male - male_c, 8, female - female_c, 18)),
    ("women CAC v sCRC", (female_c, 14, female - female_c, 18)),
    ("men CAC v sCRC", (male_c, 24, male - male_c, 8)),
]:
    event(k, obs)
c, nc = vec(tab3[1]), vec(tab3[4])
print(
    "Table 3 sums, all genes then each gene",
    cv(c + vec(tab3[2])),
    cv(nc + vec(tab3[5])),
)
assert cv(c + vec(tab3[2])) == (21,) * 8 + (20,) and (nc + vec(tab3[5]) == 17).all()
print(
    "Conventional SMAD4 Fisher P using printed cell sum of 20 and header 21",
    rstr([f(0, 20, 1, 17), f(0, 21, 1, 17)]),
)
assert (c[1:] + nc[1:] == cac).all()
print("Table 3 any listed mutation compared with sex analysis", c[0] + nc[0], total_c)
event("Table 3 combined", (c[0], 21, nc[0], 17))
series("Table 3 conventional v nonconventional", names, c[1:], 21, nc[1:], 17)
pos, neg, spos, sneg = [vec(tab4[k]) for k in [1, 3, 6, 8]]
for k, group, size in [(2, pos, 14), (4, neg, 21), (7, spos, 14), (9, sneg, 12)]:
    assert (vec(tab4[k]) + group == size).all()
assert (spos[1:] + sneg[1:] == sp).all()
assert (pos[1:] + neg[1:] <= cac).all()
print(
    "Table 4 any listed mutation compared with sex analysis",
    pos[0] + neg[0],
    total_c,
    spos[0] + sneg[0],
    total_s,
)
print(
    "The three omitted CACs could bring",
    pos[0] + neg[0],
    "to at most",
    pos[0] + neg[0] + 3,
)
print(
    "Mutations among three CACs outside Table 4, eight single gene counts",
    cv(cac - pos[1:] - neg[1:]),
)
# If the sex totals hold, the one missing FBXW7 case must overlap one of the two missing p53 cases.
print(
    "Table 4 combined calls: Fisher two-sided and one-sided compared with reported P=0.191 and 0.720"
)
event("CAC", (pos[0], 14, neg[0], 21))
event("sporadic", (spos[0], 14, sneg[0], 12))
for cancer, a, m, b, t in [
    ("CAC", pos, 14, neg, 21),
    ("sporadic", spos, 14, sneg, 12),
    ("pooled", pos + spos, 28, neg + sneg, 33),
]:
    series("Bacterial positive versus negative " + cancer, names, a[1:], m, b[1:], t)
interacting(
    "Bacterial detection v nondetection within cancer type",
    names,
    [(x, 14, y, 21) for x, y in zip(pos[1:], neg[1:])],
    [(x, 14, y, 12) for x, y in zip(spos[1:], sneg[1:])],
)
event("APC compare CAC versus sporadic among positives", (pos[5], 14, spos[5], 14))
event("APC compare CAC versus sporadic among negatives", (neg[5], 21, sneg[5], 12))
event("APC compare bacterial detection v nondetection in CAC", (pos[5], 14, neg[5], 21))
event(
    "APC compare bacterial detection v nondetection in sporadic",
    (spos[5], 14, sneg[5], 12),
)
print(
    "Reconcile potential Table 3 totals if broader gene list was used: at least",
    c[0] + nc[0] - total_c,
    "extra carriers needed.",
)

# Earlier paper and the direction of conditioning in ref. 33.
pt = tables(article(prior))[0]
base = [r for r in pt if r[0].startswith("Group ")]
q = np.array([[int(r[j]) for j in (2, 4, 5)] for r in base])
print(
    "\nReference 17 descriptive totals. Header, denominator, positives, negatives, percentage",
    pt[2],
)
print(
    "Summing six groups yields",
    cv(q.sum(axis=0)),
    "fraction",
    round(q[:, 1].sum() / q[:, 0].sum(), 7),
)
print(
    "Prior and current bacterial cancer series, counts only",
    q[-2:].tolist(),
    [[35, 14, 21], [26, 14, 12]],
)
print(
    "Sex of previous and current complete CAC cohorts",
    pt[pt.index(base[-2]) + 1][2],
    pt[pt.index(base[-2]) + 5][2],
    females[1],
    males[1],
)
from openpyxl import load_workbook

book = load_workbook(takeda / "crc-23-0179-s01.xlsx", read_only=True, data_only=True)
raw = list(book.active.values)
book.close()
assert "KRAS" in raw[2][3] and "Fn" in raw[2][7]
raw = raw[3:307]
assert len({r[0] for r in raw}) == 304
print("Reference 33. Within each mutation group versus within each bacterial group")
for lab, col, ix in [("KRAS", 3, 2), ("BRAF", 2, 4)]:
    a, b = [
        sum(r[col] == "yes" and r[7].strip() == v for r in raw)
        for v in ["present", "absent"]
    ]
    p, q = [sum(r[7].strip() == v for r in raw) for v in ["present", "absent"]]
    print(
        lab,
        ht(a, p, b, q),
        rstr(
            [
                100 * a / (a + b),
                100 * b / (a + b),
                100 * a / p,
                100 * b / q,
                f(a, p, b, q),
            ]
        ),
    )
    x = int(pos[ix] + spos[ix])
    y = int(neg[ix] + sneg[ix])
    print("Here", ht(x, 28, y, 33), rstr([100 * x / 28, 100 * y / 33, f(x, 28, y, 33)]))
    print(
        "Test equality of crude ORs across studies, exact conditional",
        rstr([exact_pair((a, p, b, q), (x, 28, y, 33))[2]]),
    )
gt = [r for r in raw if r[3] == "yes" and r[4].strip() == "GATGGC"]
print(
    "KRAS G12D in Takeda S1 column E",
    len(gt),
    len(raw),
    sum(r[7].strip() == "present" for r in gt),
    "bacterial positive",
)
assert len(gt) * 38 == 5 * len(raw)
print(
    "Rates in this CAC series and all of Takeda happen to match. Takeda does not split cases by prior colitis."
)
print("P of no G12D among 26 at a rate of 40/304", ((304 - 40) / 304) ** 26)

# Exact common-effect uncertainty and a check independent of the formula for the interaction.
from scipy.optimize import brentq


def common_limits(t1, t2):
    w = Counter()
    for i, u in weights(t1[1], t1[3], t1[0] + t1[2]).items():
        for j, v in weights(t2[1], t2[3], t2[0] + t2[2]).items():
            w[i + j] += u * v
    obs = t1[0] + t2[0]
    support = np.array(sorted(w))
    logs = np.log(np.array([float(w[k]) for k in support]))

    def prob(lr, lo):
        lw = logs + lr * support
        p = np.exp(lw - lw.max())
        p /= p.sum()
        return p[support >= obs if lo else support <= obs].sum() - 0.025

    lower = 0 if obs == support.min() else np.exp(brentq(prob, -35, 35, args=(True,)))
    upper = (
        np.inf if obs == support.max() else np.exp(brentq(prob, -35, 35, args=(False,)))
    )
    return lower, upper


print("\nExact equal-tail 95 percent common odds ratio limits by cancer class")
for j, lab in enumerate(names, 1):
    aa = (int(pos[j]), 14, int(neg[j]), 21)
    bb = (int(spos[j]), 14, int(sneg[j]), 12)
    print(lab, rstr(common_limits(aa, bb)))
# Sex difference in cancer odds given a gene, conditional on joint totals in each gene stratum,
# yields the same exact no-three-way-interaction test after interchanging the stratifiers.
for j, lab in enumerate(names):
    a, b, u, v = map(int, (sf[j], cf[j], sm[j], cm[j]))
    direct = exact_pair((a, 18, b, 14), (u, 8, v, 24))[2]
    # Treat women vs men as the rows instead, stratifying by cancer class.
    alt = exact_pair((a, 18, u, 8), (b, 14, v, 24))[2]
    assert abs(direct - alt) < 1e-10, lab
print(
    "Interaction cross-check passes after exchanging the stratifiers for all eight genes."
)
print(
    "Largest two-sided P after reclassifying one binary call in each or either arm, exploratory"
)
for name, x, m, y, n in [
    ("APC", 3, 38, 14, 26),
    ("ATM histology", 6, 21, 0, 17),
    ("PIK3CA", 2, 38, 7, 26),
    ("G12D carriers", 5, 11, 0, 11),
]:
    print(
        name,
        rstr(
            [
                max(
                    f(i, m, j, n)
                    for i in range(max(0, x - 1), min(m, x + 1) + 1)
                    for j in range(max(0, y - 1), min(n, y + 1) + 1)
                    if abs(i - x) + abs(j - y) <= limit
                )
                for limit in [1, 2]
            ]
        ),
    )
print(
    "Fraction of carriers and fraction of all cancer samples with a codon 13 change",
    rstr([5 / 22, 5 / 64]),
)
print("Independent denominator check from the sex and morphology counts")
print(
    "If rows measure the same endpoint, unmutated CACs in the whole series cannot be fewer than in the subset:",
    int(38 - c[0] - nc[0]),
    "vs",
    int(35 - pos[0] - neg[0]),
)
print(
    "Eight-gene overlap: number of missing CACs with any mutation must be between",
    max(cac - pos[1:] - neg[1:]),
    "and",
    sum(cac - pos[1:] - neg[1:]),
)
print(
    "Same 35 CACs. Contingency coefficient and absolute phi for any mutation and bacterial detection"
)
chi = st.chi2_contingency(ht(10, 14, 19, 21), correction=False).statistic
print(rstr([sqrt(chi / (35 + chi)), sqrt(chi / 35)]))


# The rounded sex-by-bacterial-status tests contain enough information to constrain a sensitivity analysis.
def feasible(n, female_total, positive, coef, p):
    pairs = []
    for women in female_total:
        for both in weights(women, n - women, positive):
            tab = ht(both, women, positive - both, n - women)
            chi = st.chi2_contingency(tab, correction=False)
            if (
                abs(sqrt(chi.statistic / (chi.statistic + n)) - coef) < 0.0005
                and abs(chi.pvalue - p) < 0.0005
            ):
                pairs.append((women, both))
    return pairs


print(
    "Sex and bacterial test margins compatible with the rounded contingency C and Pearson P"
)
csex = feasible(35, range(11, 15), 14, 0.024, 0.886)
ssex = feasible(26, [18], 14, 0.214, 0.265)
print("Possible margin pairs per class", len(csex), len(ssex))
assert csex == [(13, 5)] and ssex == [(18, 11)]


def joint_cases(female_cases, male_cases, miss, nw, nm, pw, pm, poscases, missw, missm):
    for wloss in range(missw + 1):
        mloss = miss - wloss
        if not 0 <= mloss <= missm:
            continue
        wtot = female_cases - wloss
        mtot = male_cases - mloss
        for wp in weights(pw, nw - pw, wtot):
            mp = poscases - wp
            if mp in weights(pm, nm - pm, mtot):
                yield [(wp, pw, wtot - wp, nw - pw), (mp, pm, mtot - mp, nm - pm)]


def multistrata(tabs):
    dist = Counter({0: 1})
    for a, m, b, n in tabs:
        d2 = Counter()
        for k1, h1 in dist.items():
            for k2, h2 in weights(m, n, a + b).items():
                d2[k1 + k2] += h1 * h2
        dist = d2
    s = sum(i[0] for i in tabs)
    p = sum(x for x in dist.values() if x <= dist[s]) / sum(dist.values())
    up = sum(a * (n - b) / (m + n) for a, m, b, n in tabs)
    down = sum((m - a) * b / (m + n) for a, m, b, n in tabs)
    return up / down if down else float("inf"), p


print(
    "Sensitivity for each gene separately. Compatible tables by sex and cancer class, min/max MH odds ratio, min/max exact P"
)
for j, name in enumerate(names):
    missing = int(cac[j] - pos[j + 1] - neg[j + 1])
    ca = list(
        joint_cases(
            int(cf[j]), int(cm[j]), missing, 13, 22, 5, 9, int(pos[j + 1]), 1, 2
        )
    )
    spc = list(
        joint_cases(int(sf[j]), int(sm[j]), 0, 18, 8, 11, 3, int(spos[j + 1]), 0, 0)
    )
    vals = [multistrata(a + b) for a, b in itertools.product(ca, spc)]
    assert vals
    ratios, prob = zip(*vals)
    print(name, len(vals), rstr([min(ratios), max(ratios), min(prob), max(prob)]))

# Joint feasibility without constructing or exporting any individual records.
# Integer variables count possible profiles per aggregate cell. Morphology applies only to CAC.
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


def panel_bounds(is_cac, use_sex_constraints):
    demands = [5, 2, 2, 2] if is_cac else [4, 3, 3, 2, 2]
    parent = [1, 0, 0, None] if is_cac else [4, 1, 0, 2, 6]
    n_all = 38 if is_cac else 26
    ns = [14, 24] if is_cac else [18, 8]
    totals = [[14, 21, 3], [14, 12]][0 if is_cac else 1]
    gene_sex = [cf, cm] if is_cac else [sf, sm]
    gene_fn = [pos, neg] if is_cac else [spos, sneg]
    any_sex = [10, 21] if is_cac else [16, 8]
    status = range(len(totals))
    morph = range(2 if is_cac else 1)
    sexstatus = [[5, 8, 1], [9, 13, 2]] if is_cac else [[11, 7], [3, 5]]
    profiles = np.array(list(itertools.product((0, 1), repeat=8)), int)
    kinds = []
    for x, y, z in itertools.product(range(2), status, morph):
        for q in profiles:
            if (q > gene_sex[x]).any():
                continue
            if y < 2 and (q > gene_fn[y][1:]).any():
                continue
            if is_cac and (q > [c, nc][z][1:]).any():
                continue
            for flags in itertools.product(
                *[(0, 1) if i is None or q[i] else (0,) for i in parent]
            ):
                # The two TP53 alterations need not be combined to attain either bound.
                if is_cac and flags[1] + flags[2] > 1:
                    continue
                kinds.append(
                    [
                        x,
                        y,
                        z,
                        int(q.any()),
                        *q,
                        int(any(flags)),
                        int(any(flags[:3])),
                        int(q.any() or (is_cac and flags[-1])),
                        *flags,
                    ]
                )
    dims = np.array(kinds, dtype=int)
    rows = []
    low = []
    high = []

    def require(row, count, maxcount=None):
        rows.append(row)
        low.append(count)
        high.append(count if maxcount is None else maxcount)

    for sex in [0, 1]:
        mask = dims[:, 0] == sex
        require(mask, ns[sex])
        require(mask * dims[:, 3], any_sex[sex])
        for i, val in enumerate(gene_sex[sex]):
            require(mask * dims[:, 4 + i], val)
        if use_sex_constraints:
            for y in status:
                require(mask * (dims[:, 1] == y), sexstatus[sex][y])
    for y in status:
        mask = dims[:, 1] == y
        require(mask, totals[y])
        if y < 2:
            for i, val in enumerate(gene_fn[y]):
                require(mask * dims[:, 3 + i], val)
    if is_cac:
        for z, q, n0 in [(0, c, 21), (1, nc, 17)]:
            mask = dims[:, 2] == z
            require(mask, n0)
            for i, val in enumerate(q[1:]):
                require(mask * dims[:, 4 + i], val)
            # T3 any is allowed to cover more genes. It must then contain the eight-gene union.
            require(mask * dims[:, 14], 0, int(q[0]))
    for i, number in enumerate(demands):
        require(dims[:, 15 + i], number)
    A = csr_matrix(np.array(rows, dtype=float))

    def possible(count, col):
        # Integer feasibility at a theoretical endpoint gives a constructive bound.
        result = milp(
            np.zeros(len(kinds)),
            integrality=1,
            bounds=Bounds(0, n_all),
            constraints=[
                LinearConstraint(A, low, high),
                LinearConstraint(dims[:, col], count, count),
            ],
        )
        assert result.success
        v = np.rint(result.x).astype(int)
        assert (
            np.all(v >= 0)
            and np.all(A @ v >= np.array(low))
            and np.all(A @ v <= np.array(high))
            and v.sum() == n_all
        )
        assert v @ dims[:, col] == count

    for col, terms in [(12, demands)] + ([] if is_cac else [(13, demands[:3])]):
        lo, hi = max(terms), sum(terms)
        possible(lo, col)
        possible(hi, col)
        print(
            "Feasible panel extremes with inferred margins, CAC",
            is_cac,
            "number of variants",
            len(terms),
            lo,
            hi,
        )


for is_cac in [True, False]:
    panel_bounds(is_cac, True)
for total in (9, 21, 25):
    print("Pooled panel coverage", total, 64, round(100 * total / 64, 3))


# Discard both reported correlation pairs and vary sex by test status as widely as the tables allow.
# Each gene is bounded separately. Joint consideration of all genes could narrow these ranges.
def wider_range(idx):
    pools = []
    for case in (True, False):
        women0 = 14 if case else 18
        men0 = 24 if case else 8
        lost = 3 if case else 0
        vals = set()
        female_gene = int((cf if case else sf)[idx])
        male_gene = int((cm if case else sm)[idx])
        lost_calls = int((cac - pos[1:] - neg[1:])[idx]) if case else 0
        keep = int((pos if case else spos)[idx + 1])
        for lost_f in range(lost + 1):
            nw = women0 - lost_f
            nm = men0 - (lost - lost_f)
            for fp in weights(nw, nm, 14):
                for tt in joint_cases(
                    female_gene,
                    male_gene,
                    lost_calls,
                    nw,
                    nm,
                    fp,
                    14 - fp,
                    keep,
                    lost_f,
                    lost - lost_f,
                ):
                    vals.add(tuple(tt))
        pools.append(vals)
    vals = [multistrata(a + b)[1] for a, b in itertools.product(*pools)]
    return len(vals), min(vals), max(vals)


for lab in ("BRAF", "PIK3CA", "APC"):
    print(
        "Without sex correlation constraints", lab, rstr(wider_range(names.index(lab)))
    )
print("Eight-gene Holm sensitivity after cancer and inferred sex stratification")
svals = []
for j in range(8):
    rec = []
    cpos = int(pos[j + 1])
    snpos = int(spos[j + 1])
    for ca, sc in itertools.product(
        joint_cases(
            int(cf[j]),
            int(cm[j]),
            int(cac[j] - pos[j + 1] - neg[j + 1]),
            13,
            22,
            5,
            9,
            cpos,
            1,
            2,
        ),
        joint_cases(int(sf[j]), int(sm[j]), 0, 18, 8, 11, 3, snpos, 0, 0),
    ):
        rec.append(multistrata(ca + sc)[1])
    assert max(rec) - min(rec) < 1e-12
    svals.append(rec[0])
print(" ".join(names))
print(rstr(holm(svals)))
