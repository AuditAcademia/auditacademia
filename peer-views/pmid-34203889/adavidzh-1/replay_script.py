"""Kiesewetter et al. 2021, PMID 34203889. Offline study-table and plot audit."""

from pathlib import Path
import sys
from zipfile import ZipFile
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, perm, hypot
from fractions import Fraction
import re
from xml.etree import ElementTree as ET
import fitz
import numpy as np
from scipy import stats as st, ndimage

base = Path(sys.argv[1])
paper = fitz.open(base / "article.pdf")
tree = ET.parse(base / "article.xml")
tbl = [
    [[" ".join(" ".join(c.itertext()).split()) for c in r] for r in t.iter("tr")]
    for t in tree.iter("table")
]


def picture(i, w):
    (ref,) = [z[0] for z in paper[i - 1].get_images() if z[2] == w]
    pix = fitz.Pixmap(paper, ref)
    assert pix.n == 3
    return (
        np.frombuffer(pix.samples, dtype=np.uint8)
        .reshape(pix.height, pix.width, 3)
        .astype(float)
    )


def table(a, n, b, m):
    return [[a, n - a], [b, m - b]]


def fisher(*q):
    return float(st.fisher_exact(table(*q), alternative="two-sided").pvalue)


def compare(desc, a, n, b, m):
    pp = a / n
    qq = b / m
    u = st.binomtest(a, n).proportion_ci(method="wilson")
    v = st.binomtest(b, m).proportion_ci(method="wilson")
    ci = [
        round(100 * x, 5)
        for x in (
            pp - qq,
            pp - qq - hypot(pp - u.low, v.high - qq),
            pp - qq + hypot(u.high - pp, qq - v.low),
        )
    ]
    print(
        desc,
        f"{a}/{n} vs {b}/{m}, Fisher {fisher(a, n, b, m):.8g}, difference and 95% Newcombe limits in percentage points",
        *ci,
    )


print("Supplementary Table 1. Count each record once, then count the cases separately.")
with ZipFile(base / "cancers-13-02993-s001.zip") as archive:
    assert archive.namelist() == ["cancers-1245918-supplementary.pdf"]
    sup = fitz.open(stream=archive.read(archive.namelist()[0]), filetype="pdf")
people = defaultdict(set)
by_id = defaultdict(set)
by_variant = defaultdict(list)
counts = Counter()
records = []
for j, page in enumerate(sup, 1):
    for row in " ".join(page.get_text().split()).split("HP_GA_")[1:]:
        s, v, g, a = row.split()[:4]
        i = int(s)
        records.append((i, g, v, a, j))
        people[g].add(i)
        by_id[i].add((g, v))
        by_variant[(g, v)].append(i)
        counts[(i, g)] += 1
        if not a.startswith(g + ":"):
            print("Transcript field prefix, sample gene page", i, g, j, a.split(":")[0])
assert len(records) == len(set((i, g, v) for i, g, v, a, j in records)) == 67
print(
    "records, mutation-positive IDs, genes, ID-by-gene cells, distinct variants",
    len(records),
    len(by_id),
    len(people),
    len(counts),
    len(by_variant),
)
print("double hits", sorted(k for k, v in counts.items() if v > 1))
for g in sorted(people):
    print(g, sorted(people[g]), "entries", sum(counts[i, g] for i in people[g]))
print(
    "TNFAIP3 frameshift deletion rows, IDs",
    [
        (i, j)
        for i, g, v, a, j in records
        if g == "TNFAIP3" and v.endswith(">-") and a.endswith("fs")
    ],
)
print("Figure 1")
p6 = paper[5]
gene_order = p6.get_text().split("25%")[1].split("Figure 1.")[0].split()
(bars,) = [
    s["items"] for s in p6.get_drawings() if len(s["items"]) == 28 and s["type"] == "f"
]
extent = 312.69 - 151.35
bar_counts = [round(35 * 0.25 * r.height / extent) for _, r, k in bars]
print("Axis conversion 28 bars", bar_counts)
assert set(gene_order) == set(people)
assert bar_counts == [len(people[k]) for k in gene_order]
print(
    "Figure 2. Markers at the published protein positions. Repeated C590 has one elevated marker for two observations."
)
f2 = picture(7, 833)
# x for positions 0, last. y row through marker centers. Check marker colors and symmetry against S1.
for g, x0, x1, length, y in [
    ("TNFAIP3", 4, 803, 790, 62),
    ("NOTCH1", 10, 801, 2555, 206),
    ("KMT2D", 5, 808, 5537, 367),
    ("CREBBP", 11, 803, 2442, 555),
]:
    observed = Counter()
    for i, g1, v, a, j in records:
        if g != g1:
            continue
        pos = int(re.search(r"p\.[A-Z]?(\d+)", a)[1])
        observed[pos] += 1
        x = round(x0 + (x1 - x0) * pos / length)
        yy = 43 if g == "TNFAIP3" and pos == 590 else y
        pix = f2[yy - 2 : yy + 3, x - 3 : x + 4, :].reshape(-1, 3)
        rg, gg, bb = pix.T
        color = (
            "black"
            if a.endswith(("fs", "X"))
            else "brown"
            if a.endswith("del")
            else "green"
        )
        if color == "black":
            hit = np.sum(pix.max(axis=1) < 80)
        if color == "green":
            hit = np.sum((gg - rg > 55) & (gg - bb > 55))
        if color == "brown":
            hit = np.sum((rg - gg > 50) & (rg - bb > 50))
        assert hit >= 2, (g, x, pos, color, hit)
    print(g, sorted(observed.items()))
print(
    "Figure 3. Header and gene labels read in order from the PDF. Fill and black star read from the embedded image."
)
ids = [
    20,
    19,
    5,
    21,
    10,
    26,
    30,
    31,
    11,
    14,
    16,
    3,
    34,
    7,
    4,
    39,
    32,
    36,
    33,
    25,
    27,
    28,
    9,
    29,
    18,
    8,
    24,
    22,
    37,
    17,
    2,
    12,
    13,
    15,
    38,
]
genes = "TNFAIP3 CARD11 MAP3K14 CD79B MYD88 KLHL6 TNIP1 TRAF3 CPNE1 NOTCH1 NOTCH2 KMT2D CREBBP ARID1A TET2 ATM TP53 REV3L BRCA2 CXCR5 CCR5 CCR3 ADGRE5 S1PR1 GPR155 GPR35 P2RY8 SUCNR1".split()
assert len(set(ids)) == 35 and set(genes) == set(people)
f3 = picture(7, 1152)
actual = Counter()
trans = [set(), set()]
for row, g in enumerate(["MALT1", "IGH"] + genes):
    for col, n in enumerate(ids):
        x = round(87.2 + 21.74 * (col + 0.5))
        y = round(30.6 + 18.04 * row + 9)
        rect = f3[y - 7 : y + 7, x - 8 : x + 8]
        med = np.median(rect, axis=(0, 1))
        if row < 2:
            if max(med) < 51:
                trans[row].add(n)
        elif min(med) < 249:
            actual[n, g] = 1 + int(np.sum(rect.max(2) < 90) > 15)
assert actual == counts, (actual - counts, counts - actual)
print(
    "28 by 35 tested cells",
    len(genes) * len(ids),
    "filled",
    len(actual),
    "records including stars",
    sum(actual.values()),
)
print("records per ID", sorted((i, len(by_id[i])) for i in ids))
print(
    "mean,range",
    len(records) / len(ids),
    min(map(len, by_id.values())),
    max(map(len, by_id.values())),
)
M, H = trans
sig = genes[:9].copy()
sig.remove("KLHL6")
nf = set.union(*(people[g] for g in sig))
assert nf == set.union(*(people[g] for g in genes[:9]))
U = set(ids)
R = M | H
A = R | nf
blank = U - R
for label, subset in [
    ("MALT1", M),
    ("IGH", H),
    ("NF mutation", nf),
    ("both NF and MALT1", nf & M),
    ("both NF and IGH", nf & H),
    ("NF or MALT1", nf | M),
    ("any of three", A),
    ("no mark in these rows", U - A),
    ("no entry anywhere", U - set(k for k in U if by_id[k]) - R),
]:
    print(label, len(subset), round(len(subset) * 100 / 35, 2), sorted(subset))
assert (
    len(nf) == 14 and len(M) == 11 and len(H) == 9 and len(nf & H) == 4 and len(A) == 30
)
print(
    "Any sequence call, events vs patients",
    len(records),
    sum(bool(by_id[i]) for i in ids),
)
print(
    "IGH split counts if only MALT1 negatives without insufficient material were assayed"
)
for n, m, h, assessed in [(57, 22, 12, 51), (35, 11, 9, 32)]:
    print(
        "patients",
        n,
        "MALT1 positive",
        m,
        "IGH positive",
        h,
        "positive among observed classification",
        h / assessed,
        "among eligible tests",
        h / (assessed - m),
        "out of all",
        h / n,
    )
print(
    "Full series observed union",
    22 + 12 + len(nf - R),
    "out of",
    57,
    "unsequenced translocation positives",
    34 - len(R),
)
print("Distinct locus and allele strings repeated across patients")
repeated = [
    (g, v, sorted(group)) for (g, v), group in by_variant.items() if len(group) > 1
]
print("recurrent groups", [(g, pair) for g, v, pair in repeated])
print(
    "shared variants for all pairs",
    sorted(Counter(len(by_id[i] & by_id[j]) for i, j in combinations(ids, 2)).items()),
)
print(
    "differences in genes between 9 and 28", sorted(g for g, v in by_id[9] ^ by_id[28])
)
assert len(repeated) == 3 and all(t[-1] == [9, 28] for t in repeated)

# Exploratory concentration, conditional on three duplicated labels, with no within-patient duplicates.
# Each person has their observed number of slots. Within their slots assign an ordered subset
# of the three distinct repeated labels. Empty slots go to singletons, which cancel.
dp = Counter({(0, 0, 0): 1})
for i in ids:
    m = len(by_id[i])
    new = Counter()
    for state, w in dp.items():
        for inc in product((0, 1), repeat=3):
            if sum(inc) > m:
                continue
            k = tuple(x + y for x, y in zip(state, inc))
            if max(k) <= 2:
                new[k] += w * perm(m, sum(inc))
    dp = new
total = dp[(2, 2, 2)]
num = sum(
    perm(len(by_id[i]), 3) * perm(len(by_id[j]), 3) for i, j in combinations(ids, 2)
)
print(
    "Exploratory shared pair, uniform patient pair, 3 repeated labels",
    1 / comb(len(ids), 2) ** 2,
)
print("Slots fixed, favorable, total, ratio", num, total, num / total)
# Stronger conditioning. Keep the gene in each patient slot and permute exact identities within gene.
dist = []
for g, v, pair in repeated:
    pairs = Counter(
        tuple(sorted((i, j)))
        for i, j in combinations([s for s, gg, vv, a, k in records if g == gg], 2)
        if i != j
    )
    dist.append(pairs)
    print(
        "within-gene pair slots",
        g,
        sum(pairs.values()),
        "observed pair weight",
        pairs[9, 28],
    )
pr = sum(
    Fraction(d1[k], sum(d1.values()))
    * Fraction(d2[k], sum(d2.values()))
    * Fraction(d3[k], sum(d3.values()))
    for d1, d2, d3 in [dist]
    for k in d1
)
print("Same pair, conditional on every gene slot", pr, float(pr))
print("Neither allocation model is a test of specimen identity.")
for rm in (set(), {9}, {28}, {9, 28}):
    pop = U - rm
    print(
        "omit",
        sorted(rm),
        "n",
        len(pop),
        "NF mutations",
        len(nf & pop),
        "combined NF",
        len(A & pop),
        "MAP3K14",
        len(people["MAP3K14"] & pop),
        "NOTCH2",
        len(people["NOTCH2"] & pop),
    )
    compare(
        "MALT1 by NF mutation",
        len(nf & M & pop),
        len(M & pop),
        len((nf - M) & pop),
        len(pop - M),
    )
    print(
        "MAP3K14 complete case, assume all omitted are in the 12 negatives",
        fisher(0, 20, len(people["MAP3K14"] & pop), 12 - len(rm)),
    )
print(
    "One-sided Fisher doubled, full MALT1 comparison",
    2 * st.fisher_exact(table(0, 11, 14, 24), alternative="less").pvalue,
)
print("All assignments of three missing IGH among 15 unmarked samples in Figure 3")
ab = Counter()
pair_ok = []
for trio in combinations(sorted(blank), 3):
    neg = blank - set(trio)
    x = len(people["MAP3K14"] & neg)
    y = len(people["TNFAIP3"] & neg)
    a = fisher(len(people["MAP3K14"] & R), len(R), x, len(neg))
    b = fisher(len(people["TNFAIP3"] & R), len(R), y, len(neg))
    ab[(x, y, round(a, 6), round(b, 6))] += 1
    if round(a, 2) == 0.04 and round(b, 2) == 0.07:
        pair_ok.append((trio, len(A - set(trio))))
print(
    "MAP3K14, TNFAIP3 among negatives, two Fisher P values and ways", sorted(ab.items())
)
print(
    "ways matching both labels",
    len(pair_ok),
    "of",
    sum(ab.values()),
    "combined findings in 32 among matches",
    sorted(Counter(v for k, v in pair_ok).items()),
)
compare("MAP3K14 ignoring missing calls", 0, 20, 3, 15)
compare("TNFAIP3 ignoring missing calls", 2, 20, 6, 15)
print("Table 1 and Table 2 checks")
for j, tb in enumerate(tbl):
    for i, row in enumerate(tb):
        if i == 0:
            continue
        for z, c in enumerate(row[1:], 1):
            for pc, n, den in re.findall(r"([\d.]+)%\s*\((\d+)/(\d+)", c):
                a, b = int(n), int(den)
                if abs(100 * a / b - float(pc)) > (0.05 if "." in pc else 0.5) + 1e-9:
                    print(
                        "percentage mismatch",
                        j + 1,
                        i,
                        row[0],
                        z,
                        pc,
                        a,
                        b,
                        round(100 * a / b, 2),
                    )


def extract(t):
    return tuple(int(v) for v in re.search(r"(\d+)/(\d+)", t).groups())


checks = [
    [extract(tbl[0][i][col])[0] if "/" in tbl[0][i][col] else 0 for i in range(5, 9)]
    for col in [1, 2]
]
print("Additional test counts", checks)
assert checks == [[32, 20, 4, 2], [17, 15, 1, 0]]


# Independent binary test flags. With margins c_i, any non-empty union between max(c_i)
# and min(n,sum(c_i)) is feasible. The union over 57 tested at least twice must be 52.
def sizes(n, ar):
    return range(max(ar), min(n, sum(ar)) + 1)


histonly = sorted(
    35 - n
    for n in sizes(35, checks[1])
    if 52 - n in sizes(22, [a - b for a, b in zip(*checks)])
)
print("Possible histology alone in the 35", histonly)
for k in histonly:
    for label, pos in [("NF", len(nf)), ("combined", len(A))]:
        print(
            k,
            label,
            "positive count if histology alone excluded",
            max(0, pos - k),
            min(pos, 35 - k),
            "of",
            35 - k,
        )
print("Stage grouping. I and II vs IV in table and localized vs disseminated in prose")
print(
    "all",
    [extract(tbl[0][i][1])[0] for i in [10, 11, 12]],
    "sequenced",
    [extract(tbl[0][i][2])[0] for i in [10, 11, 12]],
)
for g, a, b in [("CXCR5", 1, 2), ("TNFAIP3", 8, 0), ("CREBBP", 3, 2)]:
    compare(g, a, 30, b, 5)
    for m in [0, 1]:
        if m <= a:
            compare(g + f" if moved case had marker={m}", a - m, 29, b + m, 6)
compare("One way to recover MALT1 stage result", 15, 45, 7, 12)
print("All integer denominators reproducing 58% and 33% with P .18, 22 of 57 total")
print(
    [
        (a, n, 22 - a, 57 - n)
        for n in range(1, 57)
        for a in range(max(0, n - 35), min(n, 22) + 1)
        if round(a / n * 100) == 58
        and round(100 * (22 - a) / (57 - n)) == 33
        and round(fisher(a, n, 22 - a, 57 - n), 2) == 0.18
    ]
)
print(
    "CXCR5 after a conservative three-test Bonferroni sensitivity",
    min(1, 3 * fisher(1, 30, 2, 5)),
)
print("Treatment outcomes from Table 2")
for row in (1, 6, 11, 16, 21, 24, 27):
    print(
        " ".join(tbl[1][row]),
        [v[-1] for v in tbl[1][row + 1 : row + (5 if row <= 16 else 3)]],
    )
compare("Response by treatment", 37, 44, 2, 9)
print("16/41 and 16/55, complete remission", 16 / 41, 16 / 55)
for z in (0, 1):
    compare(
        "Sensitivity moving azithromycin, response " + str(z), 37 - z, 43, 2 + z, 10
    )
print("Sequence panel coverage by first-line group")
compare("Systemic versus eradication group", 25, 44, 8, 9)
for s, c in [
    ("9 antibiotic recipients, sequence variant in eight sequenced patients", 14),
    (
        "9 antibiotic recipients, combined genetic endpoint in eight sequenced patients",
        30,
    ),
]:
    print(s, max(0, 8 + c - 35), min(8, c))
print(
    "Confirmed negative by at least two methods in antibiotic group, count bounds",
    9 - 5,
    9,
)
print("Confirmed negative responders among them, count bounds", max(0, 2 - 5), 2)
compare("Closest counts to prose relapse 43% vs 77%", 19, 44, 7, 9)
compare("Event counts inferred from PFS steps", 18, 44, 8, 9)
print("Two-group Pearson, with and without continuity correction")
for zz in [True, False]:
    print(zz, st.chi2_contingency(table(19, 44, 7, 9), correction=zz).pvalue)
print("Image coordinates of Figures 4 and 5")


# Pixel distances are relative to embedded images. Show the measured curve plateaux.
def height(im, y, left, right):
    r, g, b = im[y - 3 : y + 4, left:right].transpose(2, 0, 1)
    w = 255 - (r + g + b) / 3
    w[(w < 18) | (g - r < 12) | (b - r < 13)] = 0
    density = w.sum(1)
    return float(y + np.arange(-3, 4) @ density / density.sum())


f4 = picture(9, 1272)
f5 = picture(10, 621)
ass = [
    (41, 80, 103),
    (46, 105, 108),
    (66, 111, 117),
    (81, 125, 132),
    (97, 136, 151),
    (103, 153, 160),
    (108, 162, 168),
    (136, 180, 184),
    (142, 186, 193),
    (153, 198, 209),
    (159, 211, 258),
    (165, 260, 313),
    (172, 315, 360),
    (182, 363, 430),
    (193, 433, 618),
]
bs = [
    (40, 717, 740),
    (71, 748, 753),
    (84, 762, 768),
    (90, 773, 787),
    (97, 790, 804),
    (118, 810, 814),
    (126, 816, 821),
    (133, 823, 845),
    (140, 847, 893),
    (148, 897, 996),
    (160, 999, 1066),
    (176, 1069, 1253),
]
gs = [
    (40, 749, 757),
    (74, 760, 769),
    (140, 774, 796),
    (174, 799, 809),
    (207, 812, 829),
    (274, 834, 949),
]

for key, segs in [("overall", ass), ("systemic", bs), ("eradication", gs)]:
    print(
        key,
        [
            (left, right, round(height(f4, y, left, right), 2))
            for y, left, right in segs
        ],
    )
os0 = height(f5, 30, 72, 306)
os1 = height(f5, 38, 309, 610)
print(
    "OS before, after death, estimated 5 y percent",
    os0,
    os1,
    100 - 100 * (os1 - os0) / 264.6,
)
# Center each color in y-strips near the middle of the eight large steps, away from labels.
for center, y in zip(
    [758, 769, 772, 797, 810, 829, 832, 950], [57, 95, 124, 157, 191, 225, 258, 291]
):
    strip = f4[y - 5 : y + 5, center - 2 : center + 3]
    r, g, b = strip.transpose(2, 0, 1)
    m = (b - g < 0.16 * (255 - r)) & (g - r > 15) & (b - r > 15)
    score = (m * (255 - strip.mean(2))).sum(axis=0)
    assert score.max() > 480
    print(
        "eradication vertical step",
        round(center + np.arange(-2, 3) @ score / score.sum(), 2),
        y,
        round(score.max()),
    )
print(
    "Event coordinates digitized in Figure 4. The two early large systemic steps look like two events apiece."
)
# y values use the horizontal bands above where visible. Tight corners/overlap require reading the image.
# (x, S d, E d, y A, y S, y E) in image pixels
events = [
    (740.5, 1, 0, 46.18, 46.4, None),
    (744.6, 2, 0, 56, 58.8, None),
    (746.9, 2, 0, 65.93, 71.11, None),
    (753.5, 1, 0, 71.2, 77.68, None),
    (757.9, 0, 1, 76.4, None, 73.70),
    (760.2, 1, 0, 81.41, 83.84, None),
    (769.4, 0, 1, 86.6, None, 107.2),
    (771.2, 1, 0, 91.7, 90.35, None),
    (771.65, 0, 1, 96.88, None, 140.50),
    (788.0, 1, 0, 102.44, 96.87, None),
    (796.7, 0, 1, 108.13, None, 173.92),
    (804.7, 1, 0, 113.7, 103.8, None),
    (806.65, 1, 0, 119.4, 110.9, None),
    (808.2, 1, 0, 125.0, 117.96, None),
    (809.54, 0, 1, 130.5, None, 207.42),
    (814.7, 1, 0, 136.05, 125.66, None),
    (821.3, 1, 0, 141.96, 132.63, None),
    (829.45, 0, 1, 147.8, None, 240.9),
    (832.46, 0, 1, 153.60, None, 274.32),
    (845.22, 1, 0, 159.37, 139.88, None),
    (894.5, 1, 0, 165.33, 147.48, None),
    (949.8, 0, 1, 172.46, None, 307.75),
    (996.6, 1, 0, 181.58, 159.76, None),
    (1066.25, 1, 0, 193.32, 176.34, None),
]


# Fit both panels simultaneously. Use shapes to infer integer event counts. Heights separated
# by at least several pixels allow at most one integer d at a given risk set within tolerance.
def fitseq(obs, tol=0.5, early=False):
    ma, mb, scale = 41.1, 40.06, 267.75
    # The two watch-and-wait times precede the first step. Two other cases remain until after the last step.
    pool = [(0.0, 1.0, 1.0, 1.0, 44, 9, [], 0.0, 0.0)]
    censor_idx = 3 if early else 4
    for j, (x, sd, ed, a, b, c) in enumerate(obs):
        new = []
        for sse, ka, kb, kc, ns, ne, pp, u, v in pool:
            # One green tick near step 4 and eight equal drops in a group of nine.
            t = 9 if j < censor_idx else (8 if j == censor_idx else ne)
            for s in range(ns, 0, -1):
                h = 2 + s + t
                count = round((a - ma - scale * (1 - ka)) * h / (ka * scale))
                if count < 1:
                    continue
                d, e = (count, 0) if b is not None else (0, count)
                if d > s or e > t:
                    continue
                na = ka * (1 - count / h)
                nb = kb * (1 - d / s)
                nc = kc * (1 - e / t) if t else 0
                da = ma + scale * (1 - na) - a
                db = (mb + scale * (1 - nb) - b) if b is not None else 0
                dc = (mb + scale * (1 - nc) - c) if c is not None else 0
                if max(abs(da), abs(db), abs(dc)) > tol:
                    continue
                p = t / (s + t)
                nu = u + e - count * p
                nv = v + count * p * (1 - p) * (s + t - count) / (s + t - 1)
                new.append(
                    (
                        sse + da**2 + db**2 + dc**2,
                        na,
                        nb,
                        nc,
                        s - d,
                        t - e,
                        pp + [(s, t, d, e)],
                        nu,
                        nv,
                    )
                )
        assert new
        pool = new
    return pool


def swapped(rows):
    copy = rows.copy()
    a, b = rows[7:9]
    copy[7] = (a[0], 0, 1, a[3], None, b[-1])
    copy[8] = (b[0], 1, 0, b[3], a[4], None)
    return copy


for swap in [False, True]:
    for early in [False, True]:
        order = swapped(events) if swap else events
        rr = fitseq(order, early=early)
        zz = st.chi2.sf([u**2 / v for *_, u, v in rr], 1)
        counts = Counter((sum(a[2] for a in z[6]), sum(a[3] for a in z[6])) for z in rr)
        print(
            "reversed close steps, earlier censor",
            swap,
            early,
            "feasible trajectories by event counts",
            sorted(counts.items()),
            "log-rank P range",
            round(min(zz), 8),
            round(max(zz), 8),
            "rounding to .004",
            sum(zz.round(3) == 0.004),
        )
        best = min(rr)
        print(
            "best squared error, log-rank P",
            round(best[0], 4),
            float(st.chi2.sf(best[-2] ** 2 / best[-1], 1)),
        )
        if not swap and not early:
            print(
                "PFS reconstructed systemic and eradication risks, events at each step",
                best[6],
            )
            print("median crossing times in months, all / systemic / eradication")
            print([(x - 716) / 4.235 for x in [996.6, 1066.25, 796.7]])
            print(
                "Final green step and single OS drop relative to curve starts (pixels)",
                949.8 - 716,
                307 - 72,
            )
            print(
                "The curves do not identify the patient or the exact definition of relapse."
            )
            print(
                "No raw survival data or treatment-to-mutation crosswalk in the supplement."
            )
print(
    "Linked source checks. Read citation context in the full articles, not just metadata."
)


def rows(study):
    root = ET.parse(study / "article.xml")
    return [
        [[" ".join("".join(x.itertext()).split()) for x in r] for r in t.iter("tr")]
        for t in root.iter("table")
    ]


base2 = Path(sys.argv[2])
base3 = Path(sys.argv[3])
# Kuo, reference 35. Count initial remissions, not responses to subsequent treatment.
kk = rows(base2)[0]
print(
    "Kuo 2017 patient table by initial response",
    sorted(Counter(s[3] for s in kk[1:]).items()),
)
print("Kuo subgroup with and without a t(11;18) finding by response, abstract")
compare("translocation", 0, 9, 7, 16)
kt = rows(base3)[1]
print("Kim et al., reference 24 of Lv et al. Table 2, initial RT", kt[6])
assert "RTx" in kt[6][0]
print("Kim initial RT, all stages", sum(int(t.split()[0]) for t in kt[6][1:]))
print(
    "Kim stage III and IV, separate subsequent treatment categories",
    kt[3][0],
    kt[3][-1],
    kt[4][0],
    kt[4][-1],
)
# No cross-study pooling. Look for wording about alterations or activation in each linked paper.
for other in sys.argv[4:]:
    folder = Path(other)
    r = ET.parse(folder / "article.xml")
    idsref = {
        ref.get("id")
        for ref in r.iter("ref")
        if "10.3390/cancers13122993" in "".join(ref.itertext()).lower()
    }
    para = [
        " ".join("".join(p.itertext()).split())
        for p in r.iter("p")
        if any(x.get("rid") in idsref for x in p.iter("xref"))
    ]
    print(
        "citation",
        folder.name,
        sorted(idsref),
        "paragraphs",
        len(para),
        "phrases present in citing paragraphs",
        [
            s
            for s in ["86%", "MALT1::IGH", "none of the nine", "radiotherapy"]
            if any(s in p for p in para)
        ],
    )
