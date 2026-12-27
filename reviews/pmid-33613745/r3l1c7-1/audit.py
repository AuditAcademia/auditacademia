"""Check Huangfu et al. (2021) against both supplied forest sheets and source reports.
Binary row = reference, high events, high total, low events, low total.
Survival row = reference, displayed log HR and standard error. See README for layout.
"""

import math, itertools, sys, re, io
from pathlib import Path
from xml.etree import ElementTree as ET
from bs4 import BeautifulSoup
import numpy as np, pymupdf as fitz
from PIL import Image
from scipy.stats import norm, chi2, t as student
from scipy import ndimage
from statsmodels.stats.contingency_tables import StratifiedTable

root, *rest = map(Path, sys.argv[1:])
src = dict(
    zip(
        [
            7,
            8,
            11,
            12,
            13,
            14,
            16,
            18,
            19,
            21,
            "Wang",
            "Huang",
            "Antonacci",
            "Ahmet",
            25,
        ],
        rest,
        strict=True,
    )
)


def xml(d):
    return BeautifulSoup((d / "article.xml").read_bytes(), "xml")


def tb(e):
    return [
        [a.get_text(" ", strip=True) for a in r.select("th,td")] for r in e.select("tr")
    ]


def tables(d):
    return [tb(q) for q in xml(d).select("table-wrap")]


def clean(s):
    return " ".join(s.split())


def pdftext(d):
    return [clean(p.get_text()) for p in fitz.open(d / "article.pdf")]


main = pdftext(root)
supp = fitz.open(root / "jcav12p1583s1.pdf")
assert len(main) == 9 and len(supp) == 2
D = {
    "site": [
        (21, 10, 18, 28, 134),
        (12, 22, 61, 39, 129),
        (14, 69, 204, 115, 389),
        (13, 19, 44, 152, 467),
        (7, 776, 835, 224, 231),
        (18, 98, 187, 52, 93),
        (11, 5, 25, 25, 66),
        (19, 39, 61, 16, 37),
        (15, 42, 118, 7, 34),
        (17, 21, 50, 14, 50),
        (16, 35, 90, 34, 90),
    ],
    "TNM": [
        (21, 15, 17, 93, 134),
        (12, 28, 60, 66, 127),
        (14, 16, 204, 27, 389),
        (13, 23, 44, 272, 467),
        (7, 27, 62, 384, 915),
        (11, 10, 25, 30, 66),
        (15, 73, 118, 16, 34),
        (17, 30, 50, 20, 50),
        (16, 48, 90, 37, 90),
    ],
    "T": [
        (21, 14, 18, 85, 134),
        (14, 195, 204, 345, 389),
        (7, 52, 61, 625, 920),
        (18, 132, 187, 52, 92),
        (11, 22, 25, 62, 66),
        (15, 100, 118, 25, 34),
        (17, 45, 50, 38, 50),
        (16, 75, 90, 61, 90),
    ],
    "N": [
        (14, 170, 204, 333, 389),
        (7, 23, 59, 326, 892),
        (18, 187, 187, 93, 93),
        (11, 10, 25, 30, 66),
        (19, 7, 61, 3, 37),
        (15, 35, 118, 6, 34),
        (17, 27, 50, 18, 50),
        (16, 48, 90, 31, 90),
    ],
    "M": [(18, 49, 187, 13, 93), (17, 13, 50, 7, 50), (16, 5, 90, 3, 90)],
    "grade": [
        (21, 4, 16, 7, 134),
        (7, 19, 67, 88, 1000),
        (18, 51, 187, 23, 93),
        (11, 4, 25, 15, 66),
        (19, 15, 61, 6, 37),
        (15, 23, 117, 3, 35),
        (17, 6, 50, 5, 50),
        (16, 27, 90, 21, 90),
    ],
    "MSI": [
        (21, 8, 18, 13, 134),
        (12, 10, 50, 3, 108),
        (14, 15, 200, 25, 385),
        (13, 9, 44, 32, 467),
        (7, 29, 65, 136, 958),
        (11, 21, 25, 40, 66),
    ],
    "KRAS": [
        (12, 17, 35, 30, 87),
        (14, 67, 207, 102, 388),
        (13, 14, 44, 143, 467),
        (7, 24, 62, 399, 927),
        (11, 14, 24, 36, 66),
        (17, 25, 49, 13, 48),
    ],
    "BRAF": [
        (21, 5, 19, 6, 132),
        (12, 4, 35, 6, 87),
        (14, 4, 204, 15, 389),
        (13, 6, 44, 22, 467),
        (7, 21, 66, 144, 965),
        (11, 1, 25, 6, 66),
    ],
    "MLH1": [(21, 8, 15, 109, 119), (7, 25, 62, 109, 916), (17, 4, 49, 5, 50)],
    "PIK3CA": [(12, 4, 35, 9, 87), (13, 7, 44, 53, 467), (7, 11, 63, 146, 907)],
}
# Fig 2B contains the CSS studies. 2C contains DFS. Follow the text for endpoint names.
H = {
    "OS": [
        (21, 1.22190377, 0.56666349),
        (12, 0.30133511, 0.20895092),
        (8, 0.458458, 0.68874618),
        (20, 0.3120042, 0.24269476),
        (7, 0.25586514, 0.10475193),
        (11, 0.52550842, 0.51422424),
        (15, 0.61371483, 0.45678529),
        (17, 0.38335926, 0.47957915),
        (16, 0.68199271, 0.35193364),
    ],
    "CSS": [
        (21, 1.10416759, 0.60791142),
        (7, 0.69445424, 0.23259936),
        (18, 0.56631507, 0.22308474),
    ],
    "DFS": [
        (8, 0.61581798, 0.68423434),
        (20, -0.11274384, 0.98622414),
        (14, 0.44188758, 0.27310947),
        (18, 0.5923085, 0.20959878),
        (16, 0.5791616, 0.3089332),
    ],
}
# Check subtotals, including the uninformative all-event stratum in S1D.
published = [
    (1136, 1693, 706, 1720),
    (270, 670, 945, 2272),
    (635, 753, 1293, 1775),
    (507, 794, 840, 1651),
    (67, 327, 23, 233),
    (149, 613, 168, 1505),
    (92, 402, 249, 2118),
    (161, 421, 723, 1983),
    (41, 393, 199, 2106),
    (37, 126, 223, 1085),
    (22, 142, 208, 1461),
]
for (lab, rows), total in zip(D.items(), published, strict=True):
    assert tuple(np.array(rows)[:, 1:].sum(axis=0)) == total, lab
T = tables(root)
groups = dict(
    zip(
        [11, 7, 12, 13, 14, 15, 16, 17, 18, 19, 8, 20, 21],
        [(int(r[3]), int(r[4])) for r in T[0][3:]],
        strict=True,
    )
)


def groupn(rows):
    return sum(sum(groups[r[0]]) for r in rows)


print(
    "Table 1 high/low/all",
    *np.array(list(groups.values())).sum(axis=0),
    groupn([[j] for j in groups]),
)
print("Results high + low", 1796 + 1894, "Abstract", 3626, "Study count", len(groups))
print(
    "Table 1 with Chen19 25+66, Mima 67+1002, Nosho 44+467, Chen17 61+37 and Bundgaard-Nielsen 99 tumors:",
    3544 - 10 + 85 + 4 + 10 + 10,
)
print(
    "Rows read from S1/S2, Figure 2",
    sum(map(len, D.values())),
    sum(map(len, H.values())),
)
print("Study,Table1 high/low,range across S1 and S2,rows exceeding Table 1")
for j, (h, l) in groups.items():
    used = [(key, u, v) for key, rs in D.items() for i, a, u, c, v in rs if i == j]
    if used:
        print(
            j,
            h,
            l,
            [(min(t), max(t)) for t in zip(*[r[1:] for r in used])],
            [k for k, u, v in used if u > h or v > l],
        )
z = norm.ppf(0.975)


def summary(mu, se):
    return np.array(
        [
            math.exp(mu),
            math.exp(mu - z * se),
            math.exp(mu + z * se),
            2 * norm.sf(abs(mu / se)),
        ]
    )


def pool(x, v, base=None, rand=None):
    w = 1 / v
    df = len(x) - 1
    if base is None:
        base = (np.average(x, weights=w), math.sqrt(1 / sum(w)))
    # MH-centered dispersion and the conventional moment estimate of between-study variance
    Q = sum(w * (x - base[0]) ** 2)
    i2 = max(0.0, (1 - df / Q) * 100) if df and Q > 0 else 0.0
    tau = max(0.0, (Q - df) / (sum(w) - sum(w * w) / sum(w))) if df else 0.0
    if rand is None:
        rand = i2 > 50
    if rand:
        w = 1 / (v + tau)
        mu, se = np.average(x, weights=w), math.sqrt(1 / sum(w))
    else:
        mu, se = base
    return summary(mu, se), [Q, chi2.sf(Q, df) if df else 1.0, i2, tau], w / sum(w)


def binary(rows, rr=False, rand=None):
    ys = [r for r in rows if not (r[1] == r[2] and r[3] == r[4]) and (r[1] or r[3])]
    i, a, u, c, v = np.array(ys, float).T
    b = u - a
    d = v - c
    m = u + v
    assert min(np.r_[a, b, c, d]) > 0
    if rr:
        x = np.log(a / u / (c / v))
        var = 1 / a - 1 / u + 1 / c - 1 / v
        r = a * v / m
        s = c * u / m
        se = math.sqrt(sum(((a + c) * u * v - m * a * c) / m**2) / (sum(r) * sum(s)))
    else:
        x = np.log(a * d / (b * c))
        var = 1 / a + 1 / b + 1 / c + 1 / d
        r = a * d / m
        s = b * c / m
        pr = (a + d) / m
        qt = (b + c) / m
        R = sum(r)
        S = sum(s)
        se = math.sqrt(
            0.5
            * (sum(pr * r) / R**2 + sum(pr * s + qt * r) / (R * S) + sum(qt * s) / S**2)
        )
        independent = StratifiedTable(np.array([[a, b], [c, d]]))
        assert (
            abs(independent.oddsratio_pooled - R / S) < 1e-10
            and abs(independent.logodds_pooled_se - se) < 1e-10
        )
    return pool(x, var, (np.log(sum(r) / sum(s)), se), rand)


def iv(rows, rand=False):
    i, x, s = np.array(rows).T
    return pool(x, s**2, rand=rand)


def fmt(v):
    return " ".join(f"{x:.7g}" for x in v)


def report(label, tup):
    eff, het, w = tup
    print(label, fmt(eff), "|", fmt(het))


def run(k, rs=None, rand=None):
    if rs is None:
        rs = (D | H)[k]
    return (
        binary(rs, k == "MSI", rand)
        if k in D
        else iv(rs, False if rand == None else rand)
    )


def edit(rows, drop=(), **kw):
    return [(i, *kw.get(str(i), vals)) for i, *vals in rows if i not in drop]


def sub(k, f=None, omit=(), rand=None):
    return run(
        k, edit((D | H)[k], omit, **{str(j): t for j, t in (f or {}).items()}), rand
    )


print(
    "Indicator, forest N or Table 1 sum, ratio, 95% limits, P | Q Phet I-squared DL-tau-squared (also computed for fixed fits)"
)
for k, rows in (D | H).items():
    tot = sum(u + v for i, a, u, c, v in rows) if k in D else groupn(rows)
    report(k + " " + str(tot), run(k))
    if k in H:
        print("weights %", fmt(100 * run(k)[2]))
print("Compare S1 and S2 totals to tables 2-3")
for k, r in zip(D, T[1][2:] + T[2][2:], strict=True):
    tr = run(k)
    S = tr[0]
    vals = re.findall(r"\d+\.\d+", r[3])
    print(k, r[2], r[3], f"{S[0]:.2f} ({S[1]:.2f}, {S[2]:.2f})", r[5], round(tr[1][2]))


# Source checks. Preserve zero-based row and column positions for direct comparison.
def ct(r, j):
    return int(re.match(r"(\d+)", r[j].replace(",", "")).group(1))


def cols(rows, jj):
    return [tuple(ct(r, j) for j in jj) for r in rows]


def four(p, n):
    return (p[0], p[0] + n[0], p[1], p[1] + n[1])


def pair(T, i, j, h, l):
    return four(*cols([T[i], T[j]], [h, l]))


def combine(t, i, j):
    def row(r):
        return (ct(r, 4), ct(r, 2) + ct(r, 3))

    return four(row(t[i]), row(t[j]))


def one(k, j):
    return next(tuple(r[1:]) for r in (D | H)[k] if r[0] == j)


mima, bund, kun, oh, wei, yan, chen17, dc = [
    tables(src[j]) for j in [7, 8, 12, 14, 16, 18, 19, 21]
]
nos = tb(
    BeautifulSoup((src[13] / "bpgtables.html").read_bytes(), "html.parser").select(
        "table"
    )[1]
)
ch = pdftext(src[11])[3].replace("ﬁ", "fi")
match = re.search(
    r"KRAS mutation.*?Yes (\d+) \([^)]+\) (\d+) \([^)]+\) No (\d+) \([^)]+\) (\d+) \([^)]+\)",
    ch,
)
a, c, b, d = map(int, match.groups())


def rowidx(T, lbl):
    return next(i for i, r in enumerate(T) if r and r[0].startswith(lbl))


ri = rowidx(nos, "KRAS")
# Yamaoka's Japanese dissertation, Table 1 on PDF pages 5-6, scans. Mutant 25/13,
# wild type 24/35 and three untyped. This is a companion source, not a journal PDF.
assert len(fitz.open(root / "yam-thesis.pdf")) == 20
kr = {
    12: pair(kun[0], 43, 42, 3, 1),
    14: pair(oh[0], 39, 38, 1, 2),
    13: pair(nos, ri + 2, ri + 1, 3, 2),
    7: combine(mima[0], 49, 48),
    11: four((a, c), (b, d)),
    17: four((25, 13), (24, 35)),
}
print("S2B for KRAS (mutants, tested in each group)")
for i, t in kr.items():
    print("Ref", i, one("KRAS", i), "source", t)
assert [i for i, t in kr.items() if t != one("KRAS", i)] == [14, 11]
print("Two independent denominator changes and both orders")
for rr in [[], [11], [14], [11, 14]]:
    report(str(rr), sub("KRAS", {j: kr[j] for j in rr}))
print("Source totals, random effects and fixed 1-row removals")
newk = [(i, *v) for i, v in kr.items()]
print("Column sums", np.sum(newk, axis=0)[1:])
report("random", run("KRAS", newk, True))
for i in kr:
    report("omit " + str(i), sub("KRAS", kr, [i]))


# At most one observation per input in this analysis. Treat the six studies as strata.
def add(cols0):
    return tuple(map(int, np.sum(cols0, axis=0)))


location = cols(mima[0][14:18], [2, 3, 4])
colon = add(location[:3])
rect = location[3]
print("Mima negative, low, high by location", location)


def mrow(x):
    return (x[2], x[0] + x[1])


mis = (sum(colon[:2]), sum(colon), sum(rect[:2]), sum(rect))
assert mis == one("site", 7)
ca = four(mrow(colon), mrow(rect))
right = four(mrow(add(location[:2])), mrow(add(location[2:])))
print("High vs rest by colon and by proximal", ca, right)
for label, tab in [("printed", mis), ("colon", ca), ("proximal", right)]:
    report("Mima alone " + label, binary([(7, *tab)]))
    report("11 rows, retain random " + label, sub("site", {7: tab}, rand=True))
    report("11 rows, I2 rule " + label, sub("site", {7: tab}))
# Restrict further to rows where the right/proximal comparison can be checked.
# Ref 11 includes ascending and transverse. Ref 17 uses dissertation right vs left.
for i, t in [
    (12, (ct(kun[0][18], 3), 61, ct(kun[0][18], 1), 129)),
    (14, pair(oh[0], 8, 9, 1, 2)),
    (19, pair(chen17[0], 8, 9, 2, 1)),
    (21, combine(dc[0], 7, 8)),
]:
    assert one("site", i) == t
assert "Ascending colon 2 " in ch and "Transverse colon 3 " in ch
assert one("site", 18) == pair(yan[1], 10, 9, 3, 2)
assert one("site", 16) == pair(wei[0], 8, 9, 7, 8)
for include in [
    [7, 11, 12, 13, 14, 17, 19, 21],
    [7, 11, 12, 13, 14, 17, 21],
    [11, 12, 13, 14, 17, 19, 21],
]:
    rs = edit(
        D["site"], [r[0] for r in D["site"] if r[0] not in include], **{"7": right}
    )
    print("Location refs", include, "N", sum(u + v for i, a, u, c, v in rs))
    report("proximal", binary(rs))
    report("proximal random", binary(rs, rand=True))
print("Oh stage II and III cohort. Rows with the exact same counts as S1B")
print(oh[0][16:22])
assert pair(oh[0], 21, 20, 1, 2) == one("TNM", 14)
proxy = pair(oh[0], 18, 17, 1, 2)
report("remove Oh", sub("TNM", omit=[14]))
report("substitute pN-positive as proxy", sub("TNM", {14: proxy}))
report(
    "remove Oh and incompatible 0/I vs II-IV grouping in ref 21",
    sub("TNM", omit=[14, 21]),
)
print("de Carvalho grade and clinical stage source rows", dc[0][13:16])
print("MLH1, protein present and absent, then promoter methylation")
pres = combine(dc[0], 26, 27)
neg = combine(dc[0], 27, 26)
assert pres == one("MLH1", 21) and combine(mima[0], 40, 39) == one("MLH1", 7)
for lab, r in [
    ("protein present", pres),
    ("protein absent", neg),
    ("Mima methylation", one("MLH1", 7)),
]:
    print(lab, r, fmt(binary([(1, *r)])[0]))
report("retain methylation only", sub("MLH1", omit=[21]))
report(
    "protein absent hypothetical pooling, NOT equivalent to methylation",
    sub("MLH1", {21: neg}),
)
print("Separate source count fixes preserving the definition of T3/T4 and poor grade")
yt = pair(yan[1], 19, 18, 3, 2)
gd = combine(mima[0], 34, 33)
print("Yan T", one("T", 18), yt, "Mima grade", one("grade", 7), gd)
report("T", sub("T", {18: yt}))
report("grade", sub("grade", {7: gd}))
report("grade Mima amended, leave out refs 15 and 17", sub("grade", {7: gd}, [15, 17]))
report("grade omit Mima", sub("grade", omit=[7]))
print("de Carvalho BRAF source and high-group size", dc[0][23:25], groups[21][0])
# S2A uses RR rather than OR. Verify all six RR inputs. Verify S2E label against all 3 studies.
for key, ref, source in [
    ("MSI", 21, combine(dc[0], 21, 20)),
    ("MSI", 12, pair(kun[0], 39, 38, 3, 1)),
    ("MSI", 14, pair(oh[0], 33, 32, 1, 2)),
    (
        "MSI",
        13,
        pair(nos, rowidx(nos, "MSI status") + 2, rowidx(nos, "MSI status") + 1, 3, 2),
    ),
    ("MSI", 7, combine(mima[0], 37, 36)),
    ("MSI", 11, (21, 25, 40, 66)),
    ("PIK3CA", 12, pair(kun[0], 55, 54, 3, 1)),
    ("PIK3CA", 7, combine(mima[0], 52, 51)),
    (
        "PIK3CA",
        13,
        pair(nos, rowidx(nos, "PIK3CA") + 2, rowidx(nos, "PIK3CA") + 1, 3, 2),
    ),
]:
    assert one(key, ref) == source, (key, ref, source)
assert "High 21 (84.0) 40 (60.6)" in ch
print("MSI RR and PIK3CA counts verified, 6+3. MSI computed as odds ratio instead")
report("MSI OR", binary(D["MSI"]))

# Selection sensitivity. Match Table 4 by effect and CI, without using names to pick a subset.
print(
    "Table 4. Match all three numbers at two decimals using all subsets of stated size"
)
for k, r in zip(["site", "TNM", "T", "N", "OS", "DFS"], T[3][2:], strict=True):
    vals = list(map(float, re.findall(r"\d+\.\d+", r[3])))
    hits = []
    dist = []
    for subset in itertools.combinations((D | H)[k], int(r[1])):
        eff, ht, _ = run(k, subset, r[-1] == "Random")
        n = sum(v + u for i, a, u, c, v in subset) if k in D else groupn(subset)
        tup = ([row[0] for row in subset], n, fmt(eff), fmt(ht[:3]))
        dist.append((float(np.sum((eff[:3] - vals) ** 2)), tup))
        if list(np.round(eff[:3], 2)) == vals:
            hits.append(tup)
    print(
        k,
        len(dist),
        r[2:4],
        len(hits),
        hits if hits else ["nearest by squared ratio and CI differences", min(dist)[1]],
    )
print(
    "KRAS qPCR by Table 1, omit ddPCR Yamaoka. Results paragraph instead lists Chen 2019 as 16S."
)
for om in [[17], [11, 17], [11, 17, 13]]:
    report(str(om), sub("KRAS", kr, om))
print("Q-PCR by Table 1 for every outcome, leave the other rows as plotted")
qp = {ref for ref, row in zip(groups, T[0][3:]) if row[9] == "qPCR"}
print("Table1 references", sorted(qp))
for k, rs in (D | H).items():
    filt = [r for r in rs if r[0] in qp]
    if any(r[1] != r[2] for r in filt):
        report(k + " " + str([r[0] for r in filt]), run(k, filt))
for k in ["OS", "CSS", "DFS"]:
    print(
        k,
        "Table 1 total, count with 1,066 instead of 984",
        groupn(H[k]),
        groupn(H[k]) + 82 * any(r[0] == 7 for r in H[k]),
    )
for k in ["OS", "CSS", "DFS"]:
    for ref, lp, sd in H[k]:
        print("Fig.2", k, ref, fmt(summary(lp, sd)), "w", round(1 / sd**2, 5))
print("Mima mortality table (Table 2)", mima[1][2:5])


def triple(s):
    return tuple(map(float, re.findall(r"\d+\.\d+", s)[:3]))


def hr(t):
    m, lo, hi = t
    return math.log(m), math.log(hi / lo) / (2 * z)


def estimates(t, i, label):
    rec = next(r for r in t if label in r[0])
    return triple(" ".join(rec[i : i + 2]))


sourc = {
    "OS": {
        7: triple(mima[1][4][7]),
        12: triple(kun[1][3][5]),
        21: (2.011, 1.028, 3.937),
        16: estimates(wei[1], 4, "nucleatum"),
    },
    "CSS": {
        7: triple(mima[1][4][4]),
        18: estimates(yan[2], 4, "Fn level"),
        21: (2.255, 1.071, 4.747),
    },
    "DFS": {
        18: estimates(yan[3], 4, "Fn level"),
        16: estimates(wei[2], 4, "nucleatum"),
    },
}
dcpara = clean(xml(src[21]).get_text(" ", strip=True))
assert all(str(v) in dcpara for v in (2.011, 3.937, 2.255, 4.747))
print(
    "Adjusted HR alternatives. Contrasts and adjustment sets differ. They are not a replacement target."
)
for k, refs in sourc.items():
    updates = {j: hr(trip) for j, trip in refs.items()}
    for j, trip in refs.items():
        print(k, j, "adjusted", trip, "plotted", fmt(summary(*one(k, j))))
        report("single substitution", sub(k, {j: hr(trip)}))
    report(k + " replace listed only", sub(k, updates))
    report(k + " restricted to listed", iv([(j, *t) for j, t in updates.items()]))
    for row in H[k]:
        report(k + " omit " + str(row[0]), sub(k, omit=[row[0]]))
# A diagnostic for reading a log HR as an ordinary binary, unweighted Cox estimate.
# At the finite maximum, sum(p_i) = d1 at event times. Information <= sum(p_i(1-p_i))
# <= d1*(1-d1/D). No ties or Breslow, ordinary model-based SE. Adjusting costs information.
# It does not impose this bound on curve reconstruction, an ordinal trend, a weighted
# model, robust SEs, non-Cox estimates, or unreported data.
for k, col in [("OS", 5), ("CSS", 2)]:
    d0, dl, dh = (ct(r, col) for r in mima[1][2:5])
    sd = one(k, 7)[1]
    print(k, "Mima implied information", 1 / sd**2)
    for h, l in [(dh, d0), (dh, d0 + dl), (dh + dl, d0)]:
        print(
            "events",
            h,
            l,
            "information ceiling",
            h * l / (h + l),
            "minimum SE",
            math.sqrt(1 / h + 1 / l),
        )
    if k == "OS":
        v = list(H[k])
        fixed = sub(k, {7: hr(sourc[k][7])})
        print("Mima OS weight plotted and if using Table 2", run(k)[2][4], fixed[2][4])
print("Results text vs Table 1 participant counts", ct(bund[1][1], 1), groups[8])
print(
    "Study selection", sum([53, 11, 4, 9, 121]), 198 + 1 - 94 - 39 - (21 + 28 + 1 + 3)
)

# Table 4: check alternatives suggested by source records and participant totals.
qs = {k: [r for r in rs if r[0] in qp] for k, rs in (D | H).items()}
report("qPCR T using Yan's 93", binary(edit(qs["T"], **{"18": yt})))
report(
    "qPCR site using Mima proximal", binary(edit(qs["site"], **{"7": right}), rand=True)
)
report("qPCR TNM random", binary(qs["TNM"], rand=True))


def invbinary(rs):
    x = []
    v = []
    for _, a, n, c, m in rs:
        b = n - a
        d = m - c
        x.append(math.log(a * d / (b * c)))
        v.append(1 / a + 1 / b + 1 / c + 1 / d)
    return pool(np.array(x), np.array(v), rand=False)


report("qPCR TNM fixed IV", invbinary(qs["TNM"]))
print(
    "qPCR T source N, qPCR OS N using Mima location total, qPCR DFS N + Lee metastatic series",
    sum(r[2] + r[4] for r in qs["T"]) + 1,
    groupn(qs["OS"]) + 82,
    groupn(qs["DFS"]) + 118,
)
print("Others not named in Table 4 but cited in Results")
for k in [
    "KRAS",
    "site",
    "TNM",
    "T",
    "N",
    "M",
    "grade",
    "MSI",
    "BRAF",
    "MLH1",
    "PIK3CA",
    "OS",
    "CSS",
    "DFS",
]:
    rs = (D | H)[k]
    for label, rows in (
        [("original", rs), ("reconciled", newk)] if k == "KRAS" else [("original", rs)]
    ):
        vals = [run(k, [r for r in rows if r[0] != drop[0]])[0] for drop in rows]
        print(
            "omission",
            label,
            k,
            "point min/max, raw P min/max, count P<0.05",
            fmt(
                [
                    min(x[0] for x in vals),
                    max(x[0] for x in vals),
                    min(x[-1] for x in vals),
                    max(x[-1] for x in vals),
                ]
            ),
            sum(x[-1] < 0.05 for x in vals),
            "/",
            len(vals),
        )
# Illustrative multiple-outcome sensitivity, no presumption about prespecification.
ps = np.array([run(k)[0][-1] for k in D])
for start in [6, 0]:
    p = ps[start:].copy()
    for key in ["printed", "denominators reconciled"]:
        if key != "printed":
            p[7 - start] = run("KRAS", newk)[0][-1]
        idx = np.argsort(p)
        holm = np.maximum.accumulate(p[idx] * np.arange(len(p), 0, -1)).clip(0, 1)[
            idx.argsort()
        ]
        print(
            "Holm",
            key,
            len(p),
            "KRAS",
            round(holm[7 - start], 7),
            "retain",
            [k for k, x in zip(list(D)[start:], holm) if x < 0.05],
        )
# Candidate extraction mechanism: source tables vs other papers are not necessarily commensurable.
for name, ref in [
    ("Wang", "ref17"),
    ("Huang", "B40"),
    ("Antonacci", "B44-healthcare-12-02189"),
    ("Ahmet", "B27-medicina-62-01266"),
]:
    soup = xml(src[name])
    r = soup.find("ref", id=ref)
    assert any(
        s.lower() in str(r).lower() for s in ["huangfu", "jca.50111", "33613745"]
    )
    cited = set()
    for x in soup.find_all("xref", rid=ref):
        p = clean(x.find_parent("p").get_text(" ", strip=True))
        for term in [
            "no association between KRAS",
            "chemoresistance",
            "responsible for tumor growth",
            "overall TNM stage",
        ]:
            if term in p:
                cited.add(term)
    print("cites", name, ref, sorted(cited))

# Verify directions by mapping the 17 Figure 2 log HR / SE pairs back to Figure 3.
# On this 700x1468 image, x tick marks for 0.01, 1, 100 are at 34, 358 and 682;
# each SE axis runs down 413 pixels from 0 to 1. Use gray/black pixels in a ring.
article = fitz.open(root / "article.pdf")
funnel = np.asarray(
    Image.open(
        io.BytesIO(article.extract_image(article[5].get_images()[0][0])["image"])
    ).convert("RGB")
)
assert funnel.shape == (1468, 700, 3)


def ring(lp, sd, top):
    x, y = 358 + lp * 162 / math.log(10), top + 413 * sd
    j, i = round(y), round(x)
    yy, xx = np.mgrid[j - 9 : j + 10, i - 9 : i + 10]
    r = np.sqrt((yy - y) ** 2 + (xx - x) ** 2)
    dark = funnel[yy, xx].max(axis=-1) < 170
    return int((dark & (r >= 3) & (r <= 7.5)).sum())


for lab, top, expect in [("A", 24, "OS"), ("B", 520, "DFS"), ("C", 1027, "CSS")]:
    for k in [expect] + ({"B": ["CSS"], "C": ["DFS"]}.get(lab, [])):
        counts = [ring(lp, sd, top) for _, lp, sd in H[k]]
        print(
            "Figure 3",
            lab,
            k,
            counts,
            len([c for c in counts if c >= 40]),
            "of",
            len(counts),
        )


# Find every aligned forest marker in Figure 2 using numeric log estimates.
def rgb(fig, pg):
    return np.asarray(
        Image.open(
            io.BytesIO(fig.extract_image(fig[pg].get_images()[0][0])["image"])
        ).convert("RGB")
    )


fig2 = rgb(article, 3)
red = (fig2[:, :, 0] > 100) & (fig2[:, :, 1] < 55) & (fig2[:, :, 2] < 55)
squares = []
for ys, xs in ndimage.find_objects(ndimage.label(red, np.ones((3, 3)))[0]):
    if xs.start > 870 and (xs.stop - xs.start) >= 2:
        squares.append((ys.start, (xs.stop + xs.start - 1) / 2))
print("Figure 2 red marker coordinates", sorted(squares))

assert len(squares) == 17
for k, start, base, span in [
    ("OS", 0, 1154, 244),
    ("CSS", 9, 1170, 227),
    ("DFS", 12, 1160.5, 236),
]:
    dx = [
        sorted(squares)[start + i][1] - (base + lp * span / math.log(100))
        for i, (_, lp, sd) in enumerate(H[k])
    ]
    print("marker minus predicted x, pixels", k, fmt(dx))
    assert max(map(abs, dx)) < 3
print(
    "Per-marker predictions use the plot baseline only. Center of red fill can differ slightly from marker center."
)


# A conservative t interval using max(1, residual scale) for the between-study analyses.
def sensitivity(name, rows):
    _, a, n, c, m = np.array(rows).T
    b = n - a
    d = m - c
    y = np.log(a * d / b / c)
    v = 1 / a + 1 / b + 1 / c + 1 / d
    _, stats0, w = binary(rows, rand=True)
    wt = 1 / (stats0[3] + v)
    mu = np.average(y, weights=wt)
    df = len(y) - 1
    scale = sum(wt * (y - mu) ** 2) / df
    se = math.sqrt(max(1, scale) / sum(wt))
    print(
        "modified t sensitivity",
        name,
        fmt(
            np.exp(
                [mu, mu - student.ppf(0.975, df) * se, mu + student.ppf(0.975, df) * se]
            )
        ),
    )


sensitivity("KRAS", newk)
prox = edit(D["site"], [18, 16, 15], **{"7": right})
sensitivity("proximal", prox)
for j, *_ in prox:
    report(
        "proximal random omit " + str(j),
        binary([r for r in prox if r[0] != j], rand=True),
    )
rev = [(i, r) for i, r in enumerate(xml(root).select("ref"), 1)]
refs = [
    r.get_text(strip=True) for r in xml(root).select('ref pub-id[pub-id-type="pmid"]')
]
print("Reference count and unique PMIDs", len(rev), len(set(refs)))
rr = ET.parse(root / "reference1.xml")
assert len(rr.findall(".//MedlineCitation")) == len(set(refs))
print("Nosho duplicate citation numbers", [j for j, r in rev if "26811607" in str(r)])
lee = ET.parse(root / "lee-pub.xml")
detail = " ".join(" ".join(w.itertext()) for w in lee.findall(".//AbstractText"))
assert "1.04" in detail and "2.75" in detail and "128" in detail and "118" in detail
sun = clean(
    BeautifulSoup((root / "sun.html").read_bytes(), "html.parser").get_text(
        " ", strip=True
    )
)
assert "118 of the 152" in sun and "59 patients" in sun and "57 patients" in sun
print(
    "Sun compares 118 positives split around a median for OS. Groups 59 and 57. Table 1 instead lists 118 and 34."
)
print("Additional absolute comparisons, percent within high vs low or negative")
for lab, (a, u, b, v) in [
    ("Mima colon", ca),
    ("Mima proximal", right),
    ("Oh KRAS", kr[14]),
    ("Chen KRAS", kr[11]),
]:
    print(lab, fmt([100 * a / u, 100 * b / v, 100 * (a / u - b / v)]))

# The later location paper draws on the same two cohorts. Replace, never append.
loc25 = tables(src[25])[0]
L = cols(loc25[18:21], [2, 3, 4])
alt = four(mrow(L[0]), mrow(add(L[1:])))
print("Ref 25 right or proximal", alt)
report(
    "Ref 25 instead of ref 7, right/proximal",
    binary(edit(prox, **{"7": alt}), rand=True),
)
# Other checks on denominators, with a common phenotype.
for i, t in [
    (13, pair(nos, rowidx(nos, "BRAF") + 2, rowidx(nos, "BRAF") + 1, 3, 2)),
    (7, combine(mima[0], 46, 45)),
    (14, pair(oh[0], 42, 41, 1, 2)),
    (12, pair(kun[0], 51, 50, 3, 1)),
    (21, combine(dc[0], 23, 24)),
]:
    assert one("BRAF", i) == t
report("BRAF exclude anomalous ref 21 totals", sub("BRAF", omit=[21]))
print(
    "Stage and grade for Oh, separate outcomes. Sensitivity including their grade comparison."
)
report(
    "Grade plus Oh after Mima change",
    binary(edit(D["grade"], **{"7": gd}) + [(14, *one("TNM", 14))], rand=True),
)
print("Grade plus Oh and without grade definitions unresolved in refs 15,17")
report(
    "Grade limited",
    binary(
        edit(D["grade"], [15, 17], **{"7": gd}) + [(14, *one("TNM", 14))], rand=True
    ),
)
print("Study-specific Mima denominator when location is known", sum(colon) + sum(rect))
print(
    "Summed study entries across S1 and S2 are endpoint-specific. Do not add across endpoints."
)
