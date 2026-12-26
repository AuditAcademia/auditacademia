"""Public-table and figure audit. All tabulations are aggregate. See README for axes, assumptions and order of inputs."""

import collections, io, math, re, sys
from pathlib import Path
from xml.etree import ElementTree as ET

root, *later = map(Path, sys.argv[1:])
import openpyxl, pymupdf as fitz, numpy as np, math


def getsh(n, sh=0, raw=False):
    p = next(root.glob(f"*Table_S{n}.xlsx"))
    b = openpyxl.load_workbook(p, read_only=True, data_only=not raw)
    row = list(b.worksheets[sh].values)
    b.close()
    return row


from scipy.stats import (
    mannwhitneyu as U,
    chi2_contingency as chi,
    fisher_exact as fe,
    norm,
    hypergeom,
)
from statsmodels.stats.multitest import multipletests


def test(a, n, b, m):
    f = [[a, n - a], [b, m - b]]
    return (
        float(chi(f, correction=False).pvalue) if 0 < a + b < n + m else None,
        float(fe(f).pvalue),
    )


def rid(x):
    return str(x).strip().lstrip("0")


s1 = {}
s3 = collections.defaultdict(list)
s4 = {}
s5 = {}
s6 = {}
for i, n in enumerate([109, 115]):
    for r in getsh(1, 2 + i)[3:]:
        key = (i, rid(r[0]))
        s1[key] = dict(
            age=int(r[4 - i]),
            female=r[3 - i] == "F",
            stage=r[8 - 4 * i],
            iv=r[8 - 4 * i] == "IV",
            ebv=r[9 - 4 * i] == "Yes",
            msi=r[10 - 4 * i] == "Yes",
            wes=r[11 - 4 * i] == "Yes",
            snp=r[13 - 4 * i] == "Yes",
            hist=r[5] if not i else None,
            site=r[6] if not i else None,
            surgery=r[7] if not i else None,
        )
    for t1 in getsh(4, i)[3 : 3 + n]:
        s4[i, rid(t1[0])] = t1[3 - i :]
    for t1 in getsh(5, i + 1)[3 : 3 + n]:
        s5[i, rid(t1[0])] = t1[1:]
for r in getsh(3)[3:]:
    x, y = r[0].split("-")
    s3[x == "LODGC", rid(y)].append(r)
for r in getsh(6)[4:]:
    s6[0, rid(r[0])] = r[1:8]
W = [j for j in s1 if s1[j]["wes"]]
E = [j for j in s1 if j[0] == 0]
L = [j for j in s1 if j[0] == 1]
A = [j for j in E if j not in W]
G = "CDH1 TGFBR1 RHOA TP53 KRAS PIK3CA FBXW7 ERBB3 MAP2K1 ARID1A".split()


def mutated(x, k):
    return any(t[12] == k for t in s3[x])


def alt(x):
    return bool(
        s4[x][0]
        or s4[x][1]
        or isinstance(s4[x][2], (float, int))
        and s4[x][2] >= 0.25
        or s4[x][3] == "Yes"
    )


def count(ss, fun):
    return sum(bool(fun(j)) for j in ss)


def pos(ss, k):
    return count(ss, lambda x: mutated(x, k))


def pick(ss, key):
    return [x for x in ss if s1[x][key]]


def A4(k):
    return [pos(t, k) for t in (E, L, W, A)]


def neg(ss, key):
    return [x for x in ss if not s1[x][key]]


def report(k, a, n, b, m):
    print(k, a, n, b, m, "Pearson and two-sided Fisher", test(a, n, b, m))


assert len(E) == 109 and len(L) == 115 and len(W) == 80 and len(A) == 29
assert s1.keys() == s4.keys() == s5.keys() and s3.keys() <= s1.keys()
assert {rid(r[0]) for r in getsh(1, 2)[3:] if r[1]} == {r[1] for r in W}
print("S1 and S2. Reconstructed flow under sequential disjoint exclusions")
print(216 - 107, 65 + 7 + 32 + 3 + 7, 216 - 107 - len(getsh(2)[5:]))
print(
    "S2 entries by sheet",
    *[
        sum(
            isinstance(r[0], int) or r[0] in ("ATM", "CDH1", "TP53", "PABL2", "RAD51D")
            for r in getsh(2, i)[5:]
        )
        for i in range(3)
    ],
)
print(
    "WES surgery",
    collections.Counter(s1[j]["surgery"] for j in W),
    getsh(1)[18][2],
    getsh(1)[19][2],
)
for i, z in enumerate((E, L, W, A)):
    print(
        "S1",
        ("early", "late", "exome", "added")[i],
        len(z),
        np.percentile([s1[j]["age"] for j in z], [0, 50, 100]),
        [(k, len(pick(z, k))) for k in ("female", "iv", "ebv", "msi", "snp")],
        count(z, lambda j: s1[j]["surgery"] == "No resection"),
    )
for mode in (str, int):
    aa = [r[3] for r in getsh(1, 3)[3:] if isinstance(r[3], mode)]
    print("Older", mode.__name__, len(aa), np.median(list(map(int, aa))))
print(
    "S3 distinct cases and classes",
    len(s3),
    collections.Counter(t[2] for v in s3.values() for t in v),
)
print(
    "gene, events early/late, affected early/late/exome/added, Pearson, Fisher, Holm Pearson/Fisher, BH Pearson/Fisher"
)
r0 = [test(pos(E, k), 109, pos(L, k), 115) for k in G]
adjust = [
    multipletests([r[i] for r in r0], method=m)[1]
    for m in ("holm", "fdr_bh")
    for i in (0, 1)
]
for i, k in enumerate(G):
    a, b, c, d = A4(k)
    print(
        k,
        *[sum(t[12] == k for j in z for t in s3[j]) for z in (E, L)],
        a,
        b,
        c,
        d,
        *np.round([*r0[i], *[row[i] for row in adjust]], 9),
    )
    print("CELL", k, a, 109, b, 115, c, 80, d, 29)
    print(
        "additional vs late",
        test(d, 29, b, 115),
        "additional vs WES subset",
        test(d, 29, c, 80),
    )
print(
    "S3 vs S4 target, S4 vs S5 status mismatches",
    count(s1, lambda j: bool(s4[j][0]) != mutated(j, "CDH1")),
    count(s1, lambda j: ("CDH1" in s5[j][2]) != alt(j)),
)
print("Exact 95 percent upper end for zero positives among 29", 1 - 0.025 ** (1 / 29))


def asso(j, k):
    return alt(j) if k == "alt" else mutated(j, k)


def conditional(zs, gene):
    # Sex-stratified fixed margins. Under the null the two hypergeometrics are independent.
    mass = np.ones(1)
    top = bottom = 0
    diff = []
    var = []
    obs = 0
    for z, r in zs:
        n, m = len(z), len(r)
        a, b = [count(h, lambda j: asso(j, gene)) for h in (z, r)]
        print(gene, a, n, b, m, test(a, n, b, m))
        obs += a
        top += a * (m - b) / (n + m)
        bottom += b * (n - a) / (n + m)
        mass = np.convolve(mass, hypergeom.pmf(np.arange(n + 1), n + m, a + b, n))
        x = [a, n - a, b, m - b]
        if min(x) > 0:
            diff.append(math.log(a * (m - b) / b / (n - a)))
            var.append(sum(1 / v for v in x))
    print(
        "sex-adjusted MH OR, exact two-sided P by mass",
        top / bottom if bottom else "undefined",
        mass[mass <= mass[obs] + 1.0e-13].sum(),
    )
    if len(diff) == 2:
        print(
            "OR interaction ratio, Wald P",
            math.exp(diff[0] - diff[1]),
            2 * norm.sf(abs(diff[0] - diff[1]) / math.sqrt(sum(var))),
        )


for k in G[:4] + ["alt"]:
    print("age comparison", k)
    conditional(
        [(pick(E, "female"), pick(L, "female")), (neg(E, "female"), neg(L, "female"))],
        k,
    )
    for z in (E, L):
        f, m = pick(z, "female"), neg(z, "female")
        report(
            k + " women vs men",
            count(f, lambda j: asso(j, k)),
            len(f),
            count(m, lambda j: asso(j, k)),
            len(m),
        )
report("CDH1 broader definition", count(E, alt), 109, count(L, alt), 115)
for k in ("msi", "ebv", "iv", "female"):
    report(k, len(pick(E, k)), 109, len(pick(L, k)), 115)
for z in (E, L):
    vv = [j for j in z if s1[j]["ebv"] or s1[j]["msi"]]
    print("EBV or MSI", len(vv), count(vv, alt), len(pick(vv, "female")))
    for zz in (z, [j for j in z if j not in vv]):
        f, m = pick(zz, "female"), neg(zz, "female")
        report("CDH1 by sex", pos(f, "CDH1"), len(f), pos(m, "CDH1"), len(m))
        report("TGFBR1 by sex", pos(f, "TGFBR1"), len(f), pos(m, "TGFBR1"), len(m))
print(
    "H. pylori. Feasible splits for positive subset size 53 of 109 at Fisher P>=.05. Illustrations only."
)
for k in (*G[:3], "alt"):
    a = count(E, lambda j: asso(j, k))
    possible = [
        i
        for i in range(max(0, a - 56), min(53, a) + 1)
        if test(i, 53, a - i, 56)[1] >= 0.05
    ]
    print(
        k,
        a,
        min(possible),
        max(possible),
        np.round([i / 53 - (a - i) / 56 for i in (min(possible), max(possible))], 5),
    )
print("S4 subgroups", *[collections.Counter(s4[j][6] for j in t) for t in (E, L)])
print(
    "CIN in compound group",
    count(E, lambda j: s4[j][6] == "CIN"),
    count(L, lambda j: s4[j][6] == "CIN"),
)
print(
    "missing vs no SNP6 mismatch",
    count(L, lambda j: (s4[j][6] is None) == s1[j]["snp"]),
)
v = neg(L, "snp")
print(
    "missing without EBV or MSI", count(v, lambda j: not (s1[j]["ebv"] or s1[j]["msi"]))
)
report("CIN age", 28, 109, 26, 88)
print(
    "4 by 2 Pearson, CGS as GS, dual as MSI",
    chi([[7, 5, 69, 28], [4, 9, 49, 26]], correction=False).pvalue,
)
print("TGFBR1 within stable", pos([j for j in E if s4[j][6] == "GS"], "TGFBR1"))
report("GS", 8, 69, 0, 40)
print("CDH1 alterations in younger stage IV vs others")
report("IV", count(pick(E, "iv"), alt), 24, count(neg(E, "iv"), alt), 85)

print("Direct standardization to the combined sex distribution. Descriptive only.")
for k in (*G[:4], "alt"):
    w = 93 / 224
    a, b = [
        w * count(pick(z, "female"), lambda j: asso(j, k)) / len(pick(z, "female"))
        + (1 - w)
        * count(neg(z, "female"), lambda j: asso(j, k))
        / len(neg(z, "female"))
        for z in (E, L)
    ]
    print(k, a, b, a - b)
print(
    "Number of women among nine TGFBR1 cases if drawn at proportional rates under age-stratified sex null"
)
print(
    "Conditional probability all female",
    math.comb(59, 8) / math.comb(109, 8) * 34 / 115,
)
print(
    "S4 possible CIN rate in older group if no missing vs every missing non-EBV/non-MSI classified as CIN",
    26 / 115,
    (26 + 19) / 115,
)

for z in (E, L):
    print(
        "S3 RHOA protein labels",
        collections.Counter(r[18] for j in z for r in s3[j] if r[12] == "RHOA"),
    )

print(
    "WES roster comparison. S1 flag missing from S6, and reverse",
    len(set(W) - s6.keys()),
    len(s6.keys() - set(W)),
)
print("S1 row, WES status and sex for S6-only / S1-only / male TGFBR1 entries")
for i, r in enumerate(getsh(1, 2)[3:], 4):
    j = (0, rid(r[0]))
    if (j in W) != (j in s6) or (j in s6 and "TGFBR1" in s6[j][0] and r[3] == "M"):
        print(
            i,
            r[11],
            r[3],
            (5 + list(s6).index(j), s6[j][0]) if j in s6 else "no S6 row",
        )
print(
    "Signature sums",
    np.max(np.abs(np.array([r[1:] for r in s6.values()]).sum(axis=1) - 1)),
)
yf = lambda j: s6[j][2]
brca = lambda j: s6[j][4]


def rank(v, left, right):
    x, y = ([v(j) for j in z] for z in (left, right))
    return (
        len(x),
        len(y),
        round(float(np.median(x)), 7),
        round(float(np.median(y)), 7),
        float(U(x, y, alternative="two-sided", method="asymptotic").pvalue),
    )


for z in [s6, [j for j in s6 if j in W]]:
    f, m = pick(z, "female"), neg(z, "female")
    print("S6 only or intersection. YF female v male", rank(yf, f, m))
    print(
        "BRCA CIN vs remaining",
        rank(
            brca,
            [j for j in z if s4[j][6] == "CIN"],
            [j for j in z if s4[j][6] != "CIN"],
        ),
    )
    for gene in ("TP53", "CDH1", "TGFBR1"):

        def hit(j):
            return gene in s6[j][0]

        n = count(z, hit)
        report("S6 " + gene + " by sex", count(f, hit), len(f), count(m, hit), len(m))
        print(
            "WES vs targeted disagreements (assays differ)",
            count(z, lambda j: hit(j) != mutated(j, gene)),
        )
        print(
            "YF in mutated vs remaining, all and women only",
            *[
                rank(yf, [j for j in g if hit(j)], [j for j in g if not hit(j)])
                for g in (z, f)
            ],
        )
print("S9 printed patient counts for TP53/CDH1/TGFBR1", 23, 28, 7)
for k, a, b in [("CDH1", 28, 15), ("TGFBR1", 7, 2), ("RHOA", 4, 8)]:
    report("WES vs older TCGA " + k, a, 80, b, 61)
diffuse, gut = [getsh(7, i)[5:] for i in range(2)]
for sub in (diffuse, gut):
    print(
        "S7",
        len(sub),
        len(set(r[1] for r in sub)),
        max(row[4] for row in sub),
        [(r[1], r[3]) for r in sub if r[1] in G],
    )
print("S7 common genes", sorted({r[1] for r in diffuse} & {r[1] for r in gut}))
from scipy.stats import binom, chi2, norm


def power(n, m, p=0.28, q=0.44):
    x, y = np.ogrid[: n + 1, : m + 1]
    mu = (x + y) / (n + m)
    z2 = (x / n - y / m) ** 2 / (np.maximum(mu * (1 - mu), 1e-15) * (1 / n + 1 / m))
    reject = z2 > chi2.ppf(0.95, 1)
    return float(np.sum(reject * binom.pmf(x, n, p) * binom.pmf(y, m, q)))


mu = (0.44 + 0.28) / 2
N = (
    (
        norm.ppf(0.975) * math.sqrt(2 * mu * (1 - mu))
        + norm.ppf(0.80) * math.sqrt(0.28 * 0.72 + 0.44 * 0.56)
    )
    / 0.16
) ** 2
print("Planned TP53 comparison. Normal approximation per arm", N)
for n, m in [(109, 109), (109, 115), (math.ceil(N), math.ceil(N)), (140, 140)]:
    print(
        "Pearson rejection probability by exact enumeration",
        n,
        m,
        power(n, m),
        "size at .36",
        power(n, m, mu, mu),
    )
print(
    "first balanced n above target by enumeration",
    next(j for j in range(2, 170) if power(j, j) >= 0.80),
)

print(
    "Approximate n if .44 were known rather than estimated",
    (
        (
            norm.ppf(0.975) * math.sqrt(0.44 * 0.56)
            + norm.ppf(0.80) * math.sqrt(0.28 * 0.72)
        )
        / 0.16
    )
    ** 2,
)
import statsmodels.api as sm

b = [j for j in s1 if isinstance(s5[j][1], (int, float))]
y = np.array([s5[j][1] for j in b])
R = np.array([int(mutated(j, "RHOA")) for j in b])
Alt = np.array([int(alt(j)) for j in b])
sex = np.array([int(s1[j]["female"]) for j in b])
early = np.array([int(j[0] == 0) for j in b])
stage = np.array([len(s1[j]["stage"].replace("IV", "IIII").rstrip("ABC")) for j in b])
print("RHOA", sum(R), U(y[R == 1], y[R == 0]))
for xx in [
    [R, Alt],
    [R, Alt, early, sex],
    [R, Alt, early, sex, stage],
    [R, Alt, early, sex, stage, R * early],
]:
    X = sm.add_constant(np.column_stack(xx))
    fit = sm.OLS(y, X).fit()
    print(
        "b",
        fit.params.round(3),
        "p",
        fit.pvalues.round(5),
        "HC3",
        fit.get_robustcov_results(cov_type="HC3").pvalues.round(6),
        "SS",
        ((fit.tvalues**2) * fit.mse_resid).round(4),
    )
for x in (1, 0):
    ps0 = [y[(early == x) & (R == a)] for a in (1, 0)]
    print("within", x, [(len(l), np.mean(l), np.median(l)) for l in ps0], U(*ps0))
for u in (E, L):
    print(
        "S3 vs S5 RHOA", count(u, lambda j: mutated(j, "RHOA") != ("RHOA" in s5[j][-1]))
    )
print(
    "S5 counts matched",
    [[sum(y[early == e] >= z) for e in [1, 0]] for z in [20, 25, 30, 40, 50]],
)

for yr in (np.rint(y), y.round(1), y.round(2)):
    fit = sm.OLS(yr, sm.add_constant(np.column_stack([R, Alt]))).fit()
    print(
        "Rounded response sensitivity, adjusted SS",
        np.round(fit.tvalues**2 * fit.mse_resid, 3),
    )
for label, ss in zip(
    ["early", "late", "women", "men", "I", "II", "III", "IV", "no distant", "distant"],
    [
        E,
        L,
        pick(s1, "female"),
        neg(s1, "female"),
        *[
            [j for j in s1 if s1[j]["stage"].rstrip("ABC") == z]
            for z in ("I", "II", "III", "IV")
        ],
        neg(s1, "iv"),
        pick(s1, "iv"),
    ],
):
    print(
        "S5 recalculated",
        label,
        *[count(ss, lambda j: s5[j][0] == g) for g in range(3)],
        *[
            count(
                ss,
                lambda j: isinstance(s5[j][1], (float, int)) and (s5[j][1] >= 25) == u,
            )
            for u in (False, True)
        ],
    )

from PIL import Image
import io


def arrayframe(book, page, ix=0):
    return np.array(
        Image.open(
            io.BytesIO(book.extract_image(book[page - 1].get_images()[ix][0])["image"])
        ).convert("RGB")
    )


def runs(mask):
    idx = np.where(mask)[0]
    return [
        (int(z[0]), int(z[-1]))
        for z in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
        if len(z)
    ]


book = fitz.open(root / "article.pdf")
sup = fitz.open(next(root.glob("*-1.pdf")))

img = arrayframe(book, 25)
I = img.mean(axis=2)
xs = np.concatenate(
    [
        np.linspace(a, b, n, endpoint=False) + (b - a) / n / 2
        for a, b, n in [(196, 261, 7), (261, 309, 5), (309, 948, 69), (948, 1212, 28)]
    ]
)
ys = np.array([470, 519, 568, 617, 665, 714, 762, 811, 860, 909, 958, 1006, 1055])


def readgrid(xs, ys, pad=2):
    return np.array(
        [
            [
                np.median(I[y - 8 : y + 9, round(x) - pad : round(x) + pad + 1])
                for x in xs
            ]
            for y in ys
        ]
    )


g6 = readgrid(xs, ys)
f6 = g6 < 97
keys6 = (
    "CIN EBV MSI Signet Proximal IV Female CDH1 TP53 RHOA TGFBR1 FGFR2 ERBB2".split()
)


def block(j):
    return tuple(
        int(w)
        for w in [
            s4[j][6] == "CIN",
            s1[j]["ebv"],
            s1[j]["msi"],
            s1[j]["hist"].startswith("Signet"),
            s1[j]["site"].startswith("Prox"),
            s1[j]["iv"],
            s1[j]["female"],
            *(mutated(j, k) for k in ("CDH1", "TP53", "RHOA", "TGFBR1")),
        ]
    )


q6 = np.array([block(j) for j in E]).T
M1 = collections.Counter(tuple(r) for r in q6.T)
M2 = collections.Counter(tuple(int(x) for x in r) for r in f6[:11].T)


def mismatch(m1, m2):
    return sum((m1 - m2).values())


print(
    "Fig 6A darker than 97. Columns with unmatched 11-field profiles", mismatch(M1, M2)
)
for i, k in enumerate(keys6):
    print(
        k,
        *[int((g6[i] < q).sum()) for q in (60, 97, 135)],
        int(q6[i].sum()) if i < 11 else "no sheet",
    )

print(
    "Black CIN columns also EBV/MSI", int(sum(f6[0] & f6[1])), int(sum(f6[0] & f6[2]))
)
f6a = f6[:11].copy()
f6a[0, f6[1] | f6[2]] = False
print(
    "Unmatched multiset counts after giving EBV/MSI priority",
    mismatch(M1, collections.Counter(tuple(r) for r in f6a.T)),
)
f3 = arrayframe(sup, 14, 1)
print("S3 raster dimensions", f3.shape)
cx = np.linspace(172, 1622, 80, endpoint=False) + 1450 / 160
female = np.array([np.mean(f3[20:78, round(x) - 2 : round(x) + 3]) < 90 for x in cx])
status = np.array(
    [
        [np.mean(f3[y : y + 20, round(x) - 2 : round(x) + 3]) < 180 for x in cx]
        for y in (188, 257)
    ]
)
print(
    "S3 sex row",
    sum(female),
    sum(~female),
    "TGFBR1 calls",
    status.sum(),
    "tumors",
    sum(status.any(axis=0)),
    sum(female & status.any(axis=0)),
    np.flatnonzero(status.any(axis=0)),
)

report(
    "S3 picture by person",
    int(sum(female & status.any(axis=0))),
    sum(female),
    int(sum(~female & status.any(axis=0))),
    sum(~female),
)
# Figure 6B. Read each bar at its middle and scale by the two extreme ticks. Use an approximate two-pixel inset.
# Round to a possible person count on the indicated cohort. This is an inference.
print(
    "6B diffuse, intestinal. Bar-based counts and approximate negative log10 P read from black bars"
)
b6 = []
for k, gene in enumerate(
    "CDH1 RHOA TGFBR1 TP53 FBXW7 MAP2K1 PIK3CA ARID1A ERBB3 KRAS".split()
):
    nums = []
    for row, n in ((319 + 139 * k, 61), (357 + 139 * k, 157)):
        line = img[row - 5 : row + 5].mean(axis=0)
        spans = runs(abs(line[1496:1740, 0] - line[1496:1740, 2]) > 55)
        end = 1496 + spans[0][1] + 2.7 if spans and spans[0][0] < 6 else 1495.5
        nums.append((end - 1495.5) * 0.60 / (1721 - 1495.5) * n)
    line = img[320 + 139 * k : 331 + 139 * k].mean(axis=0)
    pixels = np.flatnonzero(line[1880:2090].max(axis=1) < 95)
    logp = (1880 + max(pixels, default=0) + 0.5 - 1878.5) * 6 / (2068.5 - 1878.5)
    # Anchor counts to the intestinal S7 figures where present. Compare with the P bars separately.
    u, v = map(round, nums)
    from_s7 = {r[1]: r[3] for r in gut}.get(gene)
    if from_s7 is not None:
        v = int(from_s7)
    z = test(u, 61, v, 157)
    b6.append(z)
    print(
        gene,
        np.round(nums, 2),
        u,
        v,
        round(logp, 2),
        round(-math.log10(z[0]), 3),
        "Pearson and exact",
        z,
    )
print(
    "TGFBR1 probability for both in diffuse under fixed margins",
    math.comb(61, 2) / math.comb(218, 2),
)
print(
    "Holm exact Figure 6B",
    np.round(multipletests([r[1] for r in b6], method="holm")[1], 7),
)


def readplateau(im, coords, colour, mm, threshold=40):
    # Color score separates labeled line segments from axes and black tick labels.
    x0, dx, one, zero = coords
    x = round(x0 + dx * mm)
    stripe = im[int(one) - 6 : int(zero) + 6, x - 2 : x + 3].astype(float)
    score = (stripe[:, :, 0] - stripe[:, :, 2]) * (1 if colour == "red" else -1)
    ink = (score > threshold).sum(axis=1)
    candidates = runs(ink >= 3)
    return [
        round((zero - (int(one) - 6 + (a + b) / 2)) / (zero - one), 4)
        for a, b in candidates
        if (b - a) < 18
    ]


maincal = (905, 276 / 72, 1182, 1685)
supcal = (159, 826 / 80, 69.5, 615.5)
jj = fitz.open(root / "cho-journal.pdf")
Ic = arrayframe(book, 25)
Is = arrayframe(sup, 22)
Ij = arrayframe(jj, 9)
je = (905 * 1574 / 2100, 276 / 72 * 1574 / 2100, 1182 * 1384 / 1847, 1685 * 1384 / 1847)
print(
    "Main versus supplement. Short horizontal runs by curve color, as proportions from vertical ticks. Text or censor marks can add hits."
)
for mo in [24, 27, 36, 49, 56, 59]:
    # Avoid red and blue text labels using broad ordinate bands and flag ambiguous readings.
    lo, hi = (0.40, 0.77) if mo <= 36 else (0.27, 0.40)
    print("Month", mo)
    for name, a, c in [("MS", Ic, maincal), ("supp", Is, supcal), ("journal", Ij, je)]:

        def select(color, low, high):
            return [q for q in readplateau(a, c, color, mo) if low < q < high]

        print(name, "altered", select("red", lo, hi), "WT", select("blue", 0.68, 0.89))
print("CIN red curves main, left and middle")
for mo in [21, 25, 31, 40, 42, 43]:
    print(
        mo,
        *[
            readplateau(Ic, (x0, dx / 72, 1182, 1685), "red", mo)
            for x0, dx in [(226, 276), (564, 278)]
        ],
    )

stripe = Is[420:616, 770:781].astype(int)
print(
    "Supplementary S8A maximum red vertical coverage near month 60, of 196 pixel rows",
    int(np.max((stripe[:, :, 0] - stripe[:, :, 2] > 15).sum(axis=0))),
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


references(root, 1)
print(
    "Forward checks, PMID, local citation labels, direct paragraphs. Selected public articles only."
)
for i, folder in enumerate(later):
    tree = ET.parse(folder / "article.xml")
    refs = [
        t
        for t in tree.findall(".//ref")
        if "28522256" in txt(t) or "sporadic early-onset diffuse" in txt(t).lower()
    ]
    ids = [r.get("id") for r in refs]
    direct = [
        p
        for p in tree.findall(".//body//p")
        if any(a.get("rid") in ids for a in p.findall(".//xref"))
    ]
    print(tree.findtext(".//article-id[@pub-id-type='pmid']"), ids, len(direct))
    if i == 0:
        cells = [
            txt(row)
            for row in tree.findall(".//tr")
            if "Cho" in txt(row) and "36/109" in txt(row)
        ]
        print(
            "Lin repeated cells",
            sum(t.count("36/109") for t in cells),
            36 / 109,
            46 / 109,
            31 + 15,
        )
        print(
            "Lin Table 2 and original sex sums",
            any("31/59" in t and "15/50" in t for t in cells),
        )
    if i == 6:
        print(
            "Cordova-Delgado TGFBR1 in cited paragraph",
            any("TGFBR1" in txt(p) for p in direct),
        )
# Additional independent cohort analyzed in the Zhou review, Figure 5. Different age split and histology mix.
v = [54, 162 - 54, 87, 358 - 87, 41, 146 - 41, 77, 1022 - 77]
l = np.dot([1, -1, -1, 1, -1, 1, 1, -1], np.log(v))
print(
    "Zhou ratio of odds ratios and Wald P",
    math.exp(l),
    2 * norm.sf(abs(l) / np.sqrt(sum(1 / x for x in v))),
)

# ISAR reference 8 in Supplementary Methods. Illustrate the distinct expressions.
purity, ploidy, q = 0.5, 4.0, 3.0
D = purity * ploidy + 2 * (1 - purity)
observed = (purity * q + 2 * (1 - purity)) / D
print(
    "Synthetic ISAR check, observed, direct, inverse, printed last equality",
    observed,
    q / ploidy,
    (D * observed - 2 * (1 - purity)) / (purity * ploidy),
    observed / purity - 2 * (1 - purity) / (purity * ploidy),
)
