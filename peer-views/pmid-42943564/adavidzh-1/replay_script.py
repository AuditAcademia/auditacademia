"""Check Giang et al. 2026. No individual patient records or laboratory steps."""

import sys, math, re, json
from pathlib import Path
from itertools import product
from collections import Counter
from zipfile import ZipFile
import numpy as np
import scipy.stats as st
from scipy.special import expit
from bs4 import BeautifulSoup as BS
import pymupdf as fitz

root, xia, pathology = map(Path, sys.argv[1:])


def article(where):
    return BS((where / "article.xml").read_bytes(), "xml")


paper = article(root)
a = [
    [[c.get_text(" ", strip=True) for c in r.select("th,td")] for r in t.select("tr")]
    for t in paper.select("table-wrap")
]
d0 = fitz.open(root / "article.pdf")
with ZipFile(root / "microorganisms-14-02325-s001.zip") as z:
    assert len(z.infolist()) == 1
    doc = fitz.open(stream=z.read(z.namelist()[0]), filetype="pdf")
print(
    "Main pages, tables, supplemental pages, S tables",
    len(d0),
    len(a),
    len(doc),
    re.findall("Supplementary Table (S[0-9])", doc[0].get_text()),
)
assert len(doc) == 1 and "59 (39.6)" in d0[11].get_text()
print("Flow", 172 - 23, 122 - 13, 294 - 23 - 13)


def fmt(x):
    return " ".join(f"{t:.7g}" for t in np.atleast_1d(x))


def triple(cell):
    return [float(y) for y in re.findall(r"\d+(?:\.\d+)?", cell.replace(",", ""))]


def nc(x):
    return int(triple(x)[0])


M = "EFAC"
order = [
    "E",
    "F",
    "A",
    "C",
    "EF",
    "EA",
    "EC",
    "FA",
    "FC",
    "AC",
    "EFA",
    "EFC",
    "FAC",
    "EAC",
    "EFAC",
]
pairs = order[4:10]
print("E ETBF | F F. nucleatum | A A. muciniphila | C eae+ E. coli")


def counts(g):
    v = [nc(a[3][j][g]) for j in [2, 1, 3, 4]] + [nc(r[g]) for r in a[4][1:]]
    return {"": 149 if g == 1 else 109, **dict(zip(order, v, strict=True))}


def invert(x):
    return {
        i: sum(
            (-1) ** (len(j) - len(i)) * nj for j, nj in x.items() if set(i) <= set(j)
        )
        for i in x
    }


def sizes(y):
    return [sum(v for k, v in y.items() if len(k) == i) for i in range(5)]


def margins(y):
    return {i: sum(nj for j, nj in y.items() if set(i) <= set(j)) for i in y}


def add(x, k, d):
    return {**x, k: x[k] + d}


X, Y = counts(1), counts(2)


def loadgroup(g):
    return [nc(r[g]) for r in a[5][1:6]]


for g, x in [(1, X), (2, Y)]:
    c = loadgroup(g)
    print("Arm, Table 4 and 5 marginal counts", g, x)
    print("Exact-pattern counts", invert(x))
    print("Implied number by 0 to 4 species, Table 6", sizes(invert(x)), c)
    print("Order, printed total, required total")
    for d in range(5):
        print(
            d,
            sum(v for k, v in x.items() if len(k) == d),
            sum(math.comb(n, d) * cnt for n, cnt in enumerate(c)),
        )
    assert margins(invert(x)) == x
assert min(invert(Y).values()) == 0 and sizes(invert(Y)) == loadgroup(2)


def valid(v):
    y = invert(v)
    return min(y.values()) >= 0 and sizes(y) == loadgroup(1)


# Each one-entry repair must reconcile the number of pairs, so the entry must fall by six.
singles = [k for k in pairs if valid(add(X, k, -6))]
assert singles == ["EC"]
fix = add(X, "EC", -6)
print(
    "Single-count candidates",
    singles,
    "new total",
    fix["EC"],
    "pattern counts",
    invert(fix),
)


def parts(n, s):
    if s == 1:
        yield (n,)
        return
    for t in range(n + 1):
        for r in parts(n - t, s - 1):
            yield (t,) + r


def near():
    for c in parts(6, 6):
        v = X | {k: X[k] - i for k, i in zip(pairs, c)}
        if valid(v):
            yield v


ok = list(near())
print(
    "Min absolute pair-count change, candidate allocations, feasible",
    6,
    math.comb(11, 5),
    len(ok),
)
print("Ranges", [(k, min(x[k] for x in ok), max(x[k] for x in ok)) for k in pairs])


def or1(x, k):
    c = Y[k]
    return x[k] * (109 - c) / (149 - x[k]) / c


print(
    "Top crude pair across minimum total changes",
    dict(Counter(max(pairs, key=lambda k: or1(x, k)) for x in ok)),
)


def cell(x, k):
    j, l = x[k[0]], x[k[1]]
    return [[x[k], j - x[k]], [l - x[k], x[""] - l - j + x[k]]]


def ph(x, k):
    j, l = x[k[0]], x[k[1]]
    return (x[k] * x[""] - j * l) / math.sqrt(j * l * (x[""] - j) * (x[""] - l))


def network(x, use_exact=False, show=False):
    co = [ph(x, k) for k in pairs]
    pv = [
        st.fisher_exact(cell(x, k)).pvalue
        if use_exact
        else st.chi2.sf(x[""] * ph(x, k) ** 2, 1)
        for k in pairs
    ]
    adj = st.false_discovery_control(pv)
    ans = {k: round(c, 3) for k, c, q in zip(pairs, co, adj) if q < 0.05}
    if show:
        for k, z, p, q in zip(pairs, co, pv, adj):
            print(k, x[k], fmt([z, p, q]))
        print(
            "Kept connections, mean retained phi",
            ans,
            fmt(np.mean([ph(x, k) for k in ans])),
        )
    return ans


# Coefficients transcribed from Fig 4 on PDF page 13.
target = {"EF": 0.428, "EA": 0.343, "FA": 0.404, "AC": 0.308}
control = {"EF": 0.242, "EA": 0.256}
for x in [X, fix, Y]:
    for exact in [False, True]:
        print(
            "Network for n",
            x[""],
            "EC",
            x["EC"],
            "test",
            "Fisher" if exact else "Pearson",
            "phi, P, BH P",
        )
        h = network(x, exact, True)
        if x != X:
            assert h == (target if x == fix else control)
# Holding Table 4, Table 6 and all triples and the quadruple fixed, allow ANY pair changes.
known = {}
for k, phi in target.items():
    vals = [v for v in range(X[""] + 1) if round(ph(X | {k: v}, k), 3) == phi]
    assert len(vals) == 1
    known[k] = vals[0]
total = sum(math.comb(i, 2) * v for i, v in enumerate(loadgroup(1)))
resid = total - sum(known.values())
unrestricted = [X | known | {"EC": j, "FC": resid - j} for j in range(resid + 1)]
possible = [v for v in unrestricted if valid(v)]
print("Identified by four rounded edge labels", known, "remaining total", resid)
print("EC, FC, Pearson and Fisher match Fig 4, three crude ORs EC FC AC")
for v in possible:
    print(
        v["EC"],
        v["FC"],
        network(v) == target,
        network(v, True) == target,
        fmt([or1(v, s) for s in ["EC", "FC", "AC"]]),
    )
print(
    "Minimum-change candidates with exact figure under Pearson",
    sum(network(v) == target for v in ok),
)
print(
    "Without restricting direction of change: Pearson, Fisher",
    [[v["EC"] for v in possible if network(v, t) == target] for t in [False, True]],
)
assert all(max(pairs, key=lambda k: or1(v, k)) == "AC" for v in possible)


# A test of different associations requires comparing groups directly.
# Fix both margins per arm and total overlap across arms. Under common odds
# the odds term is constant and cancels in the conditional probabilities.
def interaction(a, b, k):
    def ways(x):
        m, n, t = x[k[0]], x[k[1]], x[""]
        return {
            i: math.comb(m, i) * math.comb(t - m, n - i)
            for i in range(max(0, n + m - t), min(m, n) + 1)
        }

    u, v = ways(a), ways(b)
    w = {i: x * v[a[k] + b[k] - i] for i, x in u.items() if a[k] + b[k] - i in v}
    return sum(x for x in w.values() if x <= w[a[k]]) / sum(w.values())


for x in possible:
    p1 = [interaction(x, Y, j) for j in pairs]
    print(
        "EC",
        x["EC"],
        "direct interaction P in EF EA EC FA FC AC order",
        fmt(p1),
        "BH",
        fmt(st.false_discovery_control(p1)),
    )


def odds(row):
    (a, b), (c, d) = row
    return a * d / (b * c)


print("Within-group FA OR cancer, polyps", fmt([odds(cell(v, "FA")) for v in [X, Y]]))
# Odds and intervals for directly countable 2 by 2 tables.
z = st.norm.ppf(0.975)


def twos(j, n, l, m):
    u = np.array([[j, n - j], [l, m - l]])
    fisher = st.fisher_exact(u).pvalue
    pearson = st.chi2_contingency(u, correction=False).pvalue
    if np.min(u) == 0:
        return np.array([np.nan] * 4 + [fisher, pearson])
    point = math.log(odds(u))
    se = math.sqrt(np.sum(1 / u))
    return np.array(
        [
            *np.exp(point + se * np.array([0, -z, z])),
            2 * st.norm.sf(abs(point / se)),
            fisher,
            pearson,
        ]
    )


print("Odds ratio, Wald 95% limits and P, Fisher, Pearson. All crude")
for key in order:
    j, l = X[key], Y[key]
    print(key, j, l, "crude", fmt(twos(j, 149, l, 109)))
print("EC single repair", fmt(twos(53, 149, 7, 109)))


# Aggregate logistic models. No demographic or location adjustment.
def fit(x, yes, no):
    beta = np.zeros(x.shape[1])
    n = yes + no
    for _ in range(100):
        pr = expit(x @ beta)
        inf = x.T @ ((pr * (1 - pr) * n)[:, None] * x)
        step = np.linalg.solve(inf, x.T @ (yes - pr * n))
        beta += step
        if max(abs(step)) < 1e-10:
            break
    assert max(abs(x.T @ (yes - expit(x @ beta) * n))) < 1e-6
    se = np.sqrt(np.diag(np.linalg.inv(inf)))
    return np.column_stack(
        [
            np.exp(beta),
            np.exp(beta - z * se),
            np.exp(beta + z * se),
            2 * st.norm.sf(abs(beta / se)),
        ]
    )


def together(v):
    x = np.array([[1] + [int(c in i) for c in M] for i in v])
    return fit(
        x, np.array(list(invert(v).values())), np.array(list(invert(Y).values()))
    )[1:]


print("Simultaneous indicator models without patient covariates, EFAC order")
for v in possible:
    print("EC", v["EC"], "ORs", fmt(together(v)[:, 0]))
for c, r in zip(M, together(fix)):
    print(c, "single repair", fmt(r))
fits = np.array([together(v) for v in ok])
for i, c in enumerate(M):
    print(
        "All minimum-distance reconstructions",
        c,
        "range of OR and largest P",
        fmt([fits[:, i, 0].min(), fits[:, i, 0].max(), fits[:, i, 3].max()]),
    )
g1, g0 = [np.array(loadgroup(i)) for i in [1, 2]]
print(
    "Unadjusted excess per additional detection",
    fmt(fit(np.column_stack([np.ones(5), np.arange(5)]), g1, g0)[1]),
)
for i in range(1, 5):
    print(
        "Count vs none, unadjusted categorical Firth point (saturated split)",
        i,
        fmt((g1[i] + 0.5) * (g0[0] + 0.5) / ((g0[i] + 0.5) * (g1[0] + 0.5))),
    )
print(
    "All four versus all other patterns, two-sided Fisher",
    fmt(st.fisher_exact([[36, 113], [0, 109]]).pvalue),
)


# Standard model-based logistic Wald intervals. If a binary predictor splits
# n0/n1 rows its residual information is at most n0*n1/(4*(n0+n1)).
# For a binary outcome the same expression follows from the intercept score.
def floor(r, s):
    return 2 * math.sqrt(1 / r + 1 / s)


def maxse(cell):
    _, l, h = triple(cell)
    return math.log((h + 0.005) / (l - 0.005)) / (2 * z)


print("Smallest possible SE at n=149 with a binary predictor", fmt(4 / math.sqrt(149)))
print(
    "T2/T3-4, N0/N1-2 or N0/all others",
    fmt([floor(10, 139), floor(15, 133), floor(15, 134)]),
)
fail = []
# Standard binary contrasts. The extra N3 counted as positive weakens this check.
for tab, rows in [
    (7, [(6, 33), (15, 10), (17, 15), (19, 15)]),
    (8, [(2, 55), (3, 49), (4, 5), (6, 8), (7, 26)]),
]:
    for i, present in rows:
        r = a[tab - 1][i]
        for ic, c in enumerate(M):
            key = r[ic * 3 + 1]
            sup = maxse(key)
            bound = max(floor(present, 149 - present), floor(X[c], 149 - X[c]))
            if sup < bound:
                fail.append((tab, i, c))
                print(
                    "T",
                    tab,
                    r[0],
                    c,
                    key,
                    "rounded upper SE and standard lower bound",
                    fmt([sup, bound]),
                )
print("Below Wald width floor out of 36 binary intervals", len(fail))
assert len(fail) == 9
print(
    "Minimum n for a binary predictor at widest rounded KRAS exon 2 interval",
    math.ceil(16 / maxse(a[7][3][10]) ** 2),
)
for i in range(3, 7):
    print(
        "Table 9 burden vs none",
        i - 2,
        "SE high, lower bound",
        fmt([maxse(a[8][i][1]), floor(g1[0], g1[i - 2])]),
    )
# With an ordered (rather than binary) predictor the unit and information change.
for index, group in [
    ("T", np.repeat([2, 3, 4], [10, 40, 99])),
    ("N", np.repeat([0, 1, 2, 3], [15, 64, 69, 1])),
]:
    print(
        "Illustration per unit of ordinal stage, design-only SE floor",
        index,
        fmt(2 / np.sqrt(sum((group - group.mean()) ** 2))),
    )

# Transcribed probabilities and re-computation of multiplicity families.
print("Table 2, crude OR, limits, Wald, Fisher, Pearson, printed P")
t = a[1]
for i in [2, 5, 6, 11, 12, 13, 14, 15, 17, 18, 19]:
    row = t[i]
    u = nc(row[-4])
    v = nc(row[-3])
    r, s = (u + 30, v + 24) if i in (5, 6) else (149, 109)
    print(row[0], fmt(twos(u, r, v, s)), row[-2])
print(
    "Independent age test, rounded summaries equal variance, Welch",
    fmt(
        [
            st.ttest_ind_from_stats(59.5, 11.6, 149, 58.5, 9.7, 109, equal_var=e).pvalue
            for e in [True, False]
        ]
    ),
)
print(
    "Location omnibus chi-square P",
    fmt(st.chi2_contingency([[30, 53, 66], [24, 65, 20]]).pvalue),
)
for tno in (7, 8, 9, 10):
    rows = a[tno - 1]
    if tno in [7, 8]:
        vals = [r[-12:] for r in rows[2:] if len(r) == 13 and r[2] != "NE"]
    if tno == 9:
        vals = [r[1:4] for r in rows[3:]]
    if tno == 10:
        vals = [r[-12:] for r in rows[2:] if len(r) == 14]
    y = np.array([[float(z) for z in r[1::3]] for r in vals])
    printed = np.array([[float(z) for z in r[2::3]] for r in vals])
    within = st.false_discovery_control(y, axis=0)
    full = st.false_discovery_control(y.ravel()).reshape(y.shape)
    fitted = full if tno == 10 else within
    print(
        "BH Table, tests, difference from printed for within column and full table, min raw, min fitted, min full",
        tno,
        y.size,
        fmt(
            [
                abs(within - printed).max(),
                abs(full - printed).max(),
                y.min(),
                fitted.min(),
                full.min(),
            ]
        ),
    )
    assert abs(fitted - printed).max() < 0.000501
print(
    "Nominal exon 3 F result", a[7][4][4:7], "nominal KRAS load E result", a[9][2][2:5]
)
# Compare Fig 2 centers and CIs to Table 4 in embedded raster pixels.
pix = fitz.Pixmap(d0, next(q[0] for q in d0[10].get_images() if q[2] == 915))
gray = (
    np.frombuffer(pix.samples, np.uint8)
    .reshape(pix.height, pix.width, pix.n)
    .mean(axis=2)
)


def runs(m):
    z = np.flatnonzero(m)
    return [
        (int(d[0]), int(d[-1]))
        for d in np.split(z, np.where(np.diff(z) != 1)[0] + 1)
        if len(d)
    ]


mask = np.arange(gray.shape[1]) > 543
ticks = runs((gray[261:269].min(0) < 95) & mask)
positions = np.array([sum(pair) / 2 for pair in ticks])
axis = np.log([0.5, 1, 2, 5, 10, 20])
coef = np.polyfit(axis, positions, 1)
for i, yy in enumerate([44, 105, 165, 225]):
    point = max(
        runs((gray[yy - 4 : yy + 5].min(0) < 95) & mask), key=lambda iv: iv[1] - iv[0]
    )
    ends = max(
        runs((gray[yy - 5 : yy + 6].min(0) < 235) & mask), key=lambda iv: iv[1] - iv[0]
    )
    vals = triple(a[3][i + 1][5])
    gap = np.abs(np.polyval(coef, np.log(vals)) - [sum(point) / 2, *ends])
    print(
        "Figure 2",
        i + 1,
        "Table 4 values",
        fmt(vals),
        "absolute gaps in native pixels",
        fmt(gap),
    )
    assert gap.max() < 3
for j, part in enumerate(doc[0].get_text().split("Supplementary Table ")[1:], 1):
    print("Supplementary table, number of summary +/- symbols", j, part.count("±"))
print("Supplementary tables do not contain patient rows or model coefficients.")
# Compare older public genetic summary and antecedent citation.
ab = json.loads((root / "earlycross.json").read_text("utf-8"))["message"][
    "abstract"
].replace(",", ".")
print(
    "Earlier article group sizes and reported years",
    *[c in ab for c in ["149", "109", "2022", "2024"]],
)
for g, n in [(1, 149), (2, 109)]:
    for i in [12, 11, 19]:
        value = nc(a[1][i][-5 + g])
        pct = f"{100 * value / n:.1f}%"
        print(
            "Giang 2026 Table 2",
            a[1][i][0],
            value,
            n,
            pct,
            "in 2025 abstract",
            pct in ab,
        )
        assert pct in ab
ref = next(r for r in paper.select("ref") if "1525609" in str(r))
print(
    "Xia reference",
    ref.label.get_text(strip=True),
    "healthy controls in citing sentence",
    any(
        "healthy controls" in t.parent.get_text(" ", strip=True)
        for t in paper.find_all("xref", rid=ref["id"])
    ),
)
adj = next(
    r
    for r in article(xia).select("table-wrap")[1].select("tr")
    if "adjacent colorectal tissue" in str(r).lower()
)
print(
    "Xia paired study and observation totals",
    *[t.get_text(strip=True) for t in adj.find_all("td")[1:3]],
)
print(
    "Earlier Xia Figure 2, three adjacent-comparison control denominators", 197, 30, 53
)

assert "conventional adenomas show dysplastic" in article(pathology).get_text(
    " ", strip=True
)
assert "N2b" in (root / "nci.html").read_text("utf-8")
print("Table 2 polyp groups", *[nc(r[-3]) for r in a[1][7:11]])
print("Cancer T and N categories", *[nc(r[-1]) for r in a[2][7:14]])


# Enumerate all possible separate-sex or separate-location tables under the margins.
def mh_bounds(ng, mg, a0, c0):
    def possible(sz, total):
        for front in product(
            *(range(max(0, total + n - sum(sz)), min(n, total) + 1) for n in sz[:-1])
        ):
            last = total - sum(front)
            if 0 <= last <= sz[-1]:
                yield front + (last,)

    n = np.asarray(ng)
    m = np.asarray(mg)
    A = np.array(list(possible(n, a0)), dtype=float)
    C = np.array(list(possible(m, c0)), dtype=float)
    upper = (A / (n + m)) @ (m - C).T
    lower = ((n - A) / (n + m)) @ C.T
    ratio = np.divide(upper, lower, out=np.full_like(upper, np.inf), where=lower != 0)
    return (
        ratio.size,
        fmt(ratio[(lower > 0)].min()),
        int(((lower == 0) & (upper == 0)).sum()),
    )


print("Marker, strata, allocations, min defined MH OR, undefined 0/0 count")
for key in M:
    for ng, mg in [([102, 47], [91, 18]), ([30, 53, 66], [24, 65, 20])]:
        print(key, len(ng), mh_bounds(ng, mg, X[key], Y[key]))

for key in ["E", "C"]:
    for den in [91, 18]:
        support = list(range(max(0, Y[key] - (109 - den)), min(den, Y[key]) + 1))
        print(
            "Polyp subgroup sensitivity",
            key,
            den,
            "positive range",
            support[0],
            support[-1],
            "smallest reversing value",
            next((v for v in support if X[key] / 149 < v / den), "none"),
        )
    if Y[key] < 91:
        print(
            "Min OR versus group of 91",
            key,
            fmt(X[key] * (91 - Y[key]) / (149 - X[key]) / Y[key]),
        )
print("Finishing cross-check", len(ok), len(possible))
