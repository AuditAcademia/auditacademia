"""Reconcile Chen et al., Medicine 2019, with Figure 3 and six later tables.
Group order is always high then low/negative bacterial DNA. All examples with
invented counts or censor patterns are constructive checks only.
"""

import sys, math
from pathlib import Path
from decimal import Decimal as D
from fractions import Fraction
import pymupdf as fitz
import numpy as np
from bs4 import BeautifulSoup
from scipy.stats import chi2_contingency, chi2, norm, t, levene, fisher_exact, ttest_ind
from scipy.optimize import brentq

main, *after = map(Path, sys.argv[1:])
pdf = fitz.open(main / "article.pdf")
text = [" ".join(page.get_text().split()) for page in pdf]
assert len(text) == 7 and "Prognostic impact" in text[0]
for token in [
    "1.829 .018",
    "1.710 .001",
    "1.910",
    "14 (56.0) 36 (54.5)",
    "17 (68.0) 22 (33.3)",
    "15 (60.0) 17 (25.8)",
]:
    assert token in text[3], token
assert all(
    tk in text[4] for tk in ["4.293 .014", "2.094", "9.378 .023", "1.038", "2.243"]
)
print("TABLE 1 | numbers are transcribed from PDF page 4 | groups 25 and 66")


def moments(n, m, s):
    # Feasible integer sums and sum of squares, assuming sample SD and rounding
    # to two and three places. Including both half-unit bounds is conservative.
    out = []
    for S in range(
        math.ceil(n * (D(m) - D(".005"))), math.floor(n * (D(m) + D(".005"))) + 1
    ):
        limits = [
            Fraction(S * S, n) + (n - 1) * Fraction(D(s) + D(sign)) ** 2
            for sign in ["-.0005", ".0005"]
        ]
        for Q in range(math.ceil(limits[0]), math.floor(limits[1]) + 1):
            if Q % 2 == S % 2:
                out.append((S, Q))
    assert len(out) == 1, out
    S, Q = out[0]
    return S, Q, S / n, (Q - S * S / n) / (n - 1)


def twot(n, m, u, v, x, y):
    den = (v * (n - 1) + y * (m - 1)) / (n + m - 2)
    dp = n + m - 2
    tp = (u - x) / math.sqrt(den * (1 / n + 1 / m))
    a = v / n
    b = y / m
    tw = (u - x) / math.sqrt(a + b)
    dw = (a + b) ** 2 / (a * a / (n - 1) + b * b / (m - 1))
    return np.array([tp, 2 * t.sf(abs(tp), dp), tw, dw, 2 * t.sf(abs(tw), dw)])


M = {}
pv = {}
wpv = {}
continuous = {
    "age": ("58.72", "12.638", "58.52", "10.421", 0.079, 0.298),
    "BMI": ("22.55", "2.875", "22.65", "2.983", -0.137, 0.638),
    "total": ("27.44", "25.213", "20.70", "10.141", 1.829, 0.018),
    "positive": ("3.80", "7.974", "1.74", "3.531", 1.710, 0.001),
}
for name, (u, v, x, y, st, p) in continuous.items():
    r = twot(25, 66, float(u), float(v) ** 2, float(x), float(y) ** 2)
    print(
        name,
        "printed t P",
        st,
        p,
        "P at df89",
        round(2 * t.sf(abs(st), 89), 8),
        "lower bound for two-sided t tail given rounding",
        round(2 * norm.sf(abs(st) + 0.0005), 8),
    )
    print(" from mean and SD as printed: pooled t P / Welch t df P", r.round(8))
    if name != "BMI":
        h = moments(25, u, v)
        l = moments(66, x, y)
        M[name] = (h, l)
        r = twot(25, 66, *h[2:], *l[2:])
        print(
            " integer constraints (S,Q)",
            h[:2],
            l[:2],
            "pooled t P / Welch t df P",
            r.round(8),
        )
        assert round(r[0], 3) == st
    pv[name] = r[1]
    wpv[name] = r[-1]
# Counterexample to a unique diagnosis: both P values fit variance tests on
# invented data with the same summary statistics. It does not identify any patient.
total = (
    [10] * 2
    + [11] * 4
    + [17] * 4
    + [18] * 3
    + [24, 25, 25, 27, 28, 28, 28, 42, 42, 48, 48, 135],
    [6] * 6
    + [11] * 6
    + [13] * 6
    + [14]
    + [17] * 6
    + [18] * 6
    + [19] * 5
    + [20] * 2
    + [22] * 6
    + [23] * 6
    + [25] * 5
    + [36] * 6
    + [38] * 3
    + [49, 53],
)
positive = (
    [0] * 15 + [2] * 5 + [5, 11, 14, 25, 30],
    [0] * 36 + [1] * 13 + [2] * 9 + [5, 8, 10, 11, 11, 11, 11, 17],
)
for a, b, n, stages in zip(total, positive, (25, 66), ([15, 5, 5], [36, 22, 8])):
    assert len(a) == len(b) == n and all(y <= x for x, y in zip(a, b))
    assert [b.count(0), sum(0 < i <= 3 for i in b), sum(i > 3 for i in b)] == stages
for name, row in [("total", total), ("positive", positive)]:
    assert [(sum(x), sum(y * y for y in x)) for x in row] == [r[:2] for r in M[name]]
    lp = levene(*row, center="mean").pvalue
    assert (
        round(lp, 3) == continuous[name][-1]
        and abs(ttest_ind(*row).pvalue - pv[name]) < 1e-11
    )
    print(
        "Synthetic only:",
        name,
        "Levene P",
        round(lp, 9),
        "pooled t P",
        round(pv[name], 9),
    )

for nm in ["total", "positive"]:
    h, l = M[nm]
    diff = h[2] - l[2]
    w = twot(25, 66, *h[2:], *l[2:])
    margin = t.isf(0.025, w[-2]) * math.sqrt(h[3] / 25 + l[3] / 66)
    print(
        nm,
        "difference and Welch 95% CI",
        np.round([diff, diff - margin, diff + margin], 6),
        "some individual >= Q/S",
        math.ceil(h[1] / h[0]),
        math.ceil(l[1] / l[0]),
    )
print(
    "TABLE 1 | categorical | displayed statistic and P / recomputed Pearson / two-sided Fisher if binary / smallest expected count"
)
cat = {
    "sex": ([17, 8], [38, 28], 0.824, 0.364),
    "location": ([2, 3, 9, 7, 4], [13, 12, 16, 15, 10], 3.055, 0.549),
    "differentiation": ([4, 19, 2], [15, 44, 7], 0.746, 0.689),
    "T": ([3, 3, 19], [4, 24, 38], 5.442, 0.066),
    "N": ([15, 5, 5], [36, 22, 8], 1.971, 0.373),
    "stage": ([15, 10], [36, 30], 0.219, 0.64),
    "nerve": ([17, 8], [22, 44], 8.898, 0.003),
    "vascular": ([15, 10], [17, 49], 9.325, 0.002),
    "KRAS": ([14, 11], [36, 30], 0.219, 0.64),
    "BRAF": ([1, 24], [6, 60], 0.662, 0.416),
    "MSI": ([21, 4], [40, 26], 1.910, 0.034),
}


def odds(a, b, c, d):
    f = a * d / (b * c)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return (f * np.exp(norm.isf(0.025) * se * np.array([0, -1, 1]))).round(6).tolist()


exact = {}
for nm, (a, b, s, p) in cat.items():
    assert sum(a) == 25 and sum(b) == 66
    c, pr, df, e = chi2_contingency([a, b], correction=False)
    pv[nm] = pr
    wpv[nm] = pr
    if len(a) == 2:
        exact[nm] = fisher_exact([a, b]).pvalue
    print(
        nm,
        s,
        p,
        round(c, 7),
        round(pr, 7),
        round(exact.get(nm, math.nan), 7),
        round(e.min(), 3),
    )
    if len(a) == 2:
        print(" odds ratio and log-Wald 95% CI", odds(*a, *b))
    if nm == "location":
        print(" Figure 2 fractions %", np.round(100 * np.array(a) / np.add(a, b), 1))
print("Any N1/N2 vs N0", odds(10, 15, 30, 36), "Pearson P", round(pv["stage"], 7))


def holm(x):
    out = {}
    last = 0
    for n in sorted(x, key=x.get):
        out[n] = last = min(1, max(last, x[n] * (len(x) - len(out))))
    return {i: round(y, 7) for i, y in out.items()}


for m in [pv, {x: pv[x] for x in cat}, wpv | exact]:
    print("Exploratory Holm", len(m), holm(m))
print(
    "TABLE 2 | univariate | plausible ungrouped or category df checks. Unknown cuts remain unresolved."
)
uv = {
    "sex": (0.262, 0.609, 1),
    "age": (6.215, 0.067, None),
    "BMI": (0.331, 0.565, 1),
    "location": (3.764, 0.439, 4),
    "Fn": (4.293, 0.014, 1),
    "differentiation": (0.015, 0.993, 2),
    "T": (0.085, 0.770, 2),
    "N": (1.549, 0.213, 2),
    "stage": (0.007, 0.934, 1),
    "MSI": (9.378, 0.023, 1),
    "nerve": (7.369, 0.007, 1),
    "vascular": (1.39, 0.238, 1),
    "BRAF": (0.534, 0.465, 1),
    "KRAS": (0.175, 0.676, 1),
    "node metastasis": (0.007, 0.934, 1),
}
for nm, (v, p, df) in uv.items():
    eps = 0.005 if nm == "vascular" else 0.0005
    fits = [
        d
        for d in range(1, 91)
        if chi2.sf(v + eps, d) <= p + 0.0005 and chi2.sf(v - eps, d) >= p - 0.0005
    ]
    print(
        nm,
        v,
        p,
        "df 1",
        round(chi2.sf(v, 1), 7),
        "if all Table 1 levels",
        round(chi2.sf(v, df), 7) if df else "?",
        "integer df match",
        fits,
    )
print(
    "TABLE 2 | adjusted | printed HR lower upper P | CI geometric midpoint | Wald P inferred from printed HR and interval width | compatible rounding bounds"
)
adj = {
    "Fn": (2.094, 1.178, 8.122, 0.032),
    "differentiation": (0.727, 0.161, 3.289, 0.697),
    "T": (0.858, 0.361, 2.037, 0.728),
    "N": (1.087, 0.466, 2.533, 0.847),
    "MSI": (2.243, 1.136, 5.865, 0.039),
    "nerve": (2.529, 1.038, 6.163, 0.051),
    "vascular": (0.960, 0.405, 2.274, 0.926),
    "BRAF": (2.096, 0.503, 8.742, 0.31),
    "KRAS": (0.903, 0.393, 2.073, 0.809),
}
for nm, (h, l, u, p) in adj.items():

    def calc(x, y, z):
        return 2 * norm.sf(abs(math.log(x)) * 2 * norm.isf(0.025) / math.log(z / y))

    e = 0.0005
    ep = 0.005 if nm == "BRAF" else e
    geom = math.sqrt(l * u)
    center = (
        math.sqrt((l - e) * (u - e)) <= h + e and math.sqrt((l + e) * (u + e)) >= h - e
    )
    lim = [calc(h + i, l + j, u + k) for i in [-e, e] for j in [-e, e] for k in [-e, e]]
    print(
        nm,
        h,
        l,
        u,
        p,
        round(geom, 6),
        round(calc(h, l, u), 6),
        "center possible",
        center,
        "P in outer bounds",
        min(lim) <= p + ep and max(lim) >= p - ep,
    )
print(
    "If high requires strictly above the median of 25 positives, at most 12 are high. To include all 25 at or above median requires >=13 tied at the minimum or a different definition."
)

# Figure 3. Native image, measured axis ticks x 123..793 for 0..80,
# y 75.5..739.5 for 1..0. Inspect verticals to tell crosses from steps:
# green line levels off after x~566, later bars cross its flat level.
raw = fitz.Pixmap(pdf, pdf[4].get_images()[0][0])
img = fitz.Pixmap(fitz.csRGB, raw)
r, g, b = (
    np.frombuffer(img.samples, dtype=np.uint8)
    .reshape(img.h, img.w, 3)
    .astype(int)
    .transpose(2, 0, 1)
)


def verticals(mask):
    m = mask[:749, :800]
    a = np.flatnonzero(m.sum(0) > 4)
    out = []
    for b in np.split(a, np.where(np.diff(a) > 1)[0] + 1):
        i, j = int(b.min()), int(b.max())
        y = np.flatnonzero(m[:, i : j + 1].any(1))
        time = round(((i + j) / 2 - 123.25) / 8.37)
        out.append((time, i, j, int(y[0]), int(y[-1])))
    return out


def extract(m, high):
    steps = {}
    marks = []
    pix = verticals(m)
    for t0, i, j, y1, y2 in pix:
        if y2 - y1 > 17 if high else i < 570:
            steps[t0] = (
                round((y2 - y1 - 1) * (25 if high else 66) / 664)
                if t0 != 67
                else "late"
            )
        else:
            marks.append(t0)
    return steps, marks, pix


h, ch, ph = extract((b - g > 28) & (b - r > 32), True)
l, cl, pl = extract((g - b > 20) & (g - r > 45), False)
print("FIGURE 3 | verticals (time,x0,x1,y0,y1)")
print("high", ph)
print("low", pl)
assert h.pop(67) == "late"
assert h == {15: 1, 18: 1, 20: 2, 22: 1, 24: 1, 28: 1, 34: 1, 40: 1, 54: 1, 55: 1}
assert l == {
    16: 1,
    19: 1,
    20: 2,
    25: 4,
    26: 1,
    28: 2,
    29: 1,
    30: 1,
    31: 1,
    38: 1,
    39: 1,
    53: 1,
}
assert ch == [60, 61, 62, 64, 65, 68, 70] and cl == list(range(54, 74)) + [76, 79]
print("interpreted early deaths", h, l, "censor marks", ch, cl)
# At t=67 survival falls from .56 to ~.42. Allow final plotted y within
# two pixels of 461. At least five distinct censors before, two after.
late = [
    (a, d)
    for a in range(3, 14 - 5 + 1)
    for d in range(1, a - 2 + 1)
    if abs(75.5 + 664 * (1 - 14 / 25 * (1 - d / a)) - 461) <= 2
]
print("late high risks and deaths", late)
assert late == [(4, 1), (8, 2)]


def part(a, b, d, e):
    n = a + b
    k = d + e
    return np.array([d - k * a / n, a * b * k * (n - k) / (n * n * (n - 1))])


A = 25
B = 66
starts = []
for tm in sorted(h.keys() | l.keys()):
    if tm >= 55:
        break
    d, e = h.get(tm, 0), l.get(tm, 0)
    starts.append((A, B, d, e))
    A -= d
    B -= e
assert (A, B) == (15, 49)
base = np.sum([part(*q) for q in starts], axis=0)


def cox(risk, method):
    # One binary indicator. Efron removes a fraction of tied failures.
    u, v = [], []
    for a, b, d, e in risk:
        for i in range(d + e):
            w = i / (d + e) if method == "efron" else 0
            u.append(a - w * d)
            v.append(b - w * e)
    u, v = np.array(u), np.array(v)
    dh = sum(row[2] for row in risk)

    def pp(z):
        return u / (u + v * math.exp(-z))

    beta = brentq(lambda z: dh - pp(z).sum(), -12, 12)
    p = pp(beta)
    se = 1 / math.sqrt(p @ (1 - p))
    return beta, se


# j low censors at 54. At least one censor on each of the 12 marks 55..66
# and on each of the nine marks at 67 or later. Deaths precede censors at ties.
comb = []
for j in range(1, 49 - 21 + 1):
    for low in range(9, 49 - j - 12 + 1):
        for high, dead in late:
            x = (15, 49 - j, 1, 0)
            y = (high, low, dead, 0)
            O, V = base + part(*x) + part(*y)
            cv = O**2 / V
            pr = chi2.sf(cv, 1)
            bb, se = cox(starts + [x, y], "breslow")
            ef, es = cox(starts + [x, y], "efron")
            comb.append((cv, pr, j, high, low, dead, O, V, bb, se, ef, es))
arr = np.array(comb)
print(
    "Conditional risk summaries",
    len(comb),
    "min/max chi2 P j high low deaths67 O-E V Breslow logHR SE Efron logHR SE",
)
print(arr.min(0).round(7))
print(arr.max(0).round(7))
print(
    "rounding to P=.038",
    sum(np.round(arr[:, 1], 3) == 0.038),
    "to P=.014",
    sum(np.round(arr[:, 1], 3) == 0.014),
)
matches = [q for q in comb if round(q[0], 3) == 4.293]
assert len(matches) == 1 and len(comb) == 812
fit = matches[0]
print("matching statistic", np.round(fit, 9))


def ci(x, s):
    return np.exp(x + s * norm.isf(0.025) * np.array([0, -1, 1])).round(6)


for i, method in [(8, "Breslow"), (10, "Efron")]:
    print(
        method,
        "HR range",
        np.exp([arr[:, i].min(), arr[:, i].max()]).round(6),
        "HR CI at match",
        ci(*fit[i : i + 2]),
    )


def doc(path):
    return BeautifulSoup((path / "article.xml").read_bytes(), "xml")


def clean(s):
    return " ".join(s.split())


def txt(a):
    return clean(a.get_text(" ", strip=True))


def getrow(p, index, keys):
    row = next(
        [txt(t) for t in r.select("th,td")]
        for r in doc(p).select("table-wrap")[index - 1].select("tr")
        if all(k in txt(r) for k in keys)
    )
    return row


met, kim, john, ran, zhang, greco, mima, li, kim16 = after
me = doc(main)
refs = me.select("ref")
assert len(refs) == 36
biblio = BeautifulSoup((main / "reference1.xml").read_bytes(), "xml")
pr = {a.PMID.text: a.ArticleTitle.get_text() for a in biblio.select("PubmedArticle")}
print("CITATION AND REUSE | article and PubMed bibliography")
for i in [3, 21, 22, 26, 27, 32, 33]:
    pm = refs[i - 1].select_one('pub-id[pub-id-type="pmid"]').text
    print("ref", i, "PMID", pm)
    assert pm in pr
assert "pregnant mice" in pr["15039352"] and "mortality" in txt(
    me.select_one("xref[rid=R33]").find_parent("p")
)
assert "metastatic" in pr["25337750"] and "1/44" in txt(doc(kim16))
print(
    "Ref 33 studies a different outcome in pregnant mice. Ref 3 human mortality, high vs negative, rows below"
)
for k in ["High", "Negative"]:
    print(getrow(mima, 2, [k]))
litext = txt(BeautifulSoup((li / "liw.html").read_bytes(), "lxml"))
assert "52 out of 88" in litext and "0 out of 13" in litext
print(
    "Ref 32. Tumor vs matched tissue excess. Two-sided Fisher 52/88 vs 0/13",
    round(fisher_exact([[52, 36], [0, 13]]).pvalue, 9),
)
assert "MSI-L/MSS" in txt(me) and "25 out of 91" in txt(me)
for p, i, key, val in [
    (met, 1, ["Yanglong Chen"], "35"),
    (kim, 1, ["Chen", "2019"], "25"),
    (john, 1, ["Chen", "2019"], "55"),
    (ran, 1, ["Chen", "2019"], "2.094"),
    (zhang, 3, ["Chen", "2019"], "lymph node"),
    (greco, 12, ["Chen", "2019"], "0.038"),
]:
    row = getrow(p, i, key)
    assert val in " ".join(row), row
    print(
        "PMID",
        doc(p).select_one('article-id[pub-id-type="pmid"]').text,
        "Table",
        i,
        "checked",
        val,
    )
print(
    "printed 25/91 percent",
    round(2500 / 91, 4),
    "if high were half the positives",
    round(5000 / 91, 4),
)
# Huangfu et al. Figure 2A, in plotted order. Printed pairs are log HR and SE.
osrows = [
    (21, 1.22190377, 0.56666349),
    (12, 0.30133511, 0.20895092),
    (8, 0.458458, 0.68874618),
    (20, 0.3120042, 0.24269476),
    (7, 0.25586514, 0.10475193),
    (11, 0.52550842, 0.51422424),
    (15, 0.61371483, 0.45678529),
    (17, 0.38335926, 0.47957915),
    (16, 0.68199271, 0.35193364),
]


def pool(x):
    y = np.array(x)
    w = 1 / y[:, 2] ** 2
    return ci(np.average(y[:, 1], weights=w), 1 / math.sqrt(sum(w)))


assert fit[8] > osrows[5][1]
print("Huangfu Figure 2A, Chen", ci(*osrows[5][1:]), "OS fixed original", pool(osrows))
others = [q for q in osrows if q[0] != 11]
print(
    "without Chen",
    pool(others),
    "replace only with conditional Efron",
    pool(others + [(11, *fit[-2:])]),
)
vals = np.array([pool(others + [(11, *x[-2:])]) for x in comb])
print("OS conditional replacements min/max HR CI", vals.min(0), vals.max(0))
print(
    "These substitutions diagnose sensitivity only. Censoring and the adjusted model are not recoverable from the figure."
)
print("MSI / BRAF / KRAS only, Holm", holm({q: pv[q] for q in ["MSI", "BRAF", "KRAS"]}))
