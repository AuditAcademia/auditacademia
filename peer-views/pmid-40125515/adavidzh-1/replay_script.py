"""Audit Xia et al. (2025) on ETBF in colorectal cancer. Aggregate output only."""

from pathlib import Path
import math, sys, re
from collections import Counter
from itertools import combinations, product
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import pymupdf as fitz
from bs4 import BeautifulSoup as BS
import numpy as np
import scipy.stats as st
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

p, vil, sha, per, hag, jas, kho, oli, pic, zam, zho, gia, dru, sou, tak = map(
    Path, sys.argv[1:]
)


def article(d):
    return BS((d / "article.xml").read_bytes(), "xml")


def tables(d):
    return [
        [
            [a.get_text(" ", strip=True) for a in r.select("th,td")]
            for r in t.select("tr")
        ]
        for t in article(d).select("table-wrap")
    ]


def docx(f):
    with ZipFile(f) as z:
        return ET.fromstring(z.read("word/document.xml"))


def dt(f):
    return [
        [
            [
                "".join(u.text or "" for u in c.iter() if u.tag.endswith("}t")).strip()
                for c in r.findall("{*}tc")
            ]
            for r in t.findall("{*}tr")
        ]
        for t in docx(f).findall(".//{*}tbl")
    ]


def s(v):
    return " ".join(f"{a:.7g}" for a in np.atleast_1d(v))


def num(t):
    return [int(i) for i in re.findall(r"\d+", t)]


def first(cells):
    return [num(cell)[0] for cell in cells]


src = article(p)
notes = " ".join(
    "".join(w.itertext()) for w in docx(p / "DataSheet1.docx").findall(".//{*}p")
)
print(
    "Supplementary Data Sheet 1 paragraphs, tables",
    len(docx(p / "DataSheet1.docx").findall(".//{*}p")),
    len(dt(p / "DataSheet1.docx")),
)
assert "OR is the ratio" in notes and "I²" in notes
t1, t2, t3, t4, t5 = tables(p)


def authors(t):
    return [row[0].split()[0] for row in t[1:]]


n2, n3 = authors(t4), authors(t5)
print("Fig 1 screening", 2126 - 480, 2126 - 480 - 1595, 51 - 14)
print(
    "Table 1 no. studies, sum of sample column, NOS, methods, designs",
    len(t1) - 1,
    sum(sum(num(r[7])) for r in t1[1:]),
    *[dict(Counter(row[i].upper() for row in t1[1:])) for i in (9, 3, 2)],
)
print(
    "Toprak DOI in references",
    sum("01494.x" in str(r) for r in src.select("ref")),
    "and in each forest",
    n2.count("Toprak"),
    n3.count("Toprak"),
)

# Xia Fig. 2, in plot order. The final named paper before Zamani is Viljoen.
fig2 = [
    (23, 26, 24, 37),
    (19, 60, 5, 60),
    (11, 31, 2, 31),
    (19, 71, 7, 71),
    (18, 40, 6, 40),
    (12, 197, 11, 197),
    (30, 94, 13, 62),
    (25, 81, 6, 25),
    (4, 29, 23, 162),
    (5, 30, 3, 30),
    (21, 73, 5, 59),
    (14, 54, 15, 53),
    (11, 26, 2, 52),
]

fig3 = [
    (8, 11, 12, 12),
    (7, 37, 12, 23),
    (6, 14, 12, 26),
    (8, 108, 4, 89),
    (8, 35, 20, 58),
    (9, 26, 16, 55),
    (14, 51, 7, 22),
    (28, 44, 41, 48),
]


def mh(rows):
    a, na, c, nc = np.array(rows, dtype=float).T
    b, d = na - a, nc - c
    cc = 0.5 * (np.minimum.reduce([a, b, c, d]) == 0)
    a, b, c, d = [x + cc for x in [a, b, c, d]]
    n = a + b + c + d
    rs = a * d / n
    ss = b * c / n
    R, S = sum(rs), sum(ss)
    m = np.log(R / S)
    p = (a + d) / n
    q = (b + c) / n
    ve = (sum(p * rs) / R**2 + sum(p * ss + q * rs) / (R * S) + sum(q * ss) / S**2) / 2
    eff = np.log(rs / ss)
    var = 1 / a + 1 / b + 1 / c + 1 / d
    fw = 1 / var
    Q = sum(fw * (eff - m) ** 2)
    df = len(a) - 1
    tau = max(0, (Q - df) / (sum(fw) - sum(fw**2) / sum(fw))) if df else 0
    vw = 1 / (var + tau)
    r = sum(vw * eff) / sum(vw)

    def ci(v, se):
        return np.r_[
            np.exp([v, v - 1.95996398454 * se, v + 1.95996398454 * se]),
            2 * st.norm.sf(abs(v / se)),
        ]

    return dict(
        fixed=ci(m, math.sqrt(ve)),
        random=ci(r, 1 / math.sqrt(sum(vw))),
        Q=Q,
        I=100 * max(0, (Q - df) / Q) if df and Q else 0,
        tau=tau,
        W=ss / S,
        R=vw / sum(vw),
        y=eff,
        v=var,
    )


assert (
    n2
    == "Boleij Haghi Jasemi Keenan Khodaverdi Matsumiya Oliero Périchon Piciocchi Shariati Toprak Viljoen Zamani".split()
)
assert n3 == "Boleij Haghi Khodaverdi Matsumiya Oliero Périchon Toprak Zhou".split()


def report(name, rows):
    h = mh(rows)
    print(
        name,
        "k",
        len(rows),
        "a,n,c,n",
        *np.sum(rows, axis=0),
        "Q I2 tau2",
        s([h["Q"], h["I"], h["tau"]]),
        "MH",
        s(h["fixed"]),
        "random",
        s(h["random"]),
    )
    return h


print("Within each model: odds ratio, lower, upper, two-sided P")
v2 = report("Fig 2", fig2)
v3 = report("Fig 3", fig3)
doc = fitz.open(p / "article.pdf")
for names, rows, tab, method, h, page, off in [
    (n2, fig2, t4, "random", v2, 3, 28),
    (n3, fig3, t5, "fixed", v3, 4, 56),
]:
    errors = []
    dr = doc[page].get_drawings()
    axis = next(
        d["items"]
        for d in dr
        if len(d["items"]) == 2 and d["rect"].x0 > 410 and d["rect"].height > 75
    )
    x0, y0, y1 = axis[0][1].x, axis[0][1].y, axis[0][2].y
    xp = next(
        d["rect"].x0
        for d in dr
        if d["rect"].x0 > 480
        and d["rect"].width < 0.1
        and abs(d["rect"].y1 - y1) < 3
        and d["rect"].height > 3
    )
    sq = [
        d["rect"]
        for d in dr
        if d.get("fill")
        and d["fill"][2] > 0.55
        and d["rect"].x0 > 350
        and d["rect"].y0 > y0
        and d["rect"].y1 < y1
    ]
    ln = [axis[1]] + [
        d["items"][0]
        for d in dr
        if d["type"] == "s"
        and d["rect"].x0 > 350
        and d["rect"].height < 0.01
        and d["rect"].width > 1
        and y0 < d["rect"].y0 < y1
    ]
    glyph = next(
        d
        for d in dr
        if len(d["items"]) == 4
        and d["rect"].x0 > 390
        and d["rect"].y0 > sq[-1].y1
        and d["rect"].y1 < y1
    )

    def xx(x):
        return x0 + np.log10(x) * (xp - x0) / 2

    def mid(rect):
        return (rect.x0 + rect.x1) / 2

    for name, r, ef, var, box, line, w in zip(
        names,
        rows,
        h["y"],
        h["v"],
        sq,
        ln,
        h["W" if method == "fixed" else "R"],
        strict=True,
    ):
        vals = np.exp(ef + np.sqrt(var) * np.array([0, -1.95996398454, 1.95996398454]))
        actual = np.array([mid(box), line[1].x, line[2].x])
        errors.extend(abs(actual - xx(np.clip(vals, 0.01, 100))))
        print("Forest", name, *r, s(vals), "weight %", s(100 * w))
    diamond = glyph["rect"]
    tip = glyph["items"][0][1].x
    print(
        "Max error of study markers and interval endpoints in PDF points",
        s(max(errors)),
    )
    assert max(errors) < 0.01
    errors.extend(abs(xx(h[method][:3]) - [tip, diamond.x0, diamond.x1]))
    print(
        "Max position error in PDF points, markers, intervals and diamond",
        s(max(errors)),
    )
    assert max(errors) < 0.55
    dr = doc[6].get_drawings()
    dots = dr[off]["items"]
    centers = np.array(
        [
            [(a[1].x + b[1].x) / 2, a[1].y]
            for a, b in zip(dots[::4], dots[2::4], strict=True)
        ]
    )
    u, v = dr[4 if page == 3 else 34]["rect"], dr[14 if page == 3 else 44]["rect"]
    coords = np.column_stack(
        (
            mid(u) + u.width * h["y"] / (4 * np.log(10)),
            v.y0 + v.height * np.sqrt(h["v"]) / (1 if page == 3 else 2),
        )
    )
    dist = cdist(coords, centers)
    err = dist[linear_sum_assignment(dist)]
    print(
        "Funnel, dots, left and right of summary, largest distance in PDF points",
        len(err),
        sum(h["y"] < np.log(h[method][0])),
        sum(h["y"] > np.log(h[method][0])),
        s(max(err)),
    )
    assert len(err) == len(rows) and max(err) < 0.45
    for i, name in enumerate(names):
        drop = mh(rows[:i] + rows[i + 1 :])
        z = drop[method]
        row = tab[i + 1]
        print("Omit", name, s(z), "I2", s(drop["I"]))
        assert np.allclose(
            z[:3], np.array([row[1]] + row[2].split("-"), float), rtol=0, atol=0.00501
        )
        assert abs(drop["I"] - num(row[4])[0]) < 0.501
        if row[3].startswith("<"):
            assert z[3] < float(row[3][1:])
        else:
            assert abs(z[3] - float(row[3])) < 0.5 * 10 ** -len(row[3].split(".")[-1])

subgroups = [
    (
        "regions",
        [[0, 3, 6, 7, 8], [1, 2, 4, 9, 10, 12], [5], [11]],
        [[0, 4, 5], [1, 2, 6], [3, 7]],
    ),
    (
        "sample",
        [[0, 2, 4, 8, 12], [1, 3, 6, 7, 10], [5, 9, 11]],
        [[0, 2, 3, 7], [1, 4, 5, 6]],
    ),
    (
        "method",
        [[0, 1, 2, 10], [3, 4, 6, 7, 8, 9, 11], [5, 12]],
        [[0, 1, 6], [2, 4, 5, 7], [3]],
    ),
]
for names, rows, tab, ng in [(n2, fig2, t2, 1), (n3, fig3, t3, 2)]:
    it = iter(row for row in tab[1:] if len(row) > 1)
    for item in subgroups:
        groups = item[ng]
        assert sorted(i for gr in groups for i in gr) == list(range(len(rows)))
        for ix in groups:
            row = next(it)
            group = [rows[i] for i in ix]
            label = f"Table {ng + 1} {row[0]}"
            print(label, "members", ",".join(names[i] for i in ix))
            u = report(label, group)
            assert sum(a[1] + a[3] for a in group) == int(row[2]) and len(ix) == int(
                row[1]
            )
            expected = np.array(re.findall(r"[\d.]+", row[4]), float)
            success = [
                m
                for m in ["fixed", "random"]
                if np.allclose(u[m][:3], expected, atol=0.005, rtol=0)
            ]
            print("Compared with", row[4], "matches", success)
            assert bool(success) == (not (ng == 1 and ix == [5, 12]))
trios = list(combinations(range(8), 3))
match = [
    [n3[i] for i in a] for a in trios if sum(fig3[i][1] + fig3[i][3] for i in a) == 197
]
countries = {r[0].split()[0]: r[1] for r in t1[1:]}
print(
    "Stage, all triples, n=197 matches",
    len(trios),
    match,
    [countries[k] for k in match[0]],
)
adj = [5, 9, 11]
print(
    "Fig 2 neighboring control observations and weight, % of observations and weight",
    sum(fig2[i][3] for i in adj),
    s([100 * 280 / 879, 100 * sum(v2["R"][adj])]),
)
print("Entries minus neighbors + Zhou", 812 + 879 - 280 + 92)
other = [r for i, r in enumerate(fig2) if i not in adj]
h10 = report("Remaining ten", other)
for remove in [[2], [2, 0], [2, 0, 10], [0, 10]]:
    report(
        "From ten also remove " + str([n2[i] for i in remove]),
        [r for i, r in enumerate(fig2) if i not in adj + remove],
    )
report("Fig 2 NOS >= 7", [r for i, r in enumerate(fig2) if i not in [0, 10, 11]])


def small(rows):
    # Exploratory regression intercepts. Harbord uses efficient score and its null variance.
    h = mh(rows)
    a, n, c, m = np.array(rows, float).T
    total = n + m
    V = n * m * (a + c) * (total - a - c) / (total**2 * (total - 1))
    U = a - n * (a + c) / total
    for kind, x, y in [
        ("Egger", 1 / np.sqrt(h["v"]), h["y"] / np.sqrt(h["v"])),
        ("Harbord", np.sqrt(V), U / np.sqrt(V)),
    ]:
        f = st.linregress(x, y)
        print(
            "k",
            len(rows),
            kind,
            "intercept, two-sided P",
            s(
                [
                    f.intercept,
                    2 * st.t.sf(abs(f.intercept / f.intercept_stderr), len(rows) - 2),
                ]
            ),
        )
    # Peters regression, inverse sample size slope, weights = 1/(1/events + 1/nonevents).
    w = (a + c) * (total - a - c) / total
    x = np.column_stack([np.ones(len(a)), 1 / total])
    inv = np.linalg.inv(x.T @ (w[:, None] * x))
    beta = inv @ x.T @ (w * h["y"])
    se = np.sqrt(inv[1, 1] * sum(w * (h["y"] - x @ beta) ** 2) / (len(rows) - 2))
    print("Peters slope, P", s([beta[1], 2 * st.t.sf(abs(beta[1] / se), len(a) - 2)]))


for rows in [fig2, other]:
    small(rows)
    # Standard Hartung-Knapp sensitivity on the same tau^2 and weights.
for rows, h in [(fig2, v2), (other, h10), (fig3, v3)]:
    eff = h["y"]
    W = 1 / (h["v"] + h["tau"])
    r = sum(eff * W) / sum(W)
    df = len(rows) - 1
    hk = math.sqrt(sum(W * (eff - r) ** 2) / df / sum(W))
    print(
        "Hartung-Knapp k",
        len(rows),
        "CI, P",
        s(
            [
                *np.exp(r + st.t.ppf([0.025, 0.975], df) * hk),
                2 * st.t.sf(abs(r / hk), df),
            ]
        ),
    )
# Check linked source material before changing a study’s contribution.
ref = {
    e.findtext(".//PMID"): e
    for e in ET.parse(p / "reference1.xml").findall(".//PubmedArticle")
}
for pid in ("25305284", "27166180", "37806638", "16842574"):
    x = ref[pid]
    a = " ".join("".join(w.itertext()) for w in x.findall(".//AbstractText"))
    print(
        "Linked abstract",
        pid,
        x.findtext(".//LastName"),
        "selected numeric tokens",
        [i for i in num(a) if i in (197, 71, 73, 19, 7, 26, 37, 23, 49, 59)],
    )
doc0 = fitz.open(p / "toprak.pdf")
print("Toprak PDF pages", len(doc0))
for i in [1, 2]:
    text = doc0[i].get_text()
    print(
        "Toprak p",
        i + 1,
        "numbers present",
        [x for x in [73, 59, 56, 40, 21, 5] if x in num(text)],
    )
print(
    "Toprak all screened / recovered subgroup OR",
    s([mh([r])["fixed"][0] for r in (fig2[10], (21, 56, 5, 40))]),
)
a, b = dt(vil / "pone.0119462.s001.docx")
assert len(a) == len(b) == 135
v = {}
for r, w in zip(a[1:], b[1:], strict=True):
    assert r[0] == w[0]
    if r[1] != "FF" or w[6] in ("", "NA"):
        continue
    v.setdefault(r[3], {})[r[4]] = (float(w[6]) > 0, r[10])


def count(iterable):
    seq = list(iterable)
    return sum(seq), len(seq)


et = tuple(z for typ in ("T", "N") for z in count(x[0] for x in v[typ].values()))
assert et == fig2[11]
pairs = Counter(
    (v["T"][k][0], v["N"][k][0]) for k in sorted(v["T"].keys() & v["N"].keys())
)
print(
    "Fresh Viljoen tumor, normal",
    et,
    "paired both, only T, only N, neither",
    *[pairs[k] for k in [(1, 1), (1, 0), (0, 1), (0, 0)]],
)
stage = tuple(
    z
    for stgs in [("I", "II"), ("III", "IV")]
    for z in count(yes for yes, key in v["T"].values() if key in stgs)
)
print("S1 Viljoen early/late", stage)
assert stage == (1, 24, 12, 24)
sh = article(sha).get_text(" ", strip=True)
assert "5 (25%)" in sh and "3 (16%)" in sh and "in two patients ETBF" in sh
print(
    "Shariati tumor and neighboring, common, only T, only N",
    *fig2[9],
    5 - 2,
    2,
    3 - (5 - 2),
)
d1 = pairs[(1, 0)] + 2
d2 = pairs[(0, 1)]
print(
    "Matsumiya possible both positive, then pooled discordances across three if matched as described, matched OR, two-sided exact sign P"
)
for both in range(12):
    a1 = d1 + 12 - both
    a2 = d2 + 11 - both
    print(both, a1, a2, s([a1 / a2, st.binomtest(a1, a1 + a2).pvalue]))
r = dt(per / "Table_1.docx")[0]
assert (
    len(r) == 130
    and len(set(a[0] for a in r[1:])) == 129
    and {a[8] for a in r[1:]} == {"", "+"}
)


def pc(*labels):
    return count(t[8] == "+" for t in r[1:] if t[1] in labels)


print(
    "Périchon controls, adenomas, I/II, III, IV",
    *[pc(lbl) for lbl in ["Control", "CRA", "CRC I/II", "CRC III", "CRC IV"]],
)
assert pc("CRC I/II", "CRC III", "CRC IV") + pc("Control") == fig2[7]
assert pc("CRC I/II") + pc("CRC III", "CRC IV") == fig3[5]


def pool(stagecounts, cut):
    return tuple(
        z
        for part in [stagecounts[:cut], stagecounts[cut:]]
        for z in np.sum(part, axis=0).tolist()
    )


def check(name, table, firstcut, allcounts):
    z = pool(table, firstcut)
    print(
        name,
        "staged counts",
        table,
        "pooled",
        z,
        "sum positive,n",
        *np.sum(table, axis=0),
        "overall",
        allcounts,
    )
    assert z == fig3[n3.index(name)] and allcounts == fig2[n2.index(name)]


h = tables(hag)
check(
    "Haghi",
    list(zip(first(h[1][2][1:4]), first(h[1][1][1:4]))),
    2,
    (num(h[0][2][1])[0], 60, num(h[0][2][2])[0], 60),
)
k = tables(kho)
check(
    "Khodaverdi",
    list(zip(first(k[4][3][1:]), first(k[4][0][1:]))),
    2,
    (num(k[2][6][1])[0], 40, num(k[2][6][2])[0], 40),
)
o = tables(oli)[0]
og = [(num(r[-2 if r[0] == "I" else -1])[0], num(r[1])[0]) for r in o[-4:]]
check(
    "Oliero",
    og,
    2,
    (num(o[3][3])[0], num(o[3][1])[0], num(o[2][4])[0], num(o[2][1])[0]),
)
print(
    "Oliero supplement stage distribution",
    dt(oli / "13099_2022_523_MOESM1_ESM.docx")[0][-1][-2],
)
print(
    "Oliero positives and people unaccounted for",
    *(np.asarray(fig2[6][:2]) - np.sum(og, axis=0)),
)
q = tables(pic)[1][9]
z = tables(zam)[2]
assert (num(q[-1])[0], 29, num(q[2])[0], 162) == fig2[8]
assert tuple(num(x)[0] for i in [6, 2] for x in [z[i][3], z[i][1]]) == fig2[12]
print("Piciocchi, Zamani", fig2[8], fig2[12])
with ZipFile(zho / "Presentation_1.PPTX") as file:
    slide = " ".join(ET.fromstring(file.read("ppt/slides/slide4.xml")).itertext())
assert "nonmetastatic" in slide and "63.6%" in slide and "85.4%" in slide
assert "28 out of 44" in article(zho).get_text(" ", strip=True)
print(
    "Zhou nonmetastatic vs metastatic",
    fig3[7],
    round(100 * 28 / 44, 1),
    round(100 * 41 / 48, 1),
)
j = tables(jas)[1]
print(
    "Jasemi biopsies, isolates, positive isolates",
    *[first(row[:3]) for row in (j[3], j[2])],
)
assert "35 biopsy" in article(jas).get_text(" ", strip=True)
# Stress scenarios, not individual source records.
scenarios = []
for a, c in product(range(1, 12), range(1, 3)):
    r = fig2.copy()
    r[2] = (a, 31, c, 31)
    scenarios.append(mh(r)["random"])
print(
    "Range assuming 1..11 and 1..2 distinct positive Jasemi biopsies, endpoint-wise minima and maxima",
    s(np.min(scenarios, axis=0)),
    s(np.max(scenarios, axis=0)),
)
# Allocate at least one missing positive to a recorded stage, retaining its denominator.
for e, l in [(1, 0), (0, 1), (1, 1), (2, 0), (0, 2)]:
    trial = fig3.copy()
    trial[4] = (8 + e, 35, 20 + l, 58)
    report("Oliero sensitivity add " + str((e, l)), trial)
report("Add Viljoen stages if eligible", fig3 + [stage])
report("Add Viljoen and omit Zhou if stage mapping unavailable", fig3[:-1] + [stage])
for k in [gia, dru, sou]:
    a = article(k)
    ref = next(r for r in a.select("ref") if "1525609" in str(r))
    body = " ".join(
        x.parent.get_text(" ", strip=True) for x in a.find_all("xref", rid=ref["id"])
    )
    print(
        a.select_one('article-id[pub-id-type="doi"]').get_text(),
        ref.label.get_text(),
        "ETBF or species, controls, development",
        *[
            w in body.lower()
            for w in [
                "fragilis" if k == sou else "etbf",
                "healthy controls",
                "development",
            ]
        ],
    )

# Targeted check of pre-cutoff PubMed candidates. Current indexing can differ.
import json

scan = json.loads((p / "scan.json").read_text(encoding="utf-8"))["esearchresult"]
index = {
    a.findtext(".//PMID"): a
    for f in [p / "candidates1.xml", p / "candidates2.xml"]
    for a in ET.parse(f).findall(".//PubmedArticle")
}
assert len(index) == int(scan["count"]) and set(index) == set(scan["idlist"])
print("Secondary search hits", len(index))
print(
    "Term present among title/abstract fields in linked records",
    sum(
        bool(
            re.search(
                r"enterotoxigenic|ETBF|\bbft\b|\bbft[123]\b|fragilis toxin|fragilis enterotoxin",
                " ".join("".join(t.itertext()) for t in r.findall(".//AbstractText"))
                + " "
                + r.findtext(".//ArticleTitle", ""),
                re.I,
            )
        )
        for r in index.values()
    ),
)
ta = index["38266708"]
print(
    "Takashima original index dates",
    [
        (t.get("PubStatus"), "-".join(t.findtext(a) for a in ["Year", "Month", "Day"]))
        for t in ta.findall(".//PubMedPubDate")
        if t.get("PubStatus") in ["pubmed", "medline", "pmc-release"]
    ],
)
u = tables(tak)[0]
data = [row for row in u if row[0] in ["I", "II", "III", "IV"]]
for row in data:
    assert sum(first(row[6:9])) == num(row[1])[0]
    print(
        "Takashima Table 1 stage, total, ETBF negative, low, high",
        row[0],
        num(row[1])[0],
        *first(row[6:9]),
    )
stages = pool([(sum(first(row[7:9])), num(row[1])[0]) for row in data], 2)
assert stages == (57, 641, 36, 491)
print("Unstaged, positive unstaged", 1232 - 641 - 491, 106 - 57 - 36)
report("Takashima low plus high", [stages])
report("Add Takashima", fig3 + [stages])
report("Add Takashima and Viljoen", fig3 + [stages, stage])
report("Add both, remove Zhou", fig3[:-1] + [stages, stage])
print("Every single omission after adding Takashima and Viljoen")
aug = fig3 + [stages, stage]
for i, nm in enumerate(n3 + ["Takashima", "Viljoen"]):
    v0 = mh(aug[:i] + aug[i + 1 :])
    print(nm, "I2, MH P, random P", s([v0["I"], v0["fixed"][3], v0["random"][3]]))
