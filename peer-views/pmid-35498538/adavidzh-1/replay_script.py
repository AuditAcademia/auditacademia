"""Recover Zhou Figure 5 from PDF geometry. Counts are published in aggregate only."""

from pathlib import Path
from xml.etree import ElementTree as ET
from itertools import permutations
import openpyxl
import scipy.stats as st
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
import re


def doctables(f):
    from zipfile import ZipFile

    root = ET.fromstring(ZipFile(f).read("word/document.xml"))
    return [
        [
            [
                "".join(u.text or "" for u in c.iter() if u.tag.endswith("}t"))
                for c in r.findall("{*}tc")
            ]
            for r in x.findall("{*}tr")
        ]
        for x in root.findall(".//{*}tbl")
    ]


import numpy as np, collections, sys, math, pymupdf as fitz


def getfig(path, pg):
    doc = fitz.open(path)
    page = doc[pg - 1]
    draw = [
        (
            *tuple(round(v, 4) for v in d["rect"]),
            "".join("%02x" % round(255 * v) for v in d["fill"]),
        )
        for d in page.get_drawings()
        if d["fill"] is not None
    ]
    words = [
        (round(x, 2), round((y + t) / 2, 2), w)
        for x, y, z, t, w, *_ in page.get_text("words")
    ]
    return draw, words


root, earlier, *later = map(Path, sys.argv[1:])


book = fitz.open(root / "article.pdf")
page = book[8]
dr, wr = getfig(root / "article.pdf", 9)
ys = [
    (y, w)
    for x, y, w in wr
    if 110 < x < 144 and 75 < y < 370 and w not in ("Arm", "CNV")
]
centers = sorted(
    (a + c) / 2
    for a, b, c, d, e in dr
    if b < 100 < d and e == "ffffff" and 146 <= a < 449
)
pal = list(sorted(set([d[-1] for d in dr])))


def raster(X=64, dy=0):
    col = np.array([list(bytes.fromhex(v)) for v in pal], dtype=int)
    mat = []
    for y, w in ys:
        m = page.get_pixmap(
            matrix=fitz.Matrix(X, 2), clip=fitz.Rect(145, y - 1 + dy, 450, y + 1 + dy)
        )
        a = (
            np.frombuffer(m.samples, dtype=np.uint8)
            .reshape(m.height, m.width, 3)[
                m.height // 2, (np.array(centers) * X).astype(int) - m.x, :
            ]
            .astype(int)
        )
        mat.append(np.array(pal)[((a[:, None] - col[None]) ** 2).sum(2).argmin(axis=1)])
    return mat


def vec():
    v = np.full((len(ys), len(centers)), "ffffff", dtype="U6")
    for a, b, c, d, e in dr:
        if not (146.34 < a < 448.68 and c < 448.69 and b < 372 and e != "ffffff"):
            continue
        left = np.searchsorted(centers, a)
        right = np.searchsorted(centers, c)
        for j, (y, _) in enumerate(ys):
            if b < y < d:
                v[j, left:right] = e
    return v


from scipy.special import expit
from scipy.stats import norm, fisher_exact, chi2_contingency


def logistic(y, extra=None):
    X = np.stack(
        [np.ones(len(y)), age, sex] + ([] if extra is None else list(extra)), axis=1
    )
    beta = np.zeros(X.shape[1])
    for i in range(90):
        prob = expit(X @ beta)
        h = X.T @ (X * (prob * (1 - prob))[:, None])
        score = X.T @ (y - prob)
        step = np.linalg.solve(h, score)
        beta += step
        if max(abs(step)) < 1e-11:
            break
    b = beta[1]
    se = np.linalg.inv(h)[1, 1] ** 0.5
    assert max(abs(step)) < 1e-9
    return [b, se, b / se, float(2 * norm.sf(abs(b / se))), np.exp(b)]


def tablevec(d):
    return {
        s[0].rstrip("*"): s[1:]
        for s in d
        if len(s) > 2 and s[1] and s[1][0] in "0123456789-"
    }


v = vec()

ras = np.array(raster())
V = {w: row for row, (y, w) in zip(v, ys)}
age = (ras[0] == "c7c4c3").astype(float)
sex = (v[2] == "dd2b1a").astype(float)
stype = ras[1]
Z = [(stype == x).astype(float) for x in ("882198", "f17c00", "99deea")]
rawtab = doctables(root / "1498053.f1.docx")
z2, z3 = map(tablevec, rawtab[1:3])

print(
    "Figure 5. Each white TP53 background tile locates one column. Rows 1-3 are headers."
)
assert len(centers) == 1688 and len(ys) == len(V) == 33
assert set(ras[0]) == {"c7c4c3", "090a08"}
assert set(v[2]) == {"dd2b1a", "444da9"}
print(
    "Header colours:", *[dict(sorted(collections.Counter(r).items())) for r in ras[:3]]
)
for X, dy in [(64, 0), (48, -0.45), (84, 0.5)]:
    m = np.array(raster(X, dy)) if X != 64 else ras
    print(
        "Render zoom / offset, header differences vs first render, interior and edge differences vs paths",
        X,
        dy,
        (m[:3] != ras[:3]).sum(),
        (m[3:, 1:-1] != v[3:, 1:-1]).sum(),
        (m[3:, [0, -1]] != v[3:, [0, -1]]).sum(),
    )
assert np.array_equal(v[3:, 1:-1], ras[3:, 1:-1]) and np.array_equal(v[2], ras[2])


def by_age(ind):
    return [int(ind[age == u].sum()) for u in (1, 0)]


assert by_age(np.ones(len(age))) == [308, 1380]
n = np.array([308, 1380])
S1 = {r[1]: [int(r[2]), int(r[4])] for r in rawtab[0][2:]}
assert by_age(sex) == S1["Female"] and by_age(1 - sex) == S1["Male"]
C = {
    k: by_age(stype == cc)
    for k, cc in zip(
        ["CIN", "EBV", "MSI", "GS", "grey"],
        ["882198", "f17c00", "99deea", "48bb0e", "c7c4c3"],
    )
}
print("S1", S1, "Figure 5", C)
assert all(C[t] == S1[t] for t in ["CIN", "EBV", "MSI"]) and np.array_equal(
    np.add(C["GS"], C["grey"]), S1["GS"]
)


def chi(a):
    return chi2_contingency(a)[1]


print(
    "Sex, subtypes, EBV vs MSI only (Yates on 2x2)",
    *[
        f"{chi([S1[k] for k in keys.split()]):.8g}"
        for keys in ("Male Female", "CIN EBV MSI GS", "EBV MSI")
    ],
)
for k in ("MSI", "EBV"):
    print(
        k,
        "all patients",
        S1[k],
        n.tolist(),
        "percentages",
        100 * np.array(S1[k]) / n,
        "Fisher",
        fisher_exact([S1[k], n - S1[k]])[1],
    )
genes = [e.strip() for row in rawtab[3] for e in row if e.strip()]
purity = {row[i]: float(row[i + 1]) for row in rawtab[4][1:] for i in range(0, 8, 2)}
assert set(purity) == {"S" + str(i) for i in range(1, 1689)}
print(
    "S4 labels and distinct",
    len(genes),
    len(set(genes)),
    "S5 count / range / median / at most .20",
    len(purity),
    min(purity.values()),
    max(purity.values()),
    np.median(list(purity.values())),
    sum(x <= 0.2 for x in purity.values()),
)
print(
    "90-sample MSI validation, feasible TP FN TN FP under usual rounding",
    [
        (x, p - x, 86 - x, 4 - p + x)
        for p in range(1, 90)
        for x in range(1, p + 1)
        if 0 <= 86 - x <= 90 - p
        and round(x * 100 / p, 1) == 96.8
        and round((86 - x) * 100 / (90 - p), 1) == 94.9
    ],
)
print(
    "S2-S3. CELL gives affected then unaffected counts within young M, young F, older M, older F."
)
print(
    "FIT lists under-45 then older, logOR SE z P OR, printed OR, subtype sensitivity OR, omitting explicit synonymous colour counts and OR P."
)
state = {}
syn = "73c8dd"


def F(x):
    return f"{x:.7g}"


for k in list(V)[3:]:
    y = (V[k] != "ffffff").astype(float)
    ns = y * (V[k] != syn)
    a = logistic(y)
    c = by_age(y)
    b = logistic(ns)
    state[k] = [a, b, c, by_age(ns)]
    cells = []
    for u in (1, 0):
        for s in (0, 1):
            h = y[(age == u) & (sex == s)]
            cells.extend([int(sum(h)), int(len(h) - sum(h))])
    print("CELL", k, *cells)
    print(
        "FIT",
        k,
        *c,
        *map(F, a),
        z3[k][4] if k in z3 else "-",
        F(logistic(y, Z)[4]) if all(np.ptp(y[z == 1]) for z in Z) else "separation",
        *by_age(ns),
        F(b[4]),
        F(b[3]),
    )
    if k in z2:
        assert c == [int(r.split()[0]) for r in z2[k]]
        assert round(a[4], 2) == float(z3[k][4])
        for num, denom, t in zip(c, n, z2[k]):
            if abs(num * 100 / denom - float(t.split()[1].rstrip("%"))) > 0.05001:
                print("Percentage check", k, t, denom, F(num * 100 / denom))
    if k in list(V)[22:]:
        print(
            "Arm colour by age",
            k,
            [(col, by_age(V[k] == col)) for col in sorted(set(V[k]) - {"ffffff"})],
        )
print("Matched S2 counts and S3 odds ratios", len(z2) * 2, len(z3))
# BH inversion diagnostic. Set p=1 for omitted tests. It is not possible to
# recover unpublished P values or family definitions uniquely.
for group, sz in [(list(V)[3:16], 27), (list(V)[16:22], 12), (list(V)[22:], 37)]:
    for q in (0, 1):
        pv = np.array([state[k][q][3] for k in group])
        adj = st.false_discovery_control(np.r_[pv, np.ones(sz - len(pv))])[: len(group)]
        yes = [
            k
            for k, t in zip(group, adj)
            if t < 0.10 and max(np.array(state[k][q + 2]) / n) > 0.05
        ]
        print(
            "Illustrative BH, m, remove synonymous, FDR<.10 and frequency>5%",
            sz,
            q,
            *yes,
        )
        if q == 0:
            for k, p in zip(group, adj):
                if k in z3:
                    print("BH", k, "computed, printed", F(p), z3[k][-1])
print(
    "Overlap CDH1 and FGFR2, union",
    *[
        by_age(op(V["CDH1"] != "ffffff", V["FGFR2"] != "ffffff"))
        for op in (np.logical_and, np.logical_or)
    ],
)
for k in ["CDH1", "FGFR2", "TP53", "ARID1A"]:
    for cc, stname in zip(("882198", "f17c00", "99deea", "48bb0e", "c7c4c3"), C):
        print(
            "Stratum", k, stname, by_age((V[k] != "ffffff") & (stype == cc)), C[stname]
        )

print(
    "Figure 3. Read each count label within its coloured column. Recover the denominator separately from each series."
)
bars = []
for pg in [6, 7]:
    draw, words = getfig(root / "article.pdf", pg)
    for x, y, a, b, col in draw:
        if 49 < a - x < 51 and 2 < b - y < 260:
            (label,) = [
                int(w) for u, t, w in words if x < u < a and y < t < b and w.isdigit()
            ]
            bars.append((label, b - y))
M, H = np.array(bars).reshape(3, 4, 2).transpose(2, 0, 1)
M = M.astype(int)
den = M / H * (H[:, 0] / M[:, 0] * 308)[:, None]
N = den[0].round().astype(int)
print("implied denominators", np.round(den, 4), "max residual", F(abs(den - N).max()))
assert N.sum() == 1688 and abs(den - N).max() < 0.1
hist = []
for k, y, printed in zip(["TP53", "ARID1A", "CDH1"], M, [0.083, 0.3, 0.042]):
    assert [y[0], sum(y[1:])] == state[k][2]
    # Pearson test for any difference. Score test with equal steps for the ordered alternative.
    obs = np.array([y, N - y])
    rates = y / N
    r = y.sum() / N.sum()
    scores = np.arange(1, 5)
    z = (scores @ (y - N * r)) / (
        r * (1 - r) * np.sum(N * (scores - np.average(scores, weights=N)) ** 2)
    ) ** 0.5
    pval = chi2_contingency(obs)[1]
    hist.append(pval)
    print(
        k,
        y,
        "N",
        N,
        "%",
        np.round(rates * 100, 3),
        "printed",
        printed,
        "any difference Pearson P",
        F(pval),
        "ordered score z P",
        F(z),
        F(2 * norm.sf(abs(z))),
    )
    rank = st.rankdata(rates)
    z4 = (rank @ scores - 25) / (25 / 3) ** 0.5
    p4 = np.array([np.array(rr) @ scores - 25 for rr in permutations(scores)])
    print(
        "Four summary rates, ranks",
        rank.astype(int),
        "Cuzick z lower upper two-sided",
        *map(F, [z4, norm.cdf(z4), norm.sf(z4), 2 * norm.sf(abs(z4))]),
        "exact permutation two-sided",
        F(np.mean(abs(p4) >= abs(rank @ scores - 25))),
    )
order = np.argsort(hist)
print(
    "Holm adjusted across the three Pearson tests",
    np.maximum.accumulate(np.array(hist)[order] * [3, 2, 1])[np.argsort(order)],
)
# Aggregate comparison with the Zhang et al workbook. Blank mutation profiles
# for unrepresented samples are a sensitivity assumption. No attempt at linkage.
prevbook = openpyxl.load_workbook(
    earlier / "CAM4-10-2461-s001.xlsx", read_only=True, data_only=True
)
profile = collections.defaultdict(set)
for row in prevbook.worksheets[0].iter_rows(min_row=2, values_only=True):
    if not row[0]:
        continue
    profile[row[0]].add(row[2] if isinstance(row[2], str) else row[3].split(":")[0])
prevbook.close()
common = list(V)[3:16]


def pattern(b):
    return collections.Counter(tuple(map(int, rr)) for rr in b)


base = pattern([[k in values for k in common] for values in profile.values()])
base[(0,) * len(common)] += 1703 - len(profile)
print("Zhang listed and assumed empty samples", len(profile), 1703 - len(profile))
for k in common:
    print(
        "Zhang any, Zhou any, Zhou excluding explicitly synonymous",
        k,
        sum(k in s for s in profile.values()),
        sum(state[k][2]),
        sum(state[k][3]),
    )
for mask in [False, True]:
    current = pattern(
        np.stack(
            [(V[k] != "ffffff") & ((V[k] != syn) if mask else True) for k in common],
            axis=1,
        )
    )
    delta = np.array(list((current - base).elements()))
    extra = np.array(list((base - current).elements()))
    print(
        "13-gene pattern check, synonymous masked",
        mask,
        "unmatched of 1688",
        len(delta),
        "extra of 1703",
        len(extra),
    )
    if len(delta):
        # Exact matches may be fixed first by the triangle inequality for Hamming distance.
        cost = cdist(delta, extra, metric="cityblock")
        ii, jj = linear_sum_assignment(cost)
        print(
            "Fewest binary edits allowing 15 free exclusions", int(cost[ii, jj].sum())
        )

print(
    "Recheck risk contrasts for six genes in the 2025 review, plus FGFR2 gain. CIs assume independent people."
)
for k in ["PIK3CA", "NOTCH1", "ERBB4", "CDH1", "ATM", "APC", "FGFR2"]:
    a, b, c, ns = state[k]
    r = np.array(c) / n
    se = sum(1 / np.array(c) - 1 / n) ** 0.5
    print(
        k,
        "percentages",
        np.round(100 * r, 2),
        "risk difference pp",
        F(100 * (r[0] - r[1])),
        "prevalence ratio and 95% CI",
        np.round(r[0] / r[1] * np.exp(se * np.array([0, -1.96, 1.96])), 4),
        "sex-adjusted OR",
        F(a[4]),
    )
    # The 15 exclusions can carry any of the alterations and have any age.
    bounds = [
        (c[0] + a1) / (n[0] + added) - (c[1] + a2) / (n[1] + 15 - added)
        for added in range(16)
        for a1 in [0, added]
        for a2 in [0, 15 - added]
    ]
    print(
        "15 missing ages, extreme risk difference pp",
        F(100 * min(bounds)),
        F(100 * max(bounds)),
    )
for k in ["CDH1", "FGFR2"]:
    for s in (1, 0):
        c = by_age((V[k] != "ffffff") & (sex == s))
        nt = np.array(by_age(sex == s))
        print(k, "female", s, c, nt, "Fisher", *map(F, st.fisher_exact([c, nt - c])))


# The conclusion on prognosis needs an endpoint. Check first the two cited PubMed records
# and then the articles that use Zhou as their reference.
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
            if a != x or b != end:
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


rec = references(root, 1)
for key, indices in [
    ("31576989", ["0.049", "0.578"]),
    ("32451690", ["62.4%", "70.8%", "58.7%", "1.347"]),
    ("28522256", ["42.2%", "17.4%"]),
]:
    blob = txt(rec[key].find(".//Abstract"))
    print(key, "abstract values present", [(v, v in blob) for v in indices])
for i, path in enumerate(later, 1):
    doc = ET.parse(path / "article.xml")
    target = "10.1155/2022/1498053"
    refs = [
        r.get("id")
        for r in doc.findall(".//ref")
        if target in txt(r).lower()
        or "35498538" in txt(r)
        or "Somatic Alteration Characteristics of Early-Onset Gastric Cancer".lower()
        in txt(r).lower()
    ]
    pars = doc.findall(".//body//p")
    cites = [
        index
        for index, p in enumerate(pars, 1)
        if any(u.get("rid") in refs for u in p.findall(".//xref"))
    ]
    print(
        "Forward",
        i,
        doc.findtext(".//article-id[@pub-id-type='pmid']"),
        refs,
        "body paragraphs",
        cites,
    )
    if i == 8:
        sel = next(
            txt(p)
            for p in pars
            if "PIK3CA" in txt(p)
            and "NOTCH1" in txt(p)
            and "ERBB4" in txt(p)
            and "higher mutation rates" in txt(p)
        )
        assert all(k in sel for k in ["APC", "CDH1", "ATM"])
        print(
            "Named genes with lower raw rate and lower adjusted odds",
            sum(
                int(state[k][2][0] / 308 < state[k][2][1] / 1380 and state[k][0][4] < 1)
                for k in ["PIK3CA", "NOTCH1", "ERBB4", "CDH1", "ATM", "APC"]
            ),
        )

# Exploratory interaction across all displayed alterations. No selection-free
# inference. The interaction scale is chosen explicitly, before interpreting it.
interaction = []
for k in list(V)[3:]:

    def bysex(y):
        p = []
        for s in (0, 1):
            c = np.array(by_age((y) & (sex == s)))
            den = np.array(by_age(sex == s))
            ne = den - c
            h = np.column_stack((c, ne)).astype(float).ravel()
            if h.min() == 0:
                h += 0.5
            logor = np.log(h) @ [1, -1, -1, 1]
            pv = c / den
            p.append([logor, sum(1 / h), pv[0] - pv[1], sum(pv * (1 - pv) / den)])
        p = np.array(p)
        b = p[0, ::2] - p[1, ::2]
        sd = p[:, 1::2].sum(axis=0) ** 0.5
        return p[:, ::2], b, sd, 2 * norm.sf(abs(b / sd))

    estimates, b, sd, p = bysex(V[k] != "ffffff")
    interaction.append(p)
    if k in ["CDH1", "FGFR2", "TP53"]:
        print(
            "Men vs women",
            k,
            "odds ratios",
            np.exp(estimates[:, 0]),
            "risk differences",
            estimates[:, 1],
            "interaction ratio CI",
            np.exp(b[0] + np.array([-1.96, 0, 1.96]) * sd[0]),
            "Wald P odds and difference",
            p,
            "without explicit synonymous",
            bysex((V[k] != "ffffff") & (V[k] != syn))[3],
        )
interaction = np.array(interaction)
print(
    "Exploratory CDH1 by sex, Bonferroni across 30 displayed rows, across all assumed 76 tests on odds scale",
    np.minimum(1, interaction[2, 0] * np.array([30, 76])),
)
print(
    "Lowest interaction probabilities per scale and row",
    interaction.min(0),
    [list(V)[3 + i] for i in interaction.argmin(0)],
)

for k in ("CDH1", "FGFR2", "TP53"):
    for cc in ("48bb0e", "882198"):
        for sx in (0, 1):
            cond = (sex == sx) & (stype == cc)
            den = np.array(by_age(cond))
            pos = np.array(by_age(cond & (V[k] != "ffffff")))
            print(
                "Within",
                k,
                cc,
                "female",
                sx,
                *pos,
                "of",
                *den,
                "Fisher OR P",
                *map(F, fisher_exact([pos, den - pos])),
            )
# Vary correction family sizes while holding all unreported P values at 1.
mutgenes = list(V)[3:16]
for q in (0, 1):
    elig = [k for k in mutgenes if max(np.array(state[k][q + 2]) / n) > 0.05]
    for nf in sorted({len(elig), 21, 24, 27, 30, 76, 425}):
        hyp = st.false_discovery_control(
            np.r_[[state[k][q][3] for k in elig], np.ones(nf - len(elig))]
        )
        print(
            "BH sensitivity, mask, m, eligible genes passing",
            q,
            nf,
            *[k for k, h in zip(elig, hyp) if h < 0.1],
        )
