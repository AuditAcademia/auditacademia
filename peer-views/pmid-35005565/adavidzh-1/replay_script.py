"""Independent numerical checks for Dong et al., iScience 25, 103638.
Pass the Dong source directory then the directory containing the 2020 Maryland correction.
Data stay local. Only counts, summary statistics and measurements of published plots print.
"""

from pathlib import Path
import sys, re
from bs4 import BeautifulSoup
from math import comb
import fitz, numpy as np, pandas as pd, openpyxl as xl, collections, itertools, math
from scipy import stats as st

p, usdir = map(Path, sys.argv[1:])
m = fitz.open(p / "article.pdf")
sup = fitz.open(p / "mmc1.pdf")
books = [
    pd.read_excel(p / f"mmc{k}.xlsx", sheet_name=None, header=None) for k in [2, 3, 4]
]
s1, s2, s3 = [list(b.values()) for b in books]


def header(u):
    return u.iloc[1:].copy().set_axis(u.iloc[0], axis=1).reset_index(drop=True)


en = header(s1[0])
qu = header(s1[1])
qu.columns = ["T", "N", "Group", "key", "age", "sex", "hist", "smoking", "TP53"]
for v in ["age", "sex", "TP53"]:
    qu[v] = qu[v].astype(int)
qu["both"] = qu["T"].eq("Yes") & qu.N.eq("Yes")
qu["smk"] = qu.smoking.eq("smoker")


def reduce_dat(df):
    u = df.iloc[:, [0, 1, 2, 3, 4, 5, 6, 8, 10]].copy()
    u.columns = qu.columns[:9]
    for v in ["age", "sex", "TP53"]:
        u[v] = u[v].astype(int)
    u["both"] = u["T"].eq("Yes") & u.N.eq("Yes")
    u["smk"] = u.smoking.eq("smoker")
    return u


big = reduce_dat(en)

tum = qu[qu["T"] == "Yes"]
paired = qu[qu.both]
elig = big[big["T"].eq("Yes") | big.N.eq("Yes")]
assert big.key.is_unique and qu.key.is_unique and big.key.notna().all()
assert (
    elig.sort_values("key")
    .reset_index(drop=True)
    .equals(qu.sort_values("key").reset_index(drop=True))
)
print(
    "S1. Records agree on both sheets for all",
    len(qu),
    "people with any qualifying tissue.",
)
print(
    "Group order A adenocarcinoma, S squamous, M miscellaneous. T tumor, N non-tumor."
)
print(
    "Four tissue groups TN, T only, N only, neither",
    *(
        len(big[(big["T"] == t) & (big.N == n)])
        for t, n in itertools.product(["Yes", "No"], repeat=2)
    ),
)
art = BeautifulSoup((p / "article.xml").read_bytes(), "xml")
rows = art.select("#tbl1 tr")[1:]


def two(n, x):
    return f"{n}/{len(x) - n}"


def t1(r):
    return [
        str(len(r)),
        f"{r.age.mean():.1f}±{r.age.std():.1f}",
        two((r.sex == 1).sum(), r),
        two(r.smk.sum(), r),
        two(r.TP53.sum(), r),
    ]


for row, grp in zip(rows, ["A", "S", "M", "All"], strict=True):
    r = qu if grp == "All" else qu[qu.Group == grp]
    a = [re.sub(r"\s", "", el.get_text()) for el in row.select("td")[1:]]
    print(
        "Table 1",
        grp,
        *t1(r),
        "matches",
        sum(i == j for i, j in zip(a, t1(r), strict=True)),
        "of 5 fields",
    )
    if a != t1(r):
        print("printed", *a)
print(
    "TP53, SCC vs adenocarcinoma, Fisher",
    st.fisher_exact([t1(qu[qu.Group == g])[-1].split("/") for g in ("S", "A")]).pvalue,
)
print(
    "Nonspecific group includes",
    *(
        s
        for s in ["Benign", "Fungal granuloma", "Tuberculosis", "Hamatomar"]
        if s in set(tum["hist"])
    ),
)
for subset, x in [("Qualified", qu), ("Tumor", tum), ("Paired", paired)]:
    for grp in ["A", "S", "M", "All"]:
        k = x if grp == "All" else x[x.Group == grp]
        print(
            subset,
            grp,
            "TP53 + and -",
            *k.TP53.value_counts().reindex([1, 0], fill_value=0),
            "smokers/total by sex",
            *(f"{int(y.smk.sum())}/{len(y)}" for _, y in k.groupby("sex")),
        )


# Fisher's exact test on the sum across strata. Count all equally likely allocations
# of the observed number of smokers in each group. The denominator cancels in
# comparing probabilities. This construction keeps one-point strata in the sums.
def conditional(r, cols):
    z = [1]
    total = 0
    top = bot = 0.0
    inform = parts = 0
    for _, h in r.groupby(cols):
        n = len(h)
        k = int(h.TP53.sum())
        s = int(h.smk.sum())
        a = int(h.loc[h.smk, "TP53"].sum())
        ways = [comb(k, t) * comb(n - k, s - t) for t in range(s + 1)]
        assert sum(ways) == comb(n, s)
        z = np.convolve(
            np.array(z, dtype=object), np.array(ways, dtype=object)
        ).tolist()
        total += a
        top += a * (n - k - s + a) / n
        bot += (s - a) * (k - a) / n
        if min(k, s, n - k, n - s) > 0:
            inform += n
            parts += 1
    po = sum(i for i in z if i <= z[total]) / sum(z)
    hi = sum(z[total:]) / sum(z)
    lo = sum(z[: total + 1]) / sum(z)
    return (
        round(top / bot, 5) if bot else "inf",
        round(po, 8),
        round(min(1, 2 * min(hi, lo)), 8),
        inform,
        parts,
    )


def by_smoke(r):
    return (
        pd.crosstab(r.smk, r.TP53)
        .reindex(index=[True, False], columns=[1, 0], fill_value=0)
        .to_numpy()
    )


print(
    "Smoking. Counts are positive then negative in smokers, then non-smokers. All P two-sided."
)
print(
    "Stratified outputs are MH OR, exact probability-order P, doubled smaller tail, informative n, strata."
)
for name, x in [
    ("enrolled", big),
    ("any", qu),
    ("tumor", tum),
    ("pairs", paired),
    ("A+S", qu[qu.Group != "M"]),
    ("A", qu[qu.Group == "A"]),
    ("S", qu[qu.Group == "S"]),
    ("any men", qu[qu.sex == 1]),
    ("A men", qu[(qu.sex == 1) & (qu.Group == "A")]),
    ("A+S pairs", paired[paired.Group != "M"]),
]:
    a = by_smoke(x)
    chi = st.chi2_contingency(a, correction=False).pvalue
    ci = st.contingency.odds_ratio(a).confidence_interval()
    f = st.fisher_exact(a)
    print(
        name,
        len(x),
        *a.ravel(),
        "OR, conditional exact 95% limits, Fisher, Pearson",
        *np.round([f.statistic, ci.low, ci.high, f.pvalue, chi], 8),
    )
    for cols in [["sex"], ["Group"], ["sex", "Group"]]:
        print("/".join(cols), *conditional(x, cols))
    print(
        "sex/Group/age decade",
        *conditional(x.assign(dec=x.age // 10), ["sex", "Group", "dec"]),
    )
for label, ok in [
    ("any", big.key.isin(qu.key)),
    ("tumor", big["T"].eq("Yes")),
    ("both", big.both),
]:
    for c in ["smk", "sex", "Group", "TP53"]:
        y = pd.crosstab(big[c], ok).to_numpy()
        print(
            "Qualified",
            label,
            "by",
            c,
            "No/Yes",
            y.tolist(),
            "Fisher" if len(y) == 2 else "Pearson",
            round(
                st.fisher_exact(y).pvalue
                if len(y) == 2
                else st.chi2_contingency(y).pvalue,
                6,
            ),
        )

print(
    "S2. Percent ≥Q30. Yield-weighted average using B:E. Allow ±0.05 for every printed input."
)
for i, z in enumerate(s2):
    a = z.iloc[2, 1:5].to_numpy(float)
    b = z.iloc[14, 1:5].to_numpy(float)
    vals = [
        np.average(b, weights=a + e) for e in itertools.product([-0.05, 0.05], repeat=4)
    ]
    lo = min(vals) - 0.05
    hi = max(vals) + 0.05
    cycles = [int(re.search(r"\[(\d+)\]", s).group(1)) for s in z.iloc[7, 1:5]]
    q = float(z.iloc[14, 5])
    print(
        i + 1,
        "yields",
        *a,
        "percents",
        *b,
        "reported",
        q,
        "by yield, limits, by cycles, main reads only",
        *np.round(
            [
                np.average(b, weights=a),
                lo,
                hi,
                np.average(b, weights=cycles),
                b[[0, 3]].mean(),
            ],
            5,
        ),
        "compatible",
        lo <= q + 0.05 and hi >= q - 0.05,
    )
for i, (first, end) in enumerate([(1, 5), (3, 4)]):
    z = s3[i]
    v = z.iloc[first:, 2:end].astype(float)
    exp = z.iloc[:, 11].dropna().to_numpy(float)
    print("S3", i + 1, "controls", len(v), z.iloc[first:, 1].value_counts().to_dict())
    got = []
    for c in v:
        x = v[c]
        got.extend([x.mean(), x.std()])
        print(
            "column",
            c + 1,
            "positive",
            sum(x > 0),
            "sum mean sample-SD median max share at maximum",
            *np.round(
                [x.sum(), x.mean(), x.std(), x.median(), x.max(), x.max() / x.sum()], 6
            ),
        )
    print(
        "summary fields agreeing to 0.0001",
        np.sum(np.isclose(got, exp, atol=1e-4, rtol=0)),
        len(exp),
    )
    print("total reduction", round(1 - v.iloc[:, -1].sum() / v.iloc[:, -2].sum(), 7))
print("Reference tab uses normalized counts, unlike the study controls.")


# All measurements in native pixels. Coordinates refer to the supplied PDF images.
from PIL import Image
import cv2, io


def extract(f, pg, idx=0):
    a = f.extract_image(f[pg - 1].get_images()[idx][0])
    return np.array(Image.open(io.BytesIO(a["image"])).convert("RGB"))


fig2, fig3, fig4 = [extract(m, x) for x in [5, 6, 7]]
sfig = extract(sup, 2)
sfig3 = extract(sup, 3)


def colorbands(v, c=0):
    w = v.astype(np.int16)
    o = w[:, :, c]
    return (o > 75) & (o - w[:, :, (c + 1) % 3] > 50) & (o - w[:, :, (c + 2) % 3] > 50)


def comps(v, c=0, minarea=10):
    n, lab, a, ct = cv2.connectedComponentsWithStats(colorbands(v, c).astype("uint8"))
    return sorted(
        [tuple(map(int, x)) for x in a[1:] if x[4] > minarea],
        key=lambda z: (z[1], z[0]),
    )


def runs(z):
    return [
        (int(k[0]), int(k[-1]))
        for k in np.split(np.where(z)[0], np.where(np.diff(np.where(z)[0]) > 1)[0] + 1)
        if len(k)
    ]


def cv3b(a):
    vet = [
        [(x, y, w) for x, y, w, h, _ in comps(a, c, 60) if abs(x - 630) < 4 and y > 645]
        for c in [1, 0]
    ]
    vv = np.asarray([[z[2] for z in row] for row in vet]).T.astype(float)
    return vv


c = fig3[582:, 1383:]


def centers(xx):
    return np.array([(x + y) / 2 for x, y in xx])


ticks = centers(runs(c[:, 125:130].mean(axis=(1, 2)) < 100))
sl, ic = np.polyfit(ticks, [150, 100, 50, 0], 1)
print("3C. Tick centers", ticks, "people per vertical pixel", round(-sl, 6))
res = []
for label, x, y in [("non-smoker", 218, 320), ("smoker", 420, 530)]:
    edges = centers(runs(c[:, x:y].mean(axis=(1, 2)) < 50))
    hv = sl * edges[:2] + ic
    print(label, "y", *edges, "total and positive", *hv.round(3))
    res.append(hv)
for lab, x in [
    ("enrolled", big),
    ("qualified", qu),
    ("tumor", tum),
    ("paired", paired),
]:
    target = np.array([[len(h), h.TP53.sum()] for _, h in x.groupby("smk")])
    print(
        lab,
        "total and positive",
        target.tolist(),
        "maximum vertical error in pixels",
        round(abs((np.array(res) - target) / sl).max(), 3),
    )
print(
    "2A vs S1a. Bar height in raw axis units, same height times 100, label in main figure"
)
for s, x1, x2, b, y, m0, main in [
    ("Proteobacteria", 148, 252, 219, 53, 1.5, [66.6, 70.2]),
    ("Actinobacteria", 148, 252, 478, 311, 0.4, [15.3, 16.3]),
    ("Firmicutes", 551, 656, 219, 48, 0.4, [13.2, 8.8]),
    ("Bacteroidetes", 520, 627, 482, 312, 0.15, [3.9, 4.1]),
]:
    for tissue, x, val in zip(["N", "T"], [x1, x2], main):
        top = (
            max(
                runs(sfig[y:b, x - 9 : x + 9].mean(axis=(1, 2)) < 184),
                key=lambda z: z[1] - z[0],
            )[0]
            + y
        )
        h = (b - top) * m0 / (b - y)
        print(
            s,
            tissue,
            round(h, 5),
            round(100 * h, 2),
            val,
            "residual pixels if fraction",
            round((h - val / 100) * (b - y) / m0, 2),
        )
print("Figure 2C percent on three axes", round(sum([8.44, 5.87, 3.88]), 2))
print("Colored label counts green/red, read each panel legend separately.")


def gcount(v, cut, area=45):
    return [sum(cut(x, y, w, h) for x, y, w, h, _ in comps(v, k, area)) for k in [1, 0]]


print("2D letter key", *gcount(fig2, lambda x, y, w, h: 1700 <= x <= 1704 and y > 665))
print("3A smokers/non-smokers", *gcount(fig3, lambda x, y, w, h: y < 300 and h > 35))
print(
    "4A TP53+ tumor/paired non-tumor",
    *gcount(fig4, lambda x, y, w, h: y < 575 and w > 80),
)
print("S3a TP53- tumor/TP53+ tumor", *gcount(sfig3, lambda x, y, w, h: w > 100))
print(
    "S3b TP53- tumor/TP53+ tumor",
    *gcount(extract(sup, 3, 1), lambda x, y, w, h: w > 100),
)
s_two = extract(sup, 2, 1)
print("S2. Colored runs at least three pixels wide along a line through every bar.")
for c, sl, cutoffs in [
    (1, slice(210, 218), [50, 70, 90, 100]),
    (0, slice(230, 244), [175, 190, 205, 209]),
]:
    mask = colorbands(s_two, c)[sl].mean(axis=0) > 0.5
    print(
        ["AD", "SCC"][c],
        [
            (
                t,
                sum(
                    j - i >= 2
                    for i, j in runs(mask & (s_two[sl, :, c].mean(axis=0) > t))
                ),
            )
            for t in cutoffs
        ],
    )

labels = [
    "RNA degradation",
    "Chaperones",
    "Translation factors",
    "Ribosome biogenesis",
    "Ribosome",
    "Aminoacyl",
    "Mismatch repair",
    "Homologous recombination",
    "Replication proteins",
    "Replication",
    "Repair and recombination proteins",
    "Chromosome",
    "Pyrimidine",
    "One carbon",
    "Glycerophospholipid",
    "Aromatic amino acids",
    "Lysine",
    "Cysteine",
    "Alanine",
    "Starch",
    "Pentose",
    "Amino sugar",
]
w = cv3b(fig3)
assert w.shape == (22, 2)
print(
    "3B. Label, widths in smokers then non-smokers, estimated percentages, ratio, shares within these bars"
)
for i, (label, a) in enumerate(zip(labels, w, strict=True)):
    print(
        i + 1,
        label,
        *a.astype(int),
        *np.round(a * 3 / 700, 4),
        round(a[0] / a[1], 4),
        *np.round(100 * a / w.sum(0), 4),
    )
print(
    "Sum px, ratio",
    *w.sum(0),
    round(w.sum(0)[0] / w.sum(0)[1], 6),
    "smoker bar longer",
    sum(w[:, 0] > w[:, 1]),
    "larger share",
    sum(np.diff(w / w.sum(0), axis=1).ravel() < 0),
)
for lab, ii in [
    ("repair proteins", [10]),
    ("replication and repair", list(range(6, 12))),
]:
    u = w[ii].sum(0)
    v = w.sum(0) - u
    print(lab, *u, "of plotted sum", *np.round(100 * u / (u + v), 4))
    for radius in (1, 2):

        def extreme(z):
            a = u + z * len(ii)
            return 100 * a / (a + v - z * (len(w) - len(ii)))

        low = extreme(-radius)
        high = extreme(radius)
        print(
            "±",
            radius,
            "px per width. Difference in shares (percentage points)",
            round(low[0] - high[1], 5),
            round(high[0] - low[1], 5),
        )
print(
    "4B. Widths by TP53+ tumor and paired non-tumor, then estimated axis values in percent"
)
pw = []
q = []
for ch in [1, 0]:
    pieces = comps(fig4, ch, 60)
    widths = [a for x, y, a, _, _ in pieces if x == 464 and y >= 790]
    right = [a for x, y, a, _, _ in pieces if x == 1060 and y >= 790]
    assert len(widths) == 13 and len(right) == 2
    pw.append(widths)
    q.append([0.4 + k / 955 for k in right] + [k * 0.06 / 429 for k in widths[2:]])
pw = np.array(pw).T
q = np.array(q).T
for i, label in enumerate(
    [
        "Citrate cycle",
        "Folate biosynthesis",
        "Pathways in cancer",
        "Small cell lung cancer",
        "Colorectal cancer",
        "Adipocytokine",
        "Lipoic acid",
        "Ubiquitin",
        "Apoptosis",
        "p53 signaling",
        "Viral myocarditis",
        "Toxoplasmosis",
        "Influenza A",
    ]
):
    print(label, *(pw[i] if i >= 2 else ["broken scale"]), *np.round(q[i], 5))
print(
    "Repeated identical pairs of widths excluding axis breaks",
    [
        (k, v)
        for k, v in collections.Counter(map(tuple, pw[2:].tolist())).items()
        if v > 1
    ],
)
print(
    "Rank of intercept, tumor indicator, positive indicator in 4B",
    np.linalg.matrix_rank([[1, 1, 1], [1, 0, 0]]),
)
# Counterexamples only. The missing contrast is the change in TP53-negative pairs.
dt = q[9, 0] - q[9, 1]
for dminus in [0, dt, 2 * dt]:
    print(
        "observed p53 label difference, hypothetical negative-pair difference, interaction",
        *np.round([dt, dminus, dt - dminus], 6),
    )
print("Tumor SCC fractions in S3a mutant/wild type by available rows")
for h in [1, 0]:
    sel = tum[tum.TP53 == h]
    print(h, int((sel.Group == "S").sum()), len(sel))

# One illustrative score assigned by diagnosis alone. Scale arbitrary.
for col in ["TP53", "smk"]:
    pos = tum[tum[col] == 1]
    neg = tum[tum[col] == 0]
    print(
        "All tumor rows, SCC-only indicator ratio by",
        col,
        round((pos.Group == "S").mean() / (neg.Group == "S").mean(), 5),
    )
for g0 in ["A", "S", "M"]:
    print(
        "Crosstab of smoking by TP53 in tumor group",
        g0,
        by_smoke(tum[tum.Group == g0]).tolist(),
    )


# External tissue comparison using corrected 2020 file for Greathouse et al.
def corrected(bp):
    book = xl.load_workbook(
        bp / "13059_2020_1961_MOESM1_ESM.xlsx", read_only=True, data_only=True
    )
    v = list(book.active.values)
    book.close()
    return pd.DataFrame(v[2:], columns=v[1])


cg = corrected(usdir)
ctg = cg.iloc[:, 16:].astype(float)
names = ctg.columns.to_series().str.extract("g__([^;]+)", expand=False)
ncgen = ctg.set_axis(names, axis=1).T.groupby(level=0).sum().T

ids = cg.Acc_Tissue.str.replace("_(?:T|NT)$", "", regex=True)
ok = cg.Tissue.isin(["T", "NT"])
tmp = cg[ok].set_index(ids[ok])
for col in ["age", "histo", "gender", "race", "Plate_num"]:
    print(
        "Maryland, number differing across matched rows for",
        col,
        int((tmp.groupby(level=0)[col].nunique() > 1).sum()),
    )
# Panel 2D genus labels, subset shared by both files. Missing annotations do not establish absence.
names2 = [
    "Brevibacillus",
    "Paenibacillus",
    "Anaerococcus",
    "Phenylobacterium",
    "Novosphingobium",
    "Cupriavidus",
    "Massilia",
    "Pseudoxanthomonas",
]
pv = []
plate = (
    cg.assign(sid=ids)
    .loc[ok]
    .pivot(index="sid", columns="Tissue", values="Plate_num")
    .dropna()
)
stable = plate.index[plate["T"] == plate.NT]
for nm in names2:
    if nm not in ncgen:
        print("No genus column", nm)
        continue
    pairs = (
        ncgen[[nm]]
        .assign(sid=ids, tis=cg.Tissue)
        .loc[ok]
        .pivot(index="sid", columns="tis", values=nm)
        .dropna()
    )
    dx = (pairs["T"] - pairs.NT) * 5500
    assert abs(dx - np.rint(dx)).max() < 0.001
    diff = np.rint(dx)
    if (diff == 0).all():
        print("no variation", nm)
        continue
    sig = st.binomtest(int((diff > 0).sum()), int((diff != 0).sum())).pvalue
    wil = st.wilcoxon(diff, method="asymptotic").pvalue
    print(
        nm,
        len(pairs),
        "tumor higher/lower/tied",
        sum(diff > 0),
        sum(diff < 0),
        sum(diff == 0),
        "mean percent tumor, other",
        *np.round(100 * pairs[["T", "NT"]].mean(), 5),
        "sign, Wilcoxon",
        *np.round([sig, wil], 6),
    )
    if nm == "Massilia":
        dd = diff.loc[stable]
        print(
            "Same plate only",
            len(dd),
            sum(dd > 0),
            sum(dd < 0),
            sum(dd == 0),
            "signed-rank P",
            round(st.wilcoxon(dd, method="asymptotic").pvalue, 6),
        )
    pv.append([sig, wil])
print(
    "Min BH across shared genera, sign and Wilcoxon",
    *np.round(np.min(st.false_discovery_control(pv, axis=0), axis=0), 6),
)
