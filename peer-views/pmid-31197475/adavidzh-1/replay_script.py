"""Masuda et al. (2019). Statistical and graphic audit of the public summary files.
Usage: python -I audit.py gastng
These are case numbers in the public figures. No individual identities are needed.
"""

import sys, math
from fractions import Fraction
from collections import Counter, defaultdict
from docx import Document
from pathlib import Path
import zipfile, re

ga = Path(sys.argv[1])
q = [Document(p) for p in sorted(ga.glob("*.docx"))]


def tabs(x):
    return [[[c.text.strip() for c in r.cells] for r in t.rows] for t in x.tables]


gtab = [tabs(y) for y in q]
import pandas as pd, numpy as np, collections, itertools
from scipy import stats as st

gs1, gs2, gs3, gs4 = [d[0] for d in gtab]
raw = pd.DataFrame(
    gs4[1:],
    columns=[
        "case",
        "region",
        "gene",
        "chr",
        "pos",
        "ref",
        "alt",
        "func",
        "frac",
        "count",
        "depth",
        "cos",
        "cat",
        "origin",
    ],
)
dep = pd.DataFrame(gs3[2:], columns=["case", "kind", "dup", "cov", "depth"])
raw = raw[raw["case"].str.isdigit()].copy()
for c in ["frac", "count", "depth"]:
    raw[c] = pd.to_numeric(raw[c], errors="coerce")
key = ["case", "chr", "pos", "ref", "alt"]
pa = raw.pivot(index=key, columns="region", values="frac")
covn = raw.pivot(index=key, columns="region", values="depth")
countn = raw.pivot(index=key, columns="region", values="count")
ac = (
    pa.groupby(level="case")
    .count()
    .reindex([str(i) for i in range(1, 11)], fill_value=0)
)
mask = pa.notna()
ax = ac.copy()
for regs, lbl in [
    (["Cancer", "ELA"], "CE"),
    (["Normal", "ELA"], "NE"),
    (["Cancer"], "Cunique"),
    (["ELA"], "Eunique"),
]:
    ax[lbl] = (
        ((mask.sum(axis=1) == len(regs)) & mask[regs].all(axis=1))
        .groupby(level="case")
        .sum()
        .reindex(ac.index, fill_value=0)
    )
bm = raw.set_index(key).loc[lambda t: t.region.eq("Cancer")][["gene", "cat", "origin"]]
maf = pa.join(bm).dropna(subset=["Cancer", "ELA"])
ns = maf[maf.cat.ne("Category III")]
d = dep.loc[dep["case"].str.isdigit()].copy()
for c in ["dup", "cov", "depth"]:
    d[c] = pd.to_numeric(d[c])

from PIL import Image
import fitz, io


def gaimg(page):
    m = fitz.open(ga / "article.pdf")
    return Image.open(
        io.BytesIO(m.extract_image(m[page - 1].get_images()[0][0])["image"])
    ).convert("RGB")


im = np.array(Image.open(next(ga.glob("*.tiff"))).convert("RGB"))


def rv(a):
    ix = np.where(a)[0]
    return [
        (int(g.min()), int(g.max()))
        for g in np.split(ix, np.where(np.diff(ix) > 1)[0] + 1)
        if len(g)
    ]


cols = im[:, 561, :].astype(int)
pos = rv(cols.min(axis=1) < 247)


def out(*a):
    print(
        *[round(float(x), 8) if isinstance(x, (float, np.floating)) else x for x in a]
    )


def showtab(df):
    s = df.to_string()
    for t in s.splitlines():
        print(t.rstrip())


out("Table S1. Case count, histology, morphology, depth")
print(len(gs1) - 1, *[dict(Counter(a[i] for a in gs1[1:])) for i in [1, 2, 3]])
exon = [x for r in gs2[1:] for x in r[:5] if x]
fusion = [x for r in gs2[1:] for x in r[5:] if x]
all_names = set(exon + fusion)
print(
    "Table S2. Exon, fusion, overlap, distinct",
    len(exon),
    len(fusion),
    len(set(exon) & set(fusion)),
    len(all_names),
)
print("Intersection", *sorted(set(exon) & set(fusion)))
print(
    "Names in S4 absent by literal spelling in S2", *sorted(set(raw.gene) - all_names)
)
print(
    "Table S3. Each summary center and spread, calculated mean, median, population SD, sample SD, min, max"
)
diff = []
for i, h in dep.loc[~dep["case"].str.isdigit()].iterrows():
    v = d.loc[i - 10 : i - 1]
    assert len(v) == 10 and v["kind"].nunique() == 1
    for c in ["dup", "cov", "depth"]:
        a, b = map(float, h[c].split("±"))
        z = v[c]
        out(
            v.kind.iloc[0],
            c,
            a,
            b,
            z.mean(),
            z.median(),
            z.std(ddof=0),
            z.std(),
            z.min(),
            z.max(),
        )
        diff.append(
            [
                abs(a - z.mean()),
                abs(a - z.median()),
                abs(b - z.std(ddof=0)),
                abs(b - z.std()),
            ]
        )
out("within 0.01, same order", *(np.asarray(diff) <= 0.010001).sum(0))
print("S4 columns 9, 10 and 11 as printed", *gs4[0][8:11])
v = raw["count"] / raw.depth
out(
    "Rows, column 10 divided by 11 agrees with 9 within 0.0005, max difference",
    len(raw),
    sum(abs(v - raw.frac) <= 0.0005),
    abs(v - raw.frac).max(),
)
out(
    "Minimum printed fraction, supporting count, depth",
    raw.frac.min(),
    raw["count"].min(),
    raw.depth.min(),
)
assert raw.duplicated(key + ["region"]).sum() == 0
print(
    "Patient plus locus plus allele keys, distinct locus plus allele",
    len(pa),
    len(raw.drop_duplicates(key[1:])),
)
out(
    "Same gene and category at each key",
    sum(raw.groupby(key).gene.nunique() == 1),
    sum(raw.groupby(key).cat.nunique() == 1),
)
print("Category counts by tissue")
showtab(pd.crosstab(raw.region, raw.cat))
print(
    "Cancer categories I,II,III. Text gives 8,10,24. ELA II percent",
    round(
        100
        * sum((raw.region == "ELA") & (raw.cat == "Category II"))
        / len(raw[raw.region == "ELA"]),
        4,
    ),
)
print("Region vs last column, blank denotes a private entry in this table")
showtab(pd.crosstab(raw.region, raw.origin.replace("", "blank")))
origin = {
    ("Cancer", "ELA"): {"Cancer": "ELA", "ELA": "T"},
    ("ELA", "Normal"): {"ELA": "N", "Normal": "ELA"},
}
bad = 0
for _, v0 in raw.groupby(key):
    pred = origin.get(tuple(sorted(v0.region)), {})
    for r in v0.itertuples():
        bad += int(r.origin != pred.get(r.region, ""))
out("Origin conflicts with coordinate matching", bad)
print(
    "Counts. CE and NE are matches within a patient. Cunique and Eunique require absence in both other columns."
)
showtab(ax)
print("Sums", *ax.sum())
print("Cases with at least one", *(ax > 0).sum())
print(
    "All listed tumor variants also in ELA, restricting to those with tumor calls",
    *ax.index[(ax.Cancer > 0) & (ax.Cunique == 0)],
)
for col in [ac, ac[ac.ELA > 0]]:
    out(
        "n, cancer and ELA medians, paired t P, signed-rank P",
        len(col),
        col.Cancer.median(),
        col.ELA.median(),
        st.ttest_rel(col.Cancer, col.ELA).pvalue,
        st.wilcoxon(col.Cancer, col.ELA, method="auto").pvalue,
    )
out(
    "Paired t range omitting each person",
    *np.round(
        np.sort(
            [st.ttest_rel(ac.drop(h).Cancer, ac.drop(h).ELA).pvalue for h in ac.index]
        )[[0, -1]],
        8,
    ),
)
print(
    "Shared with cancer and normal, cancer only, normal only, neither",
    *[
        int(((ax.CE.gt(0) == a) & (ax.NE.gt(0) == b)).sum())
        for a, b in [(1, 1), (1, 0), (0, 1), (0, 0)]
    ],
)
for z in [ax, ax.drop("2")]:
    a = int(((z.CE > 0) & (z.NE == 0)).sum())
    b = int(((z.CE == 0) & (z.NE > 0)).sum())
    out(
        "Patients, exact McNemar P for any match to tumor vs normal",
        len(z),
        st.binomtest(a, a + b).pvalue,
    )
print(
    "Cases with both CE and NE only patterns and no three-way match",
    *ax.index[(ax.CE > 0) & (ax.NE > 0)],
    "all-three keys",
    sum(mask.all(axis=1)),
)
print(
    "Cancer gene, categories I+II events, cases, matched events, percent of 19, percent of 10"
)
nsc = raw[(raw.region == "Cancer") & (raw.cat != "Category III")]
for gene, rows in nsc.groupby("gene"):
    out(
        gene,
        len(rows),
        rows["case"].nunique(),
        sum(rows.origin == "ELA"),
        100 * len(rows) / len(nsc),
        10 * rows["case"].nunique(),
    )
print("Protein-changing category calls and matches", len(nsc), len(ns))
for n, v0 in raw.groupby(["region", "origin"]):
    out(
        *n,
        "total, below 0.15, median of allele fraction and depth",
        len(v0),
        sum(v0.frac < 0.15),
        v0.frac.median(),
        v0.depth.median(),
    )


# Exact assignment check. Nonzero diagonal matches are tested against intact
# ELA profiles reassigned to cases. This is a correspondence check only.
def bucket(x, region):
    return [
        set(
            map(tuple, x.loc[x.region.eq(region) & x["case"].eq(h), key[1:]].to_numpy())
        )
        for h in ax.index
    ]


def correspondence(x, left="Cancer"):
    u = bucket(x, left)
    v = bucket(x, "ELA")
    w = np.array([[len(a & b) for b in v] for a in u])
    dp = {0: Counter({0: 1})}
    for row in w:
        nxt = defaultdict(Counter)
        for used, dst in dp.items():
            for j, num in enumerate(row):
                if used & (1 << j):
                    continue
                z = nxt[used | (1 << j)]
                for k0, ct in dst.items():
                    z[k0 + int(num)] += ct
        dp = nxt
    fs = dp[2 ** len(w) - 1]
    tot = sum(fs.values())
    assert tot == math.factorial(len(w))
    hit = sum(num for k0, num in fs.items() if k0 >= w.trace())
    out(
        left,
        "score, off-diagonal matches, largest, at least observed, assignments, tail",
        w.trace(),
        w.sum() - w.trace(),
        max(fs),
        hit,
        tot,
        hit / tot,
    )


print(
    "Profile relabeling. All calls, categories I+II, no cross-patient recurrences, and normal vs ELA"
)
correspondence(raw)
correspondence(raw[raw.cat != "Category III"])
correspondence(raw[raw.groupby(key[1:])["case"].transform("nunique") == 1])
correspondence(raw, "Normal")


# Integer signed-rank distribution accounting for ties with doubled midranks.
# All sign changes equiprobable under a symmetric independent null.
def signed(z, by_rank=True):
    z = np.asarray(z)
    z = z[z != 0]
    scores = (
        np.rint(st.rankdata(np.abs(z)) * 2).astype(int)
        if by_rank
        else np.abs(z).astype(int)
    )
    obs = sum(scores[z > 0])
    counts = Counter({0: 1})
    for val in scores:
        counts += Counter({a + int(val): n for a, n in counts.items()})
    return sum(
        n
        for k, n in counts.items()
        if abs(2 * k - sum(scores)) >= abs(2 * obs - sum(scores))
    ) / (2 ** len(z))


def rowratios(h):
    return [
        Fraction(int(k), int(d0))
        for k, d0 in zip(countn.loc[h.index, "ELA"], covn.loc[h.index, "ELA"])
    ], [
        Fraction(int(k), int(d0))
        for k, d0 in zip(countn.loc[h.index, "Cancer"], covn.loc[h.index, "Cancer"])
    ]


def summarise(vv, cat):
    dx = vv.ELA - vv.Cancer
    out(
        cat,
        "n, positive, negative, mean and median ELA minus tumor, paired t P",
        len(vv),
        sum(dx > 0),
        sum(dx < 0),
        dx.mean(),
        dx.median(),
        st.ttest_rel(vv.ELA, vv.Cancer).pvalue,
    )
    return dx


for desc, h in [("All shared", maf), ("Protein-changing", ns)]:
    print(desc)
    dx = summarise(h, "variant weighted")
    g = dx.groupby(level="case")
    showtab(g.agg(["size", "min", "max", "mean"]).round(6))
    cm = g.mean()
    out(
        "patient weighted n, positive patients, negative, mean, median, rank P, sign-flip P on mean",
        len(cm),
        sum(cm > 0),
        sum(cm < 0),
        cm.mean(),
        cm.median(),
        signed(np.rint(cm * 1e8)),
        signed(np.rint(cm * 1e8), False),
    )
    out(
        "exact signed ranks on displayed three-decimal differences",
        signed(np.rint(dx * 1000).astype(int)),
    )
    # Use supporting/total ratios directly to avoid boundary choices from display rounding.
    e, c = rowratios(h)
    un = [i - j for i, j in zip(e, c)]
    vals = np.array([float(z) for z in un])
    out(
        "from counts, average over variants, average over patients, signed-rank P, paired t P",
        vals.mean(),
        pd.Series(vals, index=h.index).groupby(level="case").mean().mean(),
        signed(vals),
        st.ttest_1samp(vals, 0).pvalue,
    )
    out(
        "rank P after rounding each original fraction to whole percent, tumor and ELA",
        signed(np.rint(100 * np.array(e, float)) - np.rint(100 * np.array(c, float))),
    )
    for k0 in cm.index:
        rem = dx[dx.index.get_level_values("case") != k0]
        out(
            "omit case",
            k0,
            len(rem),
            sum(rem > 0),
            sum(rem < 0),
            rem.mean(),
            cm.drop(k0).mean(),
        )
out(
    "Ten paired count differences exact sign flips on their mean",
    signed((ac.ELA - ac.Cancer).to_numpy(), False),
)


# Figure 3, native raster. Read count bars and the 37 x 30 grid.
fig = np.array(gaimg(6))
green = (fig[:, :, 1].astype(float) - fig[:, :, 0] > 50) & (
    fig[:, :, 1].astype(float) - fig[:, :, 2] > 45
)
xs = rv(green[:305].sum(axis=0) > 1)


def mean1d(a):
    return [(x + y) / 2 for x, y in a]


genes = "APC TP53 SMARCA4 PIK3CA IRAIN NRG1 ERBB4 CHEK2 KIT MAP3K1 PDGFRB FGFR1 NOTCH1 ERBB2 NF1 JAK1 FBXW7 KIF5B ARID2 NOTCH2 ERBB3 TACC3 SMO CCDC6 RAF1 PTCH1 CIT BRCA2 AKT1 IGF1R STK11 NOTCH3 JAK3 AXIN1 CREBBP NT5C2 NBPF20".split()


def cell(im):
    a, b, c = np.median(im.reshape(-1, 3), axis=0)
    if c < 100 and a > 165:
        return 1 if b < 120 else 2
    if max(a, b, c) < 236:
        return 3
    return 0


def gridread(shiftx, shifty):
    grid = []
    abars = np.zeros(30, dtype=int)
    for x1, x2 in xs:
        y1 = np.flatnonzero(green[:, (x1 + x2) // 2])[0]
        j = round(((x1 + x2) / 2 - 226.5) / 61.03)
        abars[j] = round((305 - y1) * 40 / 292)
    for j in range(30):
        x = round(226.5 + 61.03 * j)
        reg = ["Normal", "Cancer", "ELA"][j // 10]
        cid = str(1 + j % 10)
        for i, gene in enumerate(genes):
            y = round(383.3 + 29.73 * i)
            x += shiftx
            y += shifty
            crop = fig[y - 9 : y + 10, x - 19 : x + 20, :]
            x -= shiftx
            cc = cell(crop)
            star = np.sum(np.max(crop, axis=2) < 95)
            rows = raw[(raw["case"] == cid) & (raw.region == reg) & (raw.gene == gene)]
            expected = [
                {"Category I": 1, "Category II": 2, "Category III": 3}[lab]
                for lab in rows.cat.unique()
            ]
            grid.append(
                [
                    reg,
                    cid,
                    gene,
                    cc,
                    min(expected, default=0),
                    bool(star > 4),
                    bool((rows.cos != "").any()),
                    star,
                    len(rows),
                    cc in expected if len(expected) else cc == 0,
                ]
            )
    cg = pd.DataFrame(
        grid,
        columns=[
            "region",
            "id",
            "gene",
            "cell",
            "expect",
            "symbol",
            "inCOS",
            "black",
            "n",
            "any",
        ],
    )

    return cg, abars.reshape(3, 10)


assert set(genes) == set(raw.gene)
cg, bars = gridread(0, 0)
target = ac[["Normal", "Cancer", "ELA"]].to_numpy().T
print(
    "Figure 3 height estimates. Rows normal, cancer, ELA. Count matches",
    np.sum(bars == target),
    "of 30.",
)
for b in bars:
    print(*b, "total", sum(b))
for u in range(3):
    for i in range(10):
        if bars[u, i] != target[u, i]:
            print(
                "height mismatch",
                ["Normal", "Cancer", "ELA"][u],
                i + 1,
                bars[u, i],
                target[u, i],
            )
# 0 blank, 1 red, 2 yellow, 3 grey. Allow any category listed for the same cell.
print(
    "Gene grid. Cells, plotted nonblank, listed nonblank, agree on presence, agree allowing any listed class"
)
print(
    len(cg),
    sum(cg.cell > 0),
    sum(cg.n > 0),
    sum((cg.cell > 0) == (cg.n > 0)),
    sum(cg["any"]),
)
print(
    "Disagreement. Cell, first listed category by category number, star, COSMIC field nonempty, black pixels, number of variants, agreement allowing multiple categories."
)
showtab(cg[(~cg["any"]) | (cg.symbol != cg.inCOS)].set_index(["region", "id", "gene"]))
print(
    "Stars and non-empty COSMIC cells, agreement",
    sum(cg.symbol),
    sum(cg.inCOS),
    sum(cg.symbol == cg.inCOS),
)
for x, y in [(-2, -2), (2, 2)]:
    test, _ = gridread(x, y)
    print(
        "Moved boxes",
        x,
        y,
        "category cells unchanged",
        sum(test.cell == cg.cell),
        "star readings unchanged",
        sum(test.symbol == cg.symbol),
    )
# Figure 4. For each visually identified block, measure the three colors.
# Unit spacing is about 20.3 pixels per variant. The colored core loses a
# few pixels to borders. Restrict to runs >= 10 pixels to omit text and edges.
f4 = np.array(gaimg(7)).astype(int)


def bands4(x, top, bottom):
    strip = np.median(f4[top:bottom, x - 5 : x + 6], axis=1)
    r, gc, b = strip.T
    labs = [
        (r > 170) & (gc < 130) & (b < 110),
        (r > 171) & (gc > 166) & (b < 125),
        (r < 230) & (r > 135) & (gc < 235) & (b < 235) & (abs(r - b) < 23),
    ]
    return [
        [(l + top, u + top, u - l + 1) for l, u in rv(z) if u - l >= 5] for z in labs
    ]


blocks4 = [
    (1, "CE", 265),
    (1, "E", 205),
    (2, "CE", 709),
    (2, "E", 651),
    (2, "C", 774),
    (3, "CE", 1176),
    (3, "E", 1115),
    (3, "C", 1230),
    (4, "CE", 1680),
    (4, "E", 1619),
    (4, "C", 1746),
    (5, "CE", 142),
    (6, "CE", 559),
    (7, "E", 927),
    (8, "NE", 1349),
    (8, "CE", 1479),
    (8, "E", 1411),
    (9, "NE", 1780),
    (9, "CE", 1914),
    (9, "E", 1849),
]

colkey = {"Category I": 0, "Category II": 1, "Category III": 2}
refs = defaultdict(lambda: np.zeros(3, dtype=int))
for _, rows0 in raw.groupby(key):
    kind = "".join(k for k in "CNE" if any(r[0] == k for r in rows0.region))
    refs[(int(rows0["case"].iloc[0]), kind)][colkey[rows0.cat.iloc[0]]] += 1
assert set(refs) == {(i, s) for i, s, x in blocks4}
for dx in [0, -3, 3]:
    counts = 0
    agree = 0
    for n, side, x in blocks4:
        regs = bands4(x + dx, 130 if n <= 4 else 1610, 1168 if n <= 4 else 2110)
        core = np.array([max([k[2] for k in a if k[2] >= 10], default=0) for a in regs])
        obs = np.where(core > 0, np.rint((core + 4) / 20.3), 0).astype(int)
        if dx == 0:
            print(
                "Fig 4",
                n,
                side,
                "core pixels",
                *core,
                "read",
                *obs,
                "table",
                *refs[n, side],
            )
        counts += sum(obs)
        agree += sum(obs == refs[n, side])
    print(
        "Figure 4 scan offset, variant total, matching category entries out of 60",
        dx,
        counts,
        agree,
    )
# Figure S1. Digitize 18 color swatches. No case or gene labels enter the optimization.
from scipy.optimize import linear_sum_assignment

pal = np.array([im[l : u + 1, 561, :].min(axis=0) for l, u in pos[:18]], dtype=float)
leg = [
    (v[0] if v[:2] != "10" else "10", re.sub(r"^\d+", "", v))
    for v in "2TP53 3TP53 4NF1 4APC 4APC 4ERBB2 4FGFR1 4MAP3K1 4NOTCH1 4PDGFRB 5TP53 6APC 6ERBB4 6NRG1 6SMARCA4 7APC 7APC 10APC".split()
]
xs = np.arange(219, 445)
u = (xs - 217.5) / (445.5 - 217.5)


def scorelines(v, tol=2):
    lines = v[["Cancer", "ELA"]].to_numpy().T
    yl = 496.75 - 402.6 * (np.outer(lines[0], 1 - u) + np.outer(lines[1], u))
    windows = im[
        np.rint(yl[:, :, None] + np.arange(-tol, tol + 1)).astype(int),
        xs[None, :, None],
        :,
    ].astype(float)
    dist = np.max(abs(windows[:, :, :, None, :] - pal[None, None, None, :, :]), axis=-1)
    scores = (dist.min(axis=2) < 12).mean(axis=1).T
    rows, ix = linear_sum_assignment(-scores)
    return scores, ix


def report_lines(s, t, model):
    mat, ass = scorelines(s, t)
    print("S1", model, "radius", t, "identity by table row in analysis", *(ass + 1))
    order = mat[np.arange(len(ass)), ass]
    print(
        "match fraction range",
        round(min(order), 4),
        round(max(order), 4),
        "individually best",
        sum(mat.argmax(axis=1) == ass),
    )
    return ass, mat


ii, sc = report_lines(ns, 2, "display fractions")
for i, j0 in enumerate(ii):
    print(
        "S1",
        i + 1,
        "legend",
        *leg[i],
        "matched",
        ns.index[j0][0],
        ns.gene.iloc[j0],
        "endpoints percent",
        *(ns.iloc[j0][["Cancer", "ELA"]].to_numpy(float) * 100).round(3),
        "hit and next best",
        round(sc[i, j0], 4),
        round(sorted(sc[i])[-2], 4),
    )
print(
    "same gene",
    sum(ns.gene.iloc[j] == leg[i][1] for i, j in enumerate(ii)),
    "same case",
    sum(ns.index[j][0] == leg[i][0] for i, j in enumerate(ii)),
)
print(
    "Legend case to S4 case",
    sorted(set((leg[i][0], ns.index[j][0]) for i, j in enumerate(ii))),
)
for radius in [1, 2, 3]:
    idx, sc1 = report_lines((countn / covn).loc[ns.index], radius, "support/coverage")
    print("matches reference assignment", sum(idx == ii))


def linesfit(i, v, xleft=217.5, xright=445.5):
    xs0 = np.arange(220, 444)
    tv = (xs0 - xleft) / (xright - xleft)
    a0, b0 = v
    pts = np.where(
        (np.abs(im[285:480, xs0, :].astype(int) - pal[i]).max(-1) < 12)
        & (
            np.abs(
                np.arange(285, 480)[:, None]
                - (496.7 - 402.3 * (a0 * (1 - tv) + b0 * tv))
            )
            < 4
        )
    )
    yy = pts[0] + 285
    px = pts[1]
    slope, inter = np.polyfit(tv[px], yy, 1)
    return tuple(100 * (496.7 - np.array([inter, inter + slope])) / 402.3)


fitted = np.array(
    [linesfit(i, v) for i, v in enumerate(ns[["Cancer", "ELA"]].to_numpy()[ii])]
)
out(
    "Rounding each fitted pair to whole percent. Largest difference in points vs S4, exact rank P, paired t P",
    abs(np.rint(fitted) - 100 * ns[["Cancer", "ELA"]].to_numpy()[ii]).max(),
    signed(np.diff(np.rint(fitted), axis=1).ravel()),
    st.ttest_rel(np.rint(fitted[:, 0]), np.rint(fitted[:, 1])).pvalue,
)
# Marker study, a separate cohort. From Yamada et al., PMID 35172301,
# abstract, results and Discussion of Figure 5. Explore missing reverse discordance.
print(
    "Yamada. 14 of 21 tumors stained positive. Of those 14, 11 surface samples were negative."
)
for rev in range(8):
    out(
        "If reverse discordant pairs among seven =",
        rev,
        "paired exact P",
        st.binomtest(11, 11 + rev).pvalue,
    )
