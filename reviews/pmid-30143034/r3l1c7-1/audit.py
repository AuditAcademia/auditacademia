"""Read the original files and 2020 replacement. Only aggregate diagnostics are printed.
Run as python -I audit.py lgt lgerr. No network, patient listings or study code.
"""

from pathlib import Path
import sys, collections, numpy as np, openpyxl as xl, pandas as pd, re

base = Path(sys.argv[1])


def wb(n):
    return xl.load_workbook(
        base / f"13059_2018_1501_MOESM{n}_ESM.xlsx", read_only=True, data_only=True
    )


def dataframes(n):
    book = wb(n)
    o = []
    for s in book:
        v = list(s.values)
        if n == 3 and len(v) > 20:
            df = pd.DataFrame(v[4:], columns=v[1]).dropna(how="all")
        elif n == 3:
            df = pd.DataFrame(v).dropna(how="all")
        else:
            df = pd.DataFrame(v[2:], columns=v[1]).dropna(how="all")
        o.append(df)
    book.close()
    return o


import math, json, csv
from scipy import stats as st
from bs4 import BeautifulSoup
import fitz, cv2


def j(f):
    return json.loads(f.read_text("utf8"))


def fnum(x):
    return f"{x:.7g}"


def nums(y):
    return " ".join(fnum(r) for r in y)


def mwu(x, y):
    return st.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic")


def bh(p):
    return st.false_discovery_control(p)


def doc(f):
    return BeautifulSoup(f.read_bytes(), "xml")


def readrows(doc0):
    return [
        [c.get_text(" ", strip=True) for c in t.select("th,td")]
        for t in doc0.select("tr")
    ]


pp = base
err = Path(sys.argv[2])
article = doc(pp / "article.xml")
table = readrows(article)
nums_at = lambda k: [int(s) for s in re.findall(r"\d+", table[k][-1])]
print("TABLE 1 and file counts. Order NCI then TCGA where specified.")
print(
    "TCGA age below/above plus unknown",
    sum(nums_at(i)[0] for i in [4, 5, 6]),
    "vs total 974",
)
print(
    "TP53 known by histology and unknown",
    nums_at(-3),
    nums_at(-2),
    nums_at(-1),
    "known",
    sum(nums_at(-3) + nums_at(-2)),
    "vs Results 409",
)
bg, readme = dataframes(3)
(pt,) = dataframes(4)
(nci,) = dataframes(5)
(tc,) = dataframes(6)


def corrected(bp):
    book = xl.load_workbook(
        bp / "13059_2020_1961_MOESM1_ESM.xlsx", read_only=True, data_only=True
    )
    v = list(book.active.values)
    book.close()
    return pd.DataFrame(v[2:], columns=v[1])


cg = corrected(err)
ctg = cg.iloc[:, 16:].astype(float)
names = ctg.columns.to_series().str.extract("g__([^;]+)", expand=False)
ncgen = ctg.set_axis(names, axis=1).T.groupby(level=0).sum().T

g9 = [
    "Acidovorax",
    "Brevundimonas",
    "Comamonas",
    "Tepidimonas",
    "Rhodoferax",
    "Klebsiella",
    "Leptothrix",
    "Polaromonas",
    "Anaerococcus",
]
ct = cg.Tissue.eq("T")
css = cg.histo.eq("SCC")
cad = cg.histo.eq("AD")
c9 = ncgen.loc[ct & (css | cad), g9].copy().assign(project=css, plate=cg.Plate_num)

print(
    "NCI 2018 original sample rows",
    nci.Tissue.value_counts().to_dict(),
    "features",
    nci.shape[1] - 15,
)
print(
    "File 4 distribution by plate",
    pt.Plate.value_counts().to_dict(),
    "total",
    pt.shape[0],
)
print(
    "2020 corrected sample rows",
    cg.Tissue.value_counts().to_dict(),
    "features",
    ctg.shape[1],
    "row total range",
    nums([ctg.sum(axis=1).min(), ctg.sum(axis=1).max()]),
)
assert np.allclose(ncgen.Acidovorax, cg.b__Acidovorax, atol=6e-7)
print(
    "BG data columns in file 3, genus totals in percent. Includes composite and PCR negatives"
)
print(" ".join(map(str, bg.columns[1:])))
print(
    nums(
        bg.loc[bg.iloc[:, 0].str.contains("g__Acidovorax", na=False)].iloc[:, 1:].sum(0)
    )
)
for k, r in cg.groupby("Tissue"):
    val = r.b__Acidovorax
    print(
        "replacement file",
        k,
        len(r),
        int(sum(val > 0)),
        "positive, mean and maximum",
        nums([val.mean(), val.max()]),
    )
print("S7 check in printed order. All rows, including BG. Tumor only for comparison")
print("genus mean SD skew kurtosis min Q1 median Q3 max frequency | mean in tumors")
for col in g9:
    z = ncgen[col]
    print(
        col,
        nums(
            [
                z.mean(),
                z.std(),
                st.skew(z),
                st.kurtosis(z, fisher=False),
                *z.quantile([0, 0.25, 0.5, 0.75, 1]),
                (z > 0).mean(),
            ]
        ),
        "|",
        fnum(z[ct].mean()),
    )
assert np.allclose(
    ncgen[g9].mean(),
    [0.0474, 0.0027, 0.0027, 0.0041, 0.0005, 0.0146, 0.0001, 0.0001, 0.0008],
    atol=0.00005,
)
print(
    "Smoking (numeric codes, interpretation conditional). Codes by histology incl adenocarcinoma and SCC"
)
print(
    "\n".join(
        line.rstrip()
        for line in pd.crosstab(cg[ct].histo, cg[ct].did_smoke, dropna=False)
        .to_string()
        .splitlines()
    )
)
for i, mask in [("all", ct), ("AD", ct & cad), ("SCC", ct & css)]:
    strata = [ncgen.Acidovorax[mask & cg.did_smoke.eq(k)] for k in range(3)]
    print(
        i,
        "codes 0/1/2",
        list(map(len, strata)),
        "means",
        nums(v.mean() for v in strata),
        "KW",
        fnum(st.kruskal(*strata).pvalue) if all(map(len, strata)) else "empty group",
    )
print("codes 1 and 2 alone in SCC, rank p", fnum(mwu(strata[1], strata[2]).pvalue))
print(
    "Code 0 available pack years",
    sorted(cg.loc[ct & cg.did_smoke.eq(0), "pack_yrs"].dropna().unique()),
)
ad = fitz.open(pp / "13059_2018_1501_MOESM1_ESM.pdf")
s2 = re.findall(r"Total\s+((?:[0-9]+\s+){7}[0-9]+)\s+Average", ad[16].get_text())
runs = np.array([list(map(int, x.split())) for x in s2])
assert runs.shape == (4, 8)
print(
    "S2 clean sequence table last column, total, residuals",
    runs[:, -1].tolist(),
    sum(runs[:, -1]),
    (runs[:, 2] - runs[:, 3:].sum(1)).tolist(),
)
print(
    "S4 positive 4/57 vs 51/57 different targets, possible common positives",
    max(0, 4 + 51 - 57),
    "through",
    min(4, 51),
)
print(
    "S5 article supplement. Half-width / 1.96 approximates SE on the printed scale. Test centres 0 and 1."
)
s5 = [
    ("Tepidimonas", 1.95, 0.68, 3.22, 0.0026, 0.23),
    ("Brevundimonas", 2.64, 0.77, 4.51, 0.0057, 0.23),
    ("Acidovorax", 1.53, 0.38, 2.68, 0.0093, 0.23),
    ("Klebsiella", 1.38, 0.17, 2.59, 0.025, 0.46),
    ("Anaerococcus", 1.96, 0.18, 3.74, 0.031, 0.46),
    ("Rhodoferax", 1.51, 0.03, 3.06, 0.054, 0.46),
]
for name, b, l, u, pval, qval in s5:
    se = (u - l) / 3.92
    print(
        name,
        "estimate endpoints P FDR",
        nums([b, l, u, pval, qval]),
        "diagnostic P vs 0 and 1",
        nums(2 * st.norm.sf(abs(np.array([b, b - 1])) / se)),
    )
print(
    "S5 P < .05, FDR < .05, intervals excluding 1",
    *[
        sum(test for test in opt)
        for opt in [
            [r[4] < 0.05 for r in s5],
            [r[5] < 0.05 for r in s5],
            [r[2] > 1 or r[3] < 1 for r in s5],
        ]
    ],
)
print(
    "S11 coefficient/SE, two-sided Wald P and exp(coef)",
    nums([4.806122 / 1.825424, st.norm.sf(4.806122 / 1.825424) * 2, np.exp(4.806122)]),
)
print("Replacement file 47 SCC vs 66 AD. Rank-test family sensitivity")
clean = ncgen.loc[ct & (css | cad)]
a = mwu(clean.loc[css.loc[clean.index]], clean.loc[~css.loc[clean.index]]).pvalue
print(
    len(a),
    "nonempty genus labels. Raw P < .05 and BH < .05",
    sum(a < 0.05),
    sum(bh(a) < 0.05),
)
for mask in [
    np.ones(len(a), bool),
    clean.columns.isin(g9),
    clean.gt(0).mean().gt(0.10).to_numpy(),
]:
    print(
        "family",
        int(mask.sum()),
        "BH < .05",
        sum(bh(a[mask]) < 0.05),
        "Acidovorax q",
        fnum(
            pd.Series(bh(a[mask]), index=clean.columns[mask]).get("Acidovorax", np.nan)
        ),
    )

import fitz, collections, numpy as np

p = base
fd = fitz.open(p / "article.pdf")


def drawings(q):
    return q.get_drawings()


v = drawings(fd[8])


def cl(u):
    return tuple(int(round(255 * z)) for z in u["fill"]) if u.get("fill") else tuple()


from scipy import stats as st


def tracks(a, b, nn, scale=64):
    palette = [
        [(227, 26, 28), (31, 120, 180)],
        [(217, 217, 217), (115, 115, 115), (0, 0, 0)],
        [(77, 175, 74), (255, 255, 51)],
    ] + [
        [
            (235, 235, 235),
            (224, 243, 219),
            (204, 235, 197),
            (168, 221, 181),
            (123, 204, 196),
            (78, 179, 211),
            (43, 140, 190),
            (8, 104, 172),
            (8, 64, 129),
        ]
    ] * 8
    coords = np.arange(nn) + 0.5
    mat = []
    for y, palette0 in zip([175, 182, 190] + list(204 + np.arange(8) * 20.6), palette):
        pix = fd[8].get_pixmap(
            clip=fitz.Rect(a - 0.03, y - 0.06, b + 0.03, y + 0.06),
            matrix=fitz.Matrix(scale, scale),
        )
        xx = np.floor((a + coords * (b - a) / nn) * scale).astype(int) - pix.x
        q = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, 3)[
            pix.height // 2, xx
        ]
        diff = np.max(np.abs(q[:, None, :] - np.array(palette0)), axis=2)
        assert np.max(diff.min(axis=1)) <= 3, (
            y,
            nn,
            np.max(diff.min(axis=1)),
            sum(diff.min(axis=1) > 3),
        )
        mat.append(diff.argmin(axis=1))
    return np.array(mat)


cores = [(127.559, 248.654, 68), (307.168, 428.263, 394)]

print(
    "FIGURE 4. Fit equal-spaced cells to the first bacterial row. Some fills are gradients."
)
for a, b, n in cores:
    xs = [
        z["rect"].x0
        for z in v
        if a - 0.01 < z["rect"].x0 < b
        and z["rect"].y0 < 202 < z["rect"].y1
        and cl(z)
        and len(z["items"]) == 1
    ]
    w = np.median(
        [
            z["rect"].width
            for z in v
            if a - 0.01 < z["rect"].x0 < b
            and z["rect"].y0 < 202 < z["rect"].y1
            and cl(z)
            and len(z["items"]) == 1
        ]
    )
    ok = []
    for nn in range(len(xs), len(xs) + 80):
        kk = (np.asarray(xs) - a) * nn / (b - a)
        if abs(kk - kk.round()).max() < 0.025 and abs(w * nn / (b - a) - 1) < 0.025:
            ok.append(nn)
    print("columns passing grid tolerance", ok)
    assert ok == [n]
    tr = tracks(a, b, n, 40)
    assert np.array_equal(tr, tracks(a, b, n, 72))
    hst, sm, mstat = tr[:3]
    print(
        "AD WT/mut and SCC WT/mut",
        np.bincount(hst * 2 + mstat, minlength=4).tolist(),
        "smoking never/former/current",
        np.bincount(sm, minlength=3).tolist(),
    )
    print(
        "Rank tests on bins alone, not original values. Order Acidovorax Klebsiella Rhodoferax Comamonas Delftia Anaerococcus Polaromonas Leptothrix"
    )
    for k, ix in [("all", hst >= 0), ("SCC", hst == 1), ("AD", hst == 0)]:
        x0 = tr[3:].T
        pp0 = mwu(x0[ix & (mstat == 1)], x0[ix & (mstat == 0)]).pvalue
        print(k, nums(pp0), "q < .01", sum(bh(pp0) < 0.01))


def ends(lo, hi):
    # Start of each horizontal whisker. The blue/black bar image is independent.
    return [
        r.x0
        for r in sorted(
            [
                item["rect"]
                for item in v
                if lo < item["rect"].x0 < hi
                and 424 < item["rect"].y0 < 487
                and item["rect"].width > 0.03
                and item["rect"].height < 0.015
            ],
            key=lambda r: r.y0,
        )
    ]


def black_end(y, a, b):
    scale = 32
    pix = fd[8].get_pixmap(
        matrix=fitz.Matrix(scale, scale),
        clip=fitz.Rect(a, y + 1.4, b, y + 1.8),
        colorspace=fitz.csGRAY,
    )
    row = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width)[
        pix.height // 2
    ]
    # Ignore the narrow ends of error bars, taking the last bar run at least 1.4 pt long.
    runs0 = [
        r
        for r in np.split(
            np.where(row < 70)[0], np.where(np.diff(np.where(row < 70)[0]) > 1)[0] + 1
        )
        if len(r) >= scale * 1.4
    ]
    return (pix.x + runs0[-1][-1] + 1) / scale


def axis_c(x):
    return (x - 173.8) / 33.8 if x < 225 else 5 + (x - 233.88) * 5 / (249.73 - 233.88)


yc = [427.83, 442.18, 456.53, 470.88, 485.22]
yd = [428.05, 442.31, 456.58, 470.84, 485.11]
print("C/D in plot order Acidovorax Klebsiella Rhodoferax Comamonas Polaromonas")
bc = np.array([axis_c(black_end(y, 173, 275)) for y in yc])
bd = np.array([(black_end(y, 354, 449) - 354.43) / 26.745 for y in yd])
print(
    "C end of bar from raster",
    nums(bc),
    "vector whisker start",
    nums(map(axis_c, ends(185, 275))),
)
print("D end of bar from raster", nums(bd), "folds if log2", nums(np.exp2(bd)))
print(
    "D vector whisker start where present",
    nums((x - 354.43) / 26.745 for x in ends(364, 445)),
)
assert bc[3] > 13.5 and bd[1] > 3
gg = ["Acidovorax", "Klebsiella", "Rhodoferax", "Comamonas", "Polaromonas"]


def possible_totals(seq, count):
    # Bit j encodes a reachable sum j with exactly count rows.
    states = [1] + [0] * count
    for item in seq:
        for i in range(count, 0, -1):
            states[i] |= states[i - 1] << int(item)
    return states[-1]


def attainable(q, goal):
    # Omit any 1 row, take 11 wild-type and the other 35 mutant.
    ranges = np.zeros((2, 2)) + np.inf
    for removed in np.unique(q):
        other = np.delete(q, np.where(q == removed)[0][0])
        given = int(other.sum())
        bits = possible_totals(other, 11)
        wt = np.arange(1, given)
        counts = np.unpackbits(
            np.frombuffer(bits.to_bytes(given // 8 + 1, "little"), dtype=np.uint8),
            bitorder="little",
        )
        wt = wt[counts[wt] > 0]
        ratio = (given - wt) / 35 / (wt / 11)
        for i, u in enumerate([np.log2(ratio), ratio]):
            if len(u):
                l = np.argmin(abs(u - goal))
                if abs(u[l] - goal) < ranges[i, 0]:
                    ranges[i] = [abs(u[l] - goal), u[l]]
    return ranges[:, 1]


ticks = ncgen.loc[ct & css, gg].to_numpy() * 5500
assert len(ticks) == 47 and np.allclose(ticks, np.rint(ticks), atol=1e-8, rtol=0)
ticks = np.rint(ticks).astype(int)
for nme, units, shown in zip(gg, ticks.T, bc):
    print(
        "SCC",
        nme,
        "total",
        units.sum(),
        "zero rows",
        sum(units == 0),
        "closest possible per-bar values, log2 then plain ratio",
        nums(attainable(units, shown)),
    )
co = ticks[:, 3]
top = (sum(co) - 1) * 11 / 35
print(
    "Comamonas finite ratio ceiling",
    fnum(top),
    "log2",
    fnum(np.log2(top)),
    "log2 if +1 to each group total including zero WT",
    fnum(np.log2((sum(co) + 1) * 11 / 35)),
)
print(
    "With zero WT the denominator for the printed ratio is zero. A post-hoc offset to each total to match this bar alone would need",
    fnum(sum(co) / (np.exp2(bc[3]) * 35 / 11 - 1)),
    "grid units at most",
)

defs3 = fd[6].get_drawings()


def nmarkers(lo, hi, rgb, fill=True):
    def matching(obj):
        cc = obj.get("fill" if fill else "color")
        return cc and tuple(int(round(255 * z)) for z in cc) == rgb

    return np.asarray(
        [
            (r.y0 + r.y1) / 2
            for obj in defs3
            for r in [obj["rect"]]
            if 140 < r.x0 < 239
            and lo < r.y0 < hi
            and 2.1 < r.width < 2.5
            and 2.1 < r.height < 3.94
            and matching(obj)
        ]
    )


print(
    "Figure 3 NCI panels. Count only fills for SCC markers to avoid double counting strokes."
)
for c, col in enumerate([(0, 0, 0), (160, 160, 164), (128, 128, 128)]):
    ys = nmarkers(116, 181, col, c == 0)
    print(
        "3a",
        c,
        len(ys),
        "max calibrated fraction",
        fnum((167.01 - min(ys)) * 0.1 / (167.01 - 155.54)),
    )
for c, (lo, hi, y0, dy, step) in enumerate(
    [
        (221, 287, 276.80, 38.67, 0.20),
        (314, 386, 375.79, 38.68, 0.20),
        (401, 497, 473.26, 46.43, 0.40),
    ]
):
    for flag, clr, cc in [("AD", (255, 0, 0), cad), ("SCC", (0, 0, 255), css)]:
        vals = np.sort((y0 - nmarkers(lo, hi, clr)) * step / dy)
        data_u = np.sort(ncgen.loc[ct & cc & cg.did_smoke.eq(c), "Acidovorax"])
        print(
            "3b",
            c,
            flag,
            len(vals),
            "max",
            fnum(vals[-1]),
            "corrected data count",
            len(data_u),
            "sorted point max gap",
            fnum(np.max(abs(vals - data_u)))
            if len(vals) == len(data_u)
            else "unpaired",
        )
        if c == 0 and flag == "SCC":
            print(
                "two highest in SCC never panel",
                nums(vals[-2:]),
                "nearest distance across all SCC rows",
                nums(
                    min(abs(ncgen.loc[ct & css, "Acidovorax"] - k)) for k in vals[-2:]
                ),
            )
print(
    "3d approximate percent probe-positive near nuclei, using red rectangles on lower 0 to 20 axis",
    nums(
        r.height * 20 / (484.99 - 453.21)
        for it in defs3
        for r in [it["rect"]]
        if cl(it) == (255, 0, 0) and r.width > 25 and 454 < r.y0 < 469 and r.x0 > 380
    ),
)


# Two-sided stratified rank sum. Fix the number of squamous tumors on each
# plate. Use twice the within-plate midranks for integer scores with ties.
def contrast(z, b, label="project", show=True):
    f = z[label].to_numpy(bool)
    x = z[b].to_numpy(float)
    u = mwu(x[f], x[~f])
    fold = x[f].mean(0) / x[~f].mean(0)
    if show:
        print("sizes", f.sum(), (~f).sum(), "ratios", nums(fold))
        print("rank P", nums(u.pvalue), "BH", nums(bh(u.pvalue)))
    return fold, u.pvalue


def exact_one(r, m):
    # Count assignments by dynamic programming over rows.
    d = [collections.Counter() for i in range(m + 1)]
    d[0][0] = 1
    for i, val in enumerate(r):
        for k0 in range(min(m, i + 1), 0, -1):
            for a, v0 in d[k0 - 1].items():
                d[k0][a + int(val)] += v0
    a0 = min(d[m])
    out = np.zeros(max(d[m]) - a0 + 1, dtype=object)
    for k0, v0 in d[m].items():
        out[k0 - a0] = v0
    assert sum(out) == math.comb(len(r), m)
    return a0, out


def strat(z, b, label="project", exact=False, detail=False):
    rows = []
    ranks = []
    pairs = []
    contrast_rows = []
    weights = []
    vs = []
    den = 1
    n = 0
    for c, r0 in z.groupby("plate"):
        if r0[label].nunique() != 2:
            continue
        f = r0[label].to_numpy(bool)
        x = r0[b].to_numpy(float)
        m0 = int(f.sum())
        m1 = len(f) - m0
        r = np.rint(2 * st.rankdata(x, axis=0)).astype(int) - (len(f) + 1)
        ranks.append((r, m0))
        rows.append(r[f].sum(0))
        vs.append(r.var(axis=0, ddof=1) * m0 * m1 / len(f))
        contrast_rows.append(x[f].mean(0) - x[~f].mean(0))
        weights.append(m0 * m1 / len(f))
        pairs.append(m0 * m1)
        den *= math.comb(len(f), m0)
        n += len(f)
        if detail:
            print(
                "plate",
                c,
                "n",
                m0,
                m1,
                "means for first column",
                nums([x[f, 0].mean(), x[~f, 0].mean()]),
            )
    obs = np.sum(rows, axis=0)
    pval = st.norm.sf(abs(obs / np.sqrt(np.sum(vs, axis=0)))) * 2
    print("mixed strata", len(rows), "rows", n, "pair comparisons", sum(pairs))
    print(
        "Pr(first higher, half ties)",
        nums(obs / (2 * sum(pairs)) + 0.5),
        "weighted mean difference",
        nums(np.average(contrast_rows, weights=weights, axis=0)),
    )
    print("stratified normal reference", nums(pval))
    if exact:
        tail = []
        for ix in range(len(b)):
            poly = np.array([1], dtype=object)
            shift = 0
            for r, m in ranks:
                lo, u = exact_one(r[:, ix], m)
                shift += lo
                poly = np.convolve(poly, u)
            assert sum(poly) == den
            tail.append(
                sum(poly[np.abs(np.arange(len(poly)) + shift) >= abs(obs[ix])]) / den
            )
        print(
            "conditional assignments",
            den,
            "exact rank P",
            nums(tail),
            "BH",
            nums(bh(tail)),
        )


print("NCI squamous / AD. Nine in S7 order, all rows with those histologies")
contrast(c9, g9)
strat(c9, g9, detail=True)
case = tc.iloc[:, 1]
code = tc.iloc[:, 2].str[:2]
sq = tc.iloc[:, 0] == "LUSC"
genus = lambda q: next(k for k in tc.columns[4:] if k.endswith("; " + q))

t_t = code == "01"
plate = tc.iloc[:, 2].str[-7:-3]
xx = tc[t_t].copy()
bench = (
    xx[[genus(z) for z in gg]]
    .astype(float)
    .set_axis(gg, axis=1)
    .assign(plate=plate, project=sq, person=case)
)
aa = bench.groupby("plate").agg(
    n=("project", "size"),
    SCC=("project", "sum"),
    high=("Acidovorax", lambda z: sum(z > 3)),
    avg=("Acidovorax", "mean"),
)

gen8 = [q0 for q0 in g9 if q0 != "Tepidimonas"]
spid = [
    1191061,
    358220,
    643561,
    232721,
    338969,
    397945,
    535289,
    1049565,
    573060,
    561177,
]
spcol = [next(s for s in tc.columns[4:] if s.startswith(f"taxid:{ss}|")) for ss in spid]
sptc = (
    tc.loc[t_t, spcol]
    .astype(float)
    .set_axis(spid, axis=1)
    .assign(plate=plate, project=sq, person=case)
)
tc8 = (
    tc.loc[t_t, [genus(r) for r in gen8]]
    .astype(float)
    .set_axis(gen8, axis=1)
    .assign(plate=plate, project=sq, person=case)
)

print("TCGA file 6. Tumor rows/people, non-tumor rows, empty rows with '?' marker")
for ix in [sq, ~sq]:
    print(
        tc.loc[ix].iloc[0, 0],
        sum(ix & t_t),
        case[ix & t_t].nunique(),
        sum(ix & ~t_t),
        sum(ix & tc.iloc[:, 4].eq("?")),
    )
print(
    "rows in >1 tumor record",
    case[t_t].duplicated(keep=False).sum(),
    "exact full duplicate rows",
    tc.duplicated().sum(),
)
print(
    "tumor participants",
    case[t_t].nunique(),
    "also in non-tumor",
    len(set(case[t_t]) & set(case[~t_t])),
)
print("Acidovorax S8 check, tumor rows mean SD min quartiles max positive fraction")
ac = bench.Acidovorax
print(
    nums([ac.mean(), ac.std(), *ac.quantile([0, 0.25, 0.5, 0.75, 1]), (ac > 0).mean()])
)
print(
    "Plate = penultimate barcode field. Combined IDs agree on plate",
    all(
        len({a.split("-")[-2] for a in v.split("/")}) == 1
        for v in tc.loc[t_t].iloc[:, 2]
    ),
)
print("plate n SCC Acidovorax >3 mean (top 5 by mean are descriptive)")
print(
    "\n".join(
        line.rstrip()
        for line in aa.sort_values("avg", ascending=False)
        .round(5)
        .to_string()
        .splitlines()
    )
)
print(
    "concentration above 3, five largest mean plates",
    aa.nlargest(5, "avg").high.sum(),
    "of",
    aa.high.sum(),
)
mix = aa.index[(aa.SCC > 0) & (aa.n > aa.SCC)]
print("Eight genus columns in S7 ordering, Tepidimonas unavailable", *gen8)
contrast(tc8, gen8)
print("Shared plates only, pooled")
contrast(tc8[tc8.plate.isin(mix)], gen8)
strat(tc8, gen8, exact=True, detail=True)
for plate0 in mix:
    zz = bench[(bench.plate != plate0) & bench.plate.isin(mix)]
    print(
        "omit shared plate",
        plate0,
        "remaining mean ratio",
        fnum(contrast(zz, ["Acidovorax"], show=False)[0][0]),
    )
print("Outside five highest-mean plates (outcome-selected sensitivity)")
contrast(bench.loc[~bench.plate.isin(aa.nlargest(5, "avg").index)], ["Acidovorax"])
print("Species columns in S6 order", *spid)
contrast(sptc, spid)
strat(sptc, spid, exact=True)
print("S6 ten adjusted ORs. Last value for A. hydrogenalis")
s6_or = [5.25, 4.85, 3.38, 2.61, 2.58, 2.5, 2.5, 2.48, 2.31, 0.67]
print(
    "above 1",
    sum(t > 1 for t in s6_or),
    "below 1",
    sum(t < 1 for t in s6_or),
    "reported CI",
    0.49,
    0.89,
    "FDR",
    0.03453578,
)

print(
    "FIG. 4D. Positive = a returned TP53 record in this profile among patients on its sequenced list. No record does not certify wild-type."
)
print("Order", *gg)


def panel(name, how="mean"):
    samp = {z[:12] for z in j(pp / (name + "-samples.json"))["sampleIds"]}
    calls = j(pp / (name + "-tp53.json"))
    elig = bench[(bench.project == (name != "luad")) & bench.person.isin(samp)]
    assert elig.groupby("person").plate.nunique().max() == 1
    dat = elig.groupby("person").agg({**{col: how for col in gg}, "plate": "first"})
    dat["mut"] = dat.index.isin({q["patientId"] for q in calls})
    print(
        name,
        how,
        "sequenced",
        len(samp),
        "TP53 people",
        len({q["patientId"] for q in calls}),
        "joined",
        len(dat),
    )
    return dat, calls


def classcheck(dat, calls):
    types = sorted({r["mutationType"] for r in calls})
    flags = np.array(
        [
            dat.index.isin({r["patientId"] for r in calls if r["mutationType"] == u})
            for u in types
        ]
    )
    print("classes", *types)
    rules = []
    hits = []
    allfive = 0
    for mask in range(1, 2 ** len(types)):
        ii = [i for i in range(len(types)) if mask >> i & 1]
        chosen = flags[ii].any(0)
        if not 0 < sum(chosen) < len(chosen):
            continue
        r, pv = contrast(dat.assign(mut=chosen), gg, "mut", False)
        m = int(sum((bh(pv) < 0.01) & (r > 1)))
        allfive += int(m == 5)
        if sum(chosen) == 118:
            rules.append(mask)
            hits.append(m)
    print(
        len(hits),
        "of",
        2 ** len(types) - 1,
        "nonempty class rules give 118",
        "number positive with BH q < .01 among those",
        dict(collections.Counter(hits)),
        "all five regardless of size",
        allfive,
    )


def aggregate_bound(dat):
    # For exactly k promotions to mutation-positive among the 29 non-calls,
    # the minimum possible sum in a 59-person WT group is obtained by keeping
    # its 29-k lowest values plus the lowest 30+k from the 148 called.
    z = dat.Klebsiella.to_numpy()
    lab = dat.mut.to_numpy()
    u = np.sort(z[~lab])
    v0 = np.sort(z[lab])
    out = []
    for k0 in range(len(u) + 1):
        s0 = sum(u[: len(u) - k0]) + sum(v0[: 59 - len(u) + k0])
        out.append((z.sum() - s0) * 59 / (s0 * 118))
    print(
        "best possible Klebsiella ratio for a 118-person subset of TP53 calls",
        fnum(out[0]),
        "log2",
        fnum(math.log2(out[0])),
        "promotions required even to reach 8x",
        next((k for k, x in enumerate(out) if x >= 8), None),
        "unrestricted max",
        fnum(max(out)),
    )


dat0 = None
for name in ["lusc", "legacy", "pan", "luad"]:
    dat, calls = panel(name)
    contrast(dat, gg, "mut")
    strat(dat, gg, "mut")
    if name in ["lusc", "legacy"]:
        classcheck(dat, calls)
        aggregate_bound(dat)
    if name == "lusc":
        dat0 = dat
        for how in ["first", "last"]:
            dd, cs = panel(name, how)
            contrast(dd, gg, "mut")
            aggregate_bound(dd)
    if name == "luad":
        all0 = pd.concat([dat0.assign(project=True), dat.assign(project=False)])
        print("Pooled historical profiles. Different histologies and TP53 call rates")
        contrast(all0, gg, "mut")
        strat(all0, gg, "mut")
        print("Same rows. Rank contrast stratified by histology alone")
        strat(all0.assign(plate=all0.project.astype(int)), gg, "mut")
        print(
            "SCC fractions among TP53 call / no call",
            nums(all0.groupby("mut").project.mean().reindex([True, False]).to_numpy()),
        )
        mixmeans = all0.groupby("project")[gg].mean()
        design = pd.crosstab(all0.mut, all0.project, normalize="index")
        expect = design @ mixmeans
        print(
            "Ratios from histology means alone holding histology-specific means constant by TP53 label",
            nums((expect.loc[True] / expect.loc[False]).values),
        )

print("Data availability. Text vs link")
for project in ["320838", "320383"]:
    t = doc(pp / ("p" + project + ".xml"))
    print(project, t.select_one("TITLE").get_text(strip=True))
ena = pd.read_csv(pp / "runs.tsv", sep="\t")
sra = pd.read_csv(pp / "p320383runs.csv")
print(
    "ENA runs, distinct sample accessions and models",
    len(ena),
    ena.sample_accession.nunique(),
    ena.instrument_model.value_counts().to_dict(),
)
print(
    "SRA runs, matching set, models",
    len(sra),
    set(sra.Run) == set(ena.run_accession),
    sra.Model.value_counts().to_dict(),
)
print(
    "Microscopy supplement. Check full stream for red highlights. This is a display check only."
)
f = cv2.VideoCapture(str(pp / "13059_2018_1501_MOESM2_ESM.mp4"))
print(
    "width height rate",
    nums(
        f.get(k)
        for k in [cv2.CAP_PROP_FRAME_WIDTH, cv2.CAP_PROP_FRAME_HEIGHT, cv2.CAP_PROP_FPS]
    ),
)
nred = []
while True:
    ok, frame = f.read()
    if not ok:
        break
    blue, green, red = cv2.split(frame)
    nred.append(int(np.count_nonzero((red > 150) & (blue < 100) & (green < 100))))
f.release()
print(
    "decoded frames, frames with red pixels, range of pixel count",
    len(nred),
    sum(i > 0 for i in nred),
    min(nred),
    max(nred),
)
