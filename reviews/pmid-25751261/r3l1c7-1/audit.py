"""Recount Viljoen et al.'s colorectal comparisons. Aggregate output only."""

from pathlib import Path
import math, sys
from itertools import combinations, product
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import numpy as np
import scipy.stats as st
import pandas as pd
import pymupdf as fitz
from bs4 import BeautifulSoup as BS

p, xia, carino, singh, mccoy, tahara = map(Path, sys.argv[1:])


def article(place):
    return BS((place / "article.xml").read_bytes(), "xml")


def doctables(f):
    with ZipFile(f) as z:
        root = ET.fromstring(z.read("word/document.xml"))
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


def show(x):
    return f"{float(x):.8g}"


def fisher(d):
    return st.fisher_exact(np.asarray(d)).pvalue


def bh(pvals):
    return [round(z, 7) for z in st.false_discovery_control(pvals).tolist()]


docx = sorted(p.glob("pone.0119462.s00?.docx"))
assert len(docx) == 3
print(
    "Supplement table sizes including headers",
    [[len(t) for t in doctables(file)] for file in docx],
)
a, b = doctables(docx[0])
assert len(a) == len(b) == 135
assert [x[0] for x in a[1:]] == [x[0] for x in b[1:]]
s = pd.DataFrame(
    [[x.strip() for x in r1 + r2[1:]] for r1, r2 in zip(a[1:], b[1:])],
    columns="sample spec tumor tissue id age eth rt sex bmi stage loc site msi msi_method mlh mmr infl etbf epec lep ef fb lfb afa pks".split(),
).replace({"NA": np.nan, "": np.nan})
for col in "age bmi etbf epec lep ef fb lfb afa pks".split():
    s[col] = pd.to_numeric(s[col], errors="raise")
s = s.set_index("id")
ff = s[s.spec == "FF"]
fx = s[s.spec != "FF"]


def split(s):
    return s[s.tissue == "T"], s[s.tissue == "N"]


t, n = split(s)
ft, fn = split(ff)
xt, xn = split(fx)

assert s["sample"].is_unique and ft.index.is_unique and set(ft.index) == set(fn.index)
assert (
    len(ft) == len(fn) == 55
    and len(xt) == 18
    and len(xn) == 6
    and not set(ft.index).intersection(set(xt.index))
)
source = article(p)
print(
    "S1 rows",
    len(s),
    "distinct patient codes",
    s.index.nunique(),
    "fresh T,N and archival T,N",
    *[len(w) for w in [ft, fn, xt, xn]],
)
for key in ["age", "bmi", "sex", "rt", "msi", "stage", "site", "infl"]:
    z = ft[key]
    print(
        "Fresh",
        key,
        "known, missing",
        z.count(),
        z.isna().sum(),
        "distribution",
        [show(z.mean()), show(z.std())]
        if key in ["age", "bmi"]
        else z.value_counts().sort_index().to_dict(),
    )
print("Archival status", xt.msi.value_counts().to_dict())
print("Age in recorded groups, count, mean, below 50, above 70, at least 70, missing")
for name, w in [("fresh", ft), ("all", t)]:
    for group, y in w.groupby("eth"):
        print(
            name,
            group,
            y.age.count(),
            show(y.age.mean()),
            (y.age < 50).sum(),
            (y.age > 70).sum(),
            (y.age >= 70).sum(),
            y.age.isna().sum(),
        )
print(
    "Table 4 printed and recovered from numeric entries, >0 positive. Last fraction is both among pairs with either positive."
)
for col, row in zip(
    ["fb", "afa", "pks", "ef", "etbf", "epec"],
    source.find_all("table-wrap")[3].select("tr")[1:7],
    strict=True,
):
    print(
        col,
        "printed",
        " ".join(
            c.get_text(strip=True).split("(")[0].strip()
            for c in row.find_all("td")[-3:]
        ),
    )
    for name, u, v in [("fresh", ft, fn), ("all", t, n)]:
        if col != "fb" and name == "all":
            continue
        dw = pd.concat([u[col], v[col]], axis=1, keys=["T", "N"]).dropna()
        positive = dw.gt(0)
        anypos = positive.any(axis=1)
        print(
            name,
            "T N",
            *(f"{(w[col] > 0).sum()}/{w[col].count()}" for w in (u, v)),
            "both",
            f"{positive.all(axis=1).sum()}/{anypos.sum()}",
            "complete",
            len(dw),
        )
        if col == "fb":
            for log in (False, True):
                d = dw.loc[anypos]
                if log:
                    d = np.log2(d.clip(lower=1))
                delta = d["T"].sub(d["N"]).round(10)
                print(
                    "paired",
                    "log2 with floor at 1" if log else "raw",
                    "up down equal",
                    sum(delta > 0),
                    sum(delta < 0),
                    sum(delta == 0),
                    "signed rank normal P (with then without continuity correction)",
                    *(
                        show(st.wilcoxon(delta, method="approx", correction=cc).pvalue)
                        for cc in [True, False]
                    ),
                    "two-sided sign P",
                    show(st.binomtest(sum(delta > 0), sum(delta != 0)).pvalue),
                )


# The six panels are rasterized in the PDF. One horizontal slot per specimen.
# Only bars above the zero line can be counted. No inferred patient labels.
with fitz.open(p / "article.pdf") as paper:
    pix = fitz.Pixmap(paper, max(paper[9].get_images(), key=lambda x: x[2])[0])
    assert (pix.height, pix.width, pix.n) == (1200, 879, 3)
    image = np.frombuffer(pix.samples, dtype="uint8").reshape(1200, 879, 3).astype(int)
centers = np.linspace(89.6, 874.1, 134)
print(
    "Figure 2, colored heights against sorted S1 readings greater than one (19 pixels per log10 unit)"
)
count = 0
colors = []
for k, col in enumerate("etbf epec ef fb afa pks".split()):
    z = image[k * 196 + 40 : k * 196 + 178]
    for ch, w, label in [(0, t, "T"), (2, n, "N")]:
        grid = (z[:, :, ch] - z[:, :, 2 - ch] > 43).sum(0)
        heights = np.array([max(grid[round(c) - 1 : round(c) + 2]) for c in centers])
        idx = heights > 0
        colors.append(idx)
        pp = np.sort(heights[idx])
        want = 19 * np.log10(np.sort(w.loc[w[col] > 1, col]))
        assert len(pp) == len(want)
        err = max(abs(pp - want))
        print(
            col,
            label,
            len(pp),
            "max pixel gap",
            round(err, 3),
            "ones, zeros, missing",
            sum(w[col] == 1),
            sum(w[col] == 0),
            w[col].isna().sum(),
        )
        count += len(pp)
        assert err < 1.5
print(
    "Visible bars",
    count,
    "positions with both colors across panels",
    np.sum(np.any(colors[::2], axis=0) & np.any(colors[1::2], axis=0)),
)


# Count exact possible 2-by-k tables under the null with fixed margins.
# Two-sided Fisher probability orders tables by their hypergeometric mass.
def ways(x, ns):
    return math.prod(math.comb(int(y), int(z)) for z, y in zip(x, ns))


def ffh(x, ns):
    a = ways(x, ns)
    m = int(sum(x))
    s = sum(
        ww
        for u in product(*(range(int(y) + 1) for y in ns))
        if sum(u) == m and (ww := ways(u, ns)) <= a
    )
    return s / math.comb(int(sum(ns)), m)


def ordered(df):
    return pd.crosstab(df.iloc[:, 0], df.iloc[:, 1]).reindex(
        columns=[False, True], fill_value=0
    )


# Condition on the number of positives within each recorded stratum, then convolve
# the possible numbers of late-stage positives. Use distance from the null mean.
def stratified(frame, strata):
    z = frame.dropna(subset=["late", "hit"] + strata)
    pm = np.array([1.0])
    want = 0
    for _, data in z.groupby(strata):
        k = data.hit.sum()
        late = data.late.astype(int).sum()
        want += k * late / len(data)
        pm = np.convolve(pm, st.hypergeom.pmf(np.arange(late + 1), len(data), k, late))
    actual = int(z.loc[z.late == 1, "hit"].sum())
    return (
        len(z),
        actual,
        show(want),
        show(pm[np.abs(np.arange(len(pm)) - want) >= abs(actual - want) - 1e-9].sum()),
    )


site = ft.site.where(ft.site.isna() | ft.site.eq("Rectum"), "Colon")
late = ft.stage.map({"I": 0, "II": 0, "III": 1, "IV": 1})
for label, w in [("tumor", ft), ("neighbor", fn)]:
    for col in ["etbf", "afa"]:
        grp = ordered(
            pd.DataFrame({"site": site, "hit": w[col].dropna().gt(0)}).dropna()
        )
        print(
            "Site",
            label,
            col,
            "colon, rectum [negative, positive]",
            grp.values.tolist(),
            show(fisher(grp)),
        )
    df = pd.DataFrame(
        {
            "stage": ft.stage,
            "hit": w.etbf.dropna().gt(0),
            "late": late,
            "site": site,
            "rt": ft.rt,
        }
    )
    u = ordered(df[["stage", "hit"]].dropna())
    print(
        label,
        "stage I to IV [negative, positive]",
        u.values.tolist(),
        "exact global P",
        show(ffh(u[True], u.sum(axis=1))),
    )
    raw = []
    for i, j in combinations(u.index, 2):
        prob = fisher(u.loc[[i, j]])
        raw.append(prob)
        print(i, j, show(prob))
    print("BH across these six only", bh(raw))
    for lab, fr in [("all", df), ("without IV", df[df.stage != "IV"])]:
        r = ordered(fr[["late", "hit"]].dropna())
        print("Early vs late", lab, r.values.tolist(), show(fisher(r)))
    for strata in [["site"], ["site", "rt"]]:
        print(
            "Condition on",
            strata,
            "N, hits late observed, expected, exact P",
            *stratified(df, strata),
        )
print("ETBF paired by stage, columns neither, neighbor only, tumor only, both")
stage_frame = pd.DataFrame({"late": late, "t": ft.etbf, "n": fn.etbf}).dropna()
paired = pd.crosstab(
    stage_frame.late,
    stage_frame.t.gt(0).astype(int) * 2 + stage_frame.n.gt(0).astype(int),
).reindex(columns=range(4), fill_value=0)
print(paired.values.tolist(), "discordance directions P", show(fisher(paired[[1, 2]])))


# Reconstruct rank tests, avoiding assignment of values to absent observations.
def ranks(z, key, y="fb"):
    a = z[[key, y]].dropna()
    v = [r[y] for _, r in a.groupby(key)]
    return [len(r) for r in v], show(st.kruskal(*v).pvalue)


def dunn(z):
    d = z.dropna(subset=["stage", "fb"]).copy()
    d["r"] = d.fb.rank()
    vl = d.r.var(ddof=1)
    print("Dunn two-sided normal P for stage III versus I, II, IV")
    for a in ["I", "II", "IV"]:
        x = d.loc[d.stage == "III", "r"]
        y = d.loc[d.stage == a, "r"]
        score = (x.mean() - y.mean()) / math.sqrt(vl * (1 / len(x) + 1 / len(y)))
        print(a, show(2 * st.norm.sf(abs(score))))


def five(arr):
    a = np.sort(arr)
    n = len(a)
    return [
        round(float(v), 3)
        for v in [
            min(a),
            np.median(a[: (n + 1) // 2]),
            np.median(a),
            np.median(a[n // 2 :]),
            max(a),
        ]
    ]


for region, w in [("fresh T", ft), ("all T", t), ("fresh N", fn), ("all N", n)]:
    print("Kruskal-Wallis", region)
    for key in ["infl", "sex"] + (["stage"] if region.endswith("T") else []):
        print(
            key,
            "group sizes, raw P, log with floor P",
            *ranks(w, key),
            ranks(w.assign(fb=w.fb.clip(lower=1)), key)[1],
        )
    if region.endswith("T"):
        dunn(w)
        print("High instability compared with stable or low")
        z = w.dropna(subset=["msi", "fb"]).copy()
        z["high"] = z.msi.eq("MSI-H")
        for h, v in z.groupby("high"):
            print(
                "MSI-H",
                h,
                "N",
                len(v),
                "archival",
                v.spec.eq("FFPE").sum(),
                "positive below listed limit",
                sum((v.fb < v.lfb) & (v.fb > 0)),
                "five log2 values",
                five(np.log2(v.fb.clip(lower=1))),
            )
        for rule, series in [
            ("as listed", z.fb),
            ("floor of 1", z.fb.clip(lower=1)),
            ("set positive below limit to 0", z.fb.mask(z.fb < z.lfb, 0)),
            (
                "replace positive below limit by half limit",
                z.fb.mask((z.fb > 0) & (z.fb < z.lfb), z.lfb / 2),
            ),
            ("omit positive below limit", z.fb.mask((z.fb > 0) & (z.fb < z.lfb))),
        ]:
            print(rule, *ranks(z.assign(score=series), "high", "score"))
        print("Sporadic only", *ranks(z[z.tumor == "Sporadic"], "high"))
        for group, u in z.groupby("high"):
            print(
                "MSI-H",
                group,
                "N above pooled log threshold and denominator",
                int(sum(u.fb > 2 ** np.log2(s.loc[s.fb > 1, "fb"]).quantile(0.75))),
                len(u),
            )
        print(
            "High group Fisher",
            show(
                fisher(
                    pd.crosstab(
                        z.high,
                        z.fb > 2 ** np.log2(s.loc[s.fb > 1, "fb"]).quantile(0.75),
                    )
                )
            ),
        )
    else:
        a = w.loc[(w.age <= 50) & w.eth.isin(["B", "MA"])]
        print("At most 50, B compared with MA", *ranks(a, "eth"))
        print(
            "Sex panel medians log2",
            w.fb.clip(lower=1).map(np.log2).groupby(w.sex).median().round(3).to_dict(),
        )
        print(
            "Inflammation panel medians log2",
            w.fb.clip(lower=1).map(np.log2).groupby(w.infl).median().round(3).to_dict(),
        )
# The paper marks one as zero on the log scale. Show the split it implies and an alternative.
z = ft.dropna(subset=["age", "fb"]).copy()
z["younger"] = z.age < 60
print("Fresh rank test of load between age groups", *ranks(z, "younger"))
print(
    "Fresh continuous age against raw load, Spearman",
    *[show(d) for d in st.spearmanr(z.age, z.fb)],
)
for lower in [1, 0]:
    threshold = np.log2(s.loc[s.fb > lower, "fb"]).quantile(0.75)
    z["cat"] = np.select([z.fb <= lower, z.fb > 2**threshold], [1, 3], 2)
    print(
        "Age by category, pooled log2 quartile among values above",
        lower,
        show(threshold),
    )
    for group, a in z.groupby("cat"):
        print(group, len(a), five(a.age))
    print("Age by three categories", *ranks(z, "cat", "age"))
    for sep in ["<60 versus 60+", "<60 versus >60"]:
        f = z if sep.endswith("+") else z[z.age != 60]
        u = pd.crosstab(f.younger, f.cat.eq(3))
        print(
            sep,
            "older then younger, [other, high]",
            u.values.tolist(),
            "Fisher",
            show(fisher(u)),
        )
for old in [31, 30]:
    options = [
        (i, j)
        for i in range(22)
        for j in range(old + 1)
        if round(100 * i / 21) == 31 and round(100 * j / old) == 11
    ]
    print(
        "Whole numbers yielding 31 and 11 percent with these denominators",
        21,
        old,
        options,
    )


# Use horizontal segments spanning the interior of the boxes, independently
# of their N labels. The published tick marks determine all three scales.
with fitz.open(p / "article.pdf") as paper:
    chart = fitz.Pixmap(paper, max(paper[12].get_images(), key=lambda x: x[2])[0])
    assert (chart.height, chart.width, chart.n) == (1001, 1016, 3)
    y = np.frombuffer(chart.samples, dtype="uint8").reshape(1001, 1016, 3)[:, :, 0]


def boxes(key, lo, hi, top, bottom, zero, step, rows):
    ix = (
        np.flatnonzero((y[top:bottom, lo:hi] < 168).sum(axis=1) > 0.85 * (hi - lo))
        + top
    )
    clusters = np.split(ix, np.flatnonzero(np.diff(ix) > 1) + 1)
    lines = np.array([np.mean(x) for x in clusters])
    q = np.array(five(rows)[1:4][::-1])
    print(
        key,
        len(rows),
        "box pixel lines",
        lines.tolist(),
        "calculated",
        np.round(zero - q * step, 2).tolist(),
        "max error",
        round(max(abs(lines - (zero - q * step))), 2),
    )
    assert len(lines) == 3 and max(abs(lines - (zero - q * step))) < 1.6


print("Figure 5. Quartiles and median, pixel coordinates from top down")
# MSI ticks at rows 84 and 380.5 for 15 and 0
for code, l, r, labels in [
    ("MSI-H", 96, 181, ["MSI-H"]),
    ("stable/low", 202, 287, ["MSS", "MSI-L"]),
]:
    boxes(
        code,
        l,
        r,
        70,
        375,
        380.5,
        296.5 / 15,
        np.log2(t.loc[t.msi.isin(labels), "fb"].dropna().clip(lower=1)),
    )
# 80 and 30 years at 84 and 344.5
cut = 2 ** np.log2(s.loc[s.fb > 1, "fb"]).quantile(0.75)
cat = np.select([z.fb <= 1, z.fb > cut], [1, 3], 2)
for i, (l, r) in enumerate([(791, 846), (863, 920), (933, 990)], 1):
    boxes(
        "age category " + str(i),
        l,
        r,
        70,
        375,
        84 + 80 * 260.5 / 50,
        260.5 / 50,
        z.loc[cat == i, "age"],
    )
# 15 and 0 at 577.5 and 906
for key, label, l, r in [
    ("infl", "N", 96, 181),
    ("infl", "Y", 202, 287),
    ("sex", "F", 446, 531),
    ("sex", "M", 552, 637),
]:
    boxes(
        key + " " + label,
        l,
        r,
        580,
        910,
        906,
        328.5 / 15,
        np.log2(n.loc[n[key] == label, "fb"].dropna().clip(lower=1)),
    )


print("Paired ETBF. All complete pairs, including those lacking a stage")
matched = pd.concat([ft.etbf, fn.etbf], axis=1, keys=["T", "N"]).dropna().gt(0)
print(
    "T rows, adjacent columns negative then positive",
    pd.crosstab(matched["T"], matched["N"]).values.tolist(),
)
t_only = (matched["T"] & ~matched["N"]).sum()
n_only = (~matched["T"] & matched["N"]).sum()
print(
    "Paired discordances and exact P",
    t_only,
    n_only,
    show(st.binomtest(t_only, t_only + n_only).pvalue),
)
print(
    "S1 samples with adjacent ETBF value and tumor from same patient",
    fn.etbf.dropna().index.isin(ft.index).sum(),
)
print("Later citations in the downloaded full texts")
for base in [carino, xia, singh]:
    soup = article(base)
    ref = next(
        r for r in soup.select("ref") if "10.1371/journal.pone.0119462" in str(r)
    )
    pointers = soup.find_all("xref", rid=ref["id"])
    print(soup.select_one("surname").text, ref["id"], len(pointers))
    if base == xia:
        assert "healthy controls" in soup.find_all("fig")[1].get_text(" ", strip=True)
        row = next(
            r
            for r in soup.select("table-wrap")[0].select("tr")
            if "Viljoen" in r.get_text()
        )
        print(
            "Xia Table 1 classification and N",
            [w.get_text(strip=True) for w in row.select("td")][5:8],
        )
    if base == carino:
        assert any(
            "healthy individuals" in t.parent.get_text(" ", strip=True)
            for t in pointers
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


def pool(rows):
    a, na, c, nc = np.asarray(rows, dtype=float).T
    b, d = na - a, nc - c
    ratio = np.log(a * d / (b * c))
    var = 1 / a + 1 / b + 1 / c + 1 / d
    w = 1 / var
    center = math.log(sum(a * d / (na + nc)) / sum(b * c / (na + nc)))
    q = sum(w * (ratio - center) ** 2)
    tau2 = max(0, (q - len(w) + 1) / (sum(w) - sum(w * w) / sum(w)))
    ww = 1 / (var + tau2)
    mean = sum(ww * ratio) / sum(ww)
    h = st.norm.ppf(0.975) / math.sqrt(sum(ww))
    return np.exp([mean, mean - h, mean + h]), q, tau2, ww / sum(ww)


summary, q, tau2, weights = pool(fig2)
print(
    "Xia pooled OR and CI, Q, tau2, Viljoen percent",
    summary.round(5).tolist(),
    round(q, 5),
    round(tau2, 5),
    round(100 * weights[11], 5),
)
print("Omit Viljoen", np.round(pool(fig2[:11] + fig2[12:])[0], 5).tolist())
assert fig2[11] == (
    (ft.etbf > 0).sum(),
    ft.etbf.count(),
    (fn.etbf > 0).sum(),
    fn.etbf.count(),
)
assert summary.round(2).tolist() == [2.54, 1.63, 3.98]
table4 = article(xia).select("table-wrap")[3]
for j, row in enumerate(table4.select("tr")[1:]):
    label, est, interval = [c.get_text(" ", strip=True) for c in row.select("td")[:3]]
    vals = [float(est), *map(float, interval.split("-"))]
    assert pool(fig2[:j] + fig2[j + 1 :])[0].round(2).tolist() == vals
print(
    "Table 4 omission estimates and both interval endpoints verified",
    len(table4.select("tr")) - 1,
)


# The article explicitly reclassifies negative archival readings as NA.
# S1 cannot distinguish true absence from low sample quality.
print("Archival missingness by status")
print(pd.crosstab(xt.msi, xt.fb.isna()).to_dict())
for labels, subset in [
    ("all recorded status", t),
    ("excluding the one archival MSS", t.loc[~((t.spec == "FFPE") & (t.msi == "MSS"))]),
]:
    w = subset[subset.msi.notna()].copy()
    w["high"] = w.msi.eq("MSI-H")
    miss = (w.spec == "FFPE") & w.fb.isna()
    for rule, v in [
        ("released", w.fb),
        ("treat archival NA as zero", w.fb.mask(miss, 0)),
        (
            "assume half the listed limit for missing archive",
            w.fb.where(~miss, w.lfb / 2),
        ),
        ("restrict both sides to positives", w.fb.mask(w.fb == 0)),
        ("restrict both sides to above one", w.fb.mask(w.fb <= 1)),
    ]:
        print(labels, rule, *ranks(w.assign(score=v), "high", "score"))
# Hold the comparator and observed readings fixed. Move the six unreported
# archival high-instability values from below all controls to above all.
w = t[t.msi.notna() & ~((t.spec == "FFPE") & (t.msi == "MSS"))].copy()
w["high"] = w.msi.eq("MSI-H")
m = w.fb.isna().sum()
assert m == 6 and w.high[w.fb.isna()].all()
low = w.fb.fillna(0)
up = w.fb.fillna(w.fb.max() + 1)
for score, name in [(low, "zero"), (up, "above observed")]:
    a0 = score[w.high].to_numpy()
    b0 = score[~w.high].to_numpy()
    dif = a0[:, None] - b0
    print(
        "Probability a high-instability draw ranks higher, ties worth half, missing at",
        name,
        show((np.sum(dif > 0) + np.sum(dif == 0) / 2) / dif.size),
    )
print("Within fresh tissue, excluding observed zero values on both sides")
w = ft.loc[ft.msi.notna() & ft.fb.gt(0)]
print(*ranks(w.assign(high=w.msi.eq("MSI-H")), "high"))

print("Co-occurrence using the same cutoff as the reconstructed age boxes")
for w, key in [(t, "epec"), (n, "pks")]:
    d = w[[key, "fb"]].dropna()
    cross = pd.crosstab(d[key] > 0, d.fb > cut)
    print(
        key,
        "rows absent then present, columns lower then high",
        cross.values.tolist(),
        "Fisher",
        show(fisher(cross)),
    )


def wilson(x, n):
    p = x / n
    z = st.norm.ppf(0.975)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (p + z * z / (2 * n) + np.array([-half, half])) / (1 + z * z / n)


def gap(first, total1, second, total2):
    # Independent groups. Newcombe hybrid score interval, no continuity correction.
    p1 = first / total1
    p2 = second / total2
    d = p1 - p2
    margin = np.sqrt(
        (wilson(first, total1) - p1) ** 2 + (wilson(second, total2)[::-1] - p2) ** 2
    )
    return np.array([d, d - margin[0], d + margin[1]])


for label, x in [
    ("young vs older high", (9, 21, 6, 31)),
    ("late vs early tumor ETBF", (12, 24, 1, 24)),
]:
    print(
        label,
        "difference in proportions, unadjusted 95 percent score interval",
        gap(*x).round(5).tolist(),
    )

print("Origin and methylation in Discussion, FB lower/high, without inferring cause")
print("MSI methods by specimen set", pd.crosstab(t.spec, t.msi_method).to_dict())
print(pd.crosstab(t.tumor, t.msi.fillna("missing")).to_dict())
for title, g, key in [
    ("all classified hereditary vs sporadic", t, "tumor"),
    ("MSI-H only", t[t.msi == "MSI-H"], "tumor"),
    ("MLH1 methylation recorded", t, "mlh"),
]:
    d = g.dropna(subset=[key, "fb"])
    ct = pd.crosstab(d[key], d.fb > cut)
    print(title, ct.index.tolist(), ct.values.tolist(), "Fisher", show(fisher(ct)))
print(
    "Hereditary group, MLH1 methylation",
    t.loc[t.tumor == "HNPCC", "mlh"].fillna("missing").value_counts().to_dict(),
)

print("Nodal citation chain, Viljoen references 5 and 45")
v5 = source.select("ref")[4]
v45 = source.select("ref")[44]
th = article(tahara)
tr6 = th.select("ref")[5]


def pmid(ref):
    return ref.find("pub-id", attrs={"pub-id-type": "pmid"}).get_text(strip=True)


assert pmid(v5) == pmid(tr6) == "22009989"
assert pmid(v45) == "24385213"
print("Viljoen 5 and Tahara 6", pmid(v5), pmid(tr6))
print("Names in first position", v5.find("surname").text, tr6.find("surname").text)
linked = ET.parse(p / "reference1.xml").findall(".//MedlineCitation")
prior = next(e for e in linked if e.findtext("PMID") == pmid(v5))
print("PubMed first author", prior.findtext(".//Author/LastName"))
pp = [i for i in th.select("body p") if "lymph node" in i.get_text().lower()]
print("Tahara main-text paragraphs with lymph node", len(pp))
assert any(item.find("xref", rid="R6") for item in pp)
print(
    "McCoy reference 6 PMIDs",
    pmid(source.select("ref")[5]),
    article(mccoy).find("article-id", attrs={"pub-id-type": "pmid"}).text,
)
