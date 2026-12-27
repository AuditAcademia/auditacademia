"""Singh et al., eBioMedicine 2026. Aggregate checks of public records only."""

from pathlib import Path
import sys
import re
import openpyxl as xl
import pymupdf as fitz
from statsmodels.stats.anova import anova_lm
from statsmodels.duration.survfunc import survdiff
from statsmodels.duration.hazard_regression import PHReg
import scipy.stats as st
import statsmodels.formula.api as smf

p, sign, li = map(Path, sys.argv[1:])
doc = fitz.open(p / "article.pdf")
supp = fitz.open(p / "mmc1.pdf")
b = xl.load_workbook(p / "mmc2.xlsx", read_only=True, data_only=True)
assert len(doc) == 20 and len(supp) == 10
print("Paper and supplement pages", len(doc), len(supp))
import numpy as np, pandas as pd


def readsheet(w):
    a = list(w.values)
    return pd.DataFrame(a[3:], columns=a[2]).dropna(how="all").dropna(axis=1, how="all")


crc, gas, va = map(readsheet, b)

crc.columns = "id x count y wc type msi cimp cms cin".split()
gas.columns = "id msi x count".split()
va.columns = "id msi obs fn bf gal".split()
for a in [crc, gas, va]:
    for col1 in a:
        if col1 in "x count y wc obs fn bf gal".split():
            a[col1] = pd.to_numeric(a[col1], errors="coerce")

assert all(a.id.is_unique for a in [crc, gas, va])
print("Supplementary tables", len(crc), len(gas), len(va))

import pandas as pd

cdr_path = p / "TCGA-CDR-SupplementalTableS1.xlsx"
cd = pd.read_excel(
    cdr_path, sheet_name="TCGA-CDR", na_values=["[Not Available]", "[Not Applicable]"]
)
cd = cd[cd.type.isin(["COAD", "READ"])]

clin = p / "clinical_PANCAN_patient_with_followup.tsv"
cp = pd.read_csv(clin, sep="\t", encoding="cp1252", low_memory=False)
cp = cp[cp["acronym"].isin(["COAD", "READ"])].set_index("bcr_patient_barcode")

c = (
    crc.dropna(subset=["x"])
    .set_index("id")
    .join(cd.set_index("bcr_patient_barcode"), rsuffix="_cd")
)
assert c.index.is_unique and len(c) == 595


c = c.join(cp, rsuffix="_cp")
c["ajcc"] = c.pathologic_stage.str.extract("Stage (IV|III|II|I)")[0].map(
    {"I": 1, "II": 2, "III": 3, "IV": 4}
)
c["adv"] = (c.ajcc > 2).astype(float).where(c.ajcc.notna())

c["site"] = c.index.str.split("-").str[1]
c["inst"] = (c.msi == "MSI-H").astype(int)
c["muc"] = c.histological_type_cp.map(
    {
        "Colon Mucinous Adenocarcinoma": 1,
        "Rectal Mucinous Adenocarcinoma": 1,
        "Colon Adenocarcinoma": 0,
        "Rectal Adenocarcinoma": 0,
    }
)
c["loc"] = c.anatomic_neoplasm_subdivision.map(
    dict.fromkeys(["Cecum", "Ascending Colon", "Transverse Colon"], "Right")
    | dict.fromkeys(
        [
            "Descending Colon",
            "Hepatic Flexure",
            "Splenic Flexure",
            "Sigmoid Colon",
            "Rectosigmoid Junction",
        ],
        "Left",
    )
    | {"Rectum": "Rectum"}
)
c["node"] = c.pathologic_N.str[:2].map({"N1": 1, "N2": 1, "N0": 0})
c["lym"] = c.lymphatic_invasion.map({"YES": 1, "NO": 0})
c["dage"] = pd.to_numeric(c.age_at_initial_pathologic_diagnosis_cp, errors="coerce")
ct = c[c.msi != "NA"].replace(
    {"cimp": {"NA": np.nan}, "cms": {"NA": np.nan}, "cin": {"NA": np.nan}}
)


# The first time gap can also be checked directly in the sheet, before parsing missing dates.
def cdr_gap(path, code):
    book = xl.load_workbook(path, read_only=True, data_only=True)
    for row in book["TCGA-CDR"].rows:
        if row[1].value == code:
            return row[31].value, row[32].value, row[32].data_type
    raise AssertionError("missing case")


threshold = c.x.median()
high = c[c.x > threshold].sort_index()
gap = np.flatnonzero(high["PFI.time"].isna())
assert gap.tolist() == [49]
print("Pooled WES median, size above", f"{threshold:.8f}", len(high))
print(
    "PFI gaps in high group, one-based barcode order",
    gap + 1,
    "event, time, time cell type",
    cdr_gap(cdr_path, high.index[gap[0]]),
)
for y in ["PFI", "OS"]:
    print(
        y,
        "status, events, time, time=0, events at zero",
        c[y].count(),
        int(c[y].sum()),
        c[y + ".time"].count(),
        sum(c[y + ".time"] == 0),
        int(c.loc[c[y + ".time"] == 0, y].sum()),
    )

# Each path is followed by small marks. There is one mark per distinct observed time, including event times.
# Axes have ticks every 50 months. Recover time from horizontal position, survival from bottom edge.

dr = doc[9].get_drawings()


def coords(ix):
    axis = next(
        t
        for t in dr[:ix][::-1]
        if 98 < t["rect"].width < 101
        and t["items"][0][0] == "re"
        and len(t["items"]) > 3
    )
    a = axis["items"]
    x0 = (a[1][1].x0 + a[1][1].x1) / 2
    s = ((a[2][1].x0 + a[2][1].x1) / 2 - x0) / 50 * 12 / 365.25
    return x0, s


def ticks(ix):
    x0, s = coords(ix)
    pts = []
    for t in dr[ix + 1 :]:
        if t["fill"] != dr[ix]["fill"] or t["rect"].width > 1:
            break
        r = t["rect"]
        pts.append(((r.x0 + r.x1) / 2 - x0) / s)
    return np.array(pts)


def kmxy(y, arm, ix):
    axis = next(
        t
        for t in dr[:ix][::-1]
        if 66 < t["rect"].height < 67
        and t["items"][0][0] == "re"
        and len(t["items"]) == 4
    )
    a = axis["items"]
    y0 = (a[1][1].y0 + a[1][1].y1) / 2
    y1 = (a[3][1].y0 + a[3][1].y1) / 2
    t = arm[y + ".time"].to_numpy()
    e = arm[y].to_numpy()
    days, tot = np.unique(t, return_counts=True)
    risk = len(t) - np.cumsum(tot) + tot
    events = np.bincount(np.searchsorted(days, t[e == 1]), minlength=len(days))
    sf = np.cumprod(1 - events / risk)
    yy = []
    for q in dr[ix + 1 :]:
        if q["fill"] != dr[ix]["fill"] or q["rect"].width > 1:
            break
        yy.append((y0 - q["rect"].y1) / (y0 - y1))
    return days, sf, np.array(yy), ticks(ix)


def survrow(label, a, f, h):
    t = a[f + ".time"]
    e = a[f]
    binary = h.astype(int)
    lr = survdiff(t, e, binary)[1]
    fit = PHReg(t, binary, status=e, ties="efron").fit()
    hr = np.exp(fit.params[0])
    lo, up = np.exp(fit.conf_int()[0])
    print(
        label,
        f,
        len(a),
        sum(h),
        int(sum(e)),
        int(sum(e[h])),
        f"{lr:.9f} {hr:.6f} [{lo:.5f},{up:.5f}]",
    )
    return lr, hr


print(
    "Figure 3 marks: path, N, events, unique days, marks, max day error, max survival error"
)
marks = 0
panels = [
    (17, 66, "PFI", "all"),
    (303, 533, "OS", "all"),
    (776, 957, "PFI", "MSS"),
    (1163, 1345, "OS", "MSS"),
    (1556, 1610, "PFI", "MSI-H"),
    (1649, 1702, "OS", "MSI-H"),
]
for hi, lo, f, ms in panels:
    a = c[(c[f + ".time"] > 0) & ((c.msi == ms) | (ms == "all"))].sort_index()
    for ix, flag in [(hi, a.x > threshold), (lo, a.x <= threshold)]:
        arm = a.loc[flag]
        if ix == 17:
            print(
                "All high before the gap restriction",
                len(arm),
                "events",
                int(arm.PFI.sum()),
                "distinct days",
                arm["PFI.time"].nunique(),
                "maximum",
                int(arm["PFI.time"].max()),
            )
            # Diagnostic reconstruction. The first missing time was observed before fitting this prefix.
            n0 = int(gap[0])
            runs = []
            for start in range(len(arm) + 1 - n0):
                dd, ss, yhat, observed = kmxy(f, arm.iloc[start : start + n0], ix)
                if (
                    len(dd) == len(observed)
                    and abs(dd - observed).max() < 3.3
                    and abs(ss - yhat).max() < 0.0009
                ):
                    runs.append(start + 1)
            print(
                "Windows checked and starts matching both axes", len(arm) + 1 - n0, runs
            )
            assert runs == [1]
            arm = high.iloc[:n0]
            print(
                "High prefix maximum",
                int(arm["PFI.time"].max()),
                "days. Later positive times beyond that day",
                sum(a.loc[flag, "PFI.time"] > arm["PFI.time"].max()),
            )
        days, sf, yy, ts = kmxy(f, arm, ix)
        assert len(days) == len(ts)
        dx = abs(days - ts).max()
        dy = abs(sf - yy).max()
        print(ix, len(arm), int(arm[f].sum()), len(days), len(ts), f"{dx:.4f} {dy:.6f}")
        assert dx < 3.3 and dy < 0.0009
        marks += len(ts)
print("Time and height pairs", marks)
print(
    "Label, endpoint, N, high N, events, high events, log-rank P, Cox HR and 95% Wald limits"
)
for hi, lo, f, ms in panels:
    a = c[(c[f + ".time"] > 0) & ((c.msi == ms) | (ms == "all"))].sort_index()
    h = a.x > threshold
    if hi == 17:
        for n in [48, 49, 50]:
            aa = a.loc[~h | (h.cumsum() <= n)]
            lr, hr = survrow("high prefix " + str(n), aa, f, aa.x > threshold)
            if n == 49:
                assert (round(lr, 2), round(hr, 2)) == (0.77, 0.92)
    survrow(ms + " positive times", a, f, h)
    if ms == "MSI-H":
        allh = c[c.msi == ms]
        survrow(
            "MSI-H median " + str(round(allh.x.median(), 4)),
            a,
            f,
            a.x > allh.x.median(),
        )
        survrow("MSI-H pooled median incl day zero", allh, f, allh.x > threshold)
    if hi == 17:
        aa = c[c["PFI.time"].notna()]
        survrow("all incl day zero", aa, f, aa.x > threshold)
        survrow("all positive, equality placed high", a, f, a.x >= threshold)


def risks(d, f):
    q = d.copy()
    q["logload"] = np.log10(q.x + 0.1)
    q["rankload"] = q.x.rank(pct=True)
    q["high"] = (q.x > c.x.median()).astype(float)
    q["unstable"] = (q.msi == "MSI-H").astype(float)
    q["interaction"] = q.high * q.unstable
    q = q[(q[f + ".time"] > 0) & q.msi.isin(["MSS", "MSI-H"])]
    q["lym"] = q.lymphatic_invasion.map({"YES": 1, "NO": 0})

    def fm(a, pars):
        a = a.dropna(subset=pars)
        fit = PHReg(
            a[f + ".time"], a[pars].astype(float), status=a[f], ties="efron"
        ).fit()
        lo, hi = np.exp(fit.conf_int()[0])
        return [
            len(a),
            int(a[f].sum()),
            *np.round([np.exp(fit.params[0]), lo, hi, fit.pvalues[0]], 6).tolist(),
        ]

    print(
        "Cox sensitivities",
        f,
        "N, events, first HR, 95% limits and P. adv is III/IV vs I/II. ajcc is ordinal.",
    )
    for z in [[], ["adv"], ["ajcc"], ["adv", "lym"]]:
        qh = q[q.unstable == 1]
        print("interaction", z, fm(q, ["interaction", "high", "unstable"] + z))
        for p1 in ["high", "logload", "rankload"]:
            print(p1, fm(qh, [p1] + z))


risks(c, "OS")
risks(c, "PFI")


def print_rank(label, groups):
    vals = [a.dropna().to_numpy() for a in groups]
    method = st.mannwhitneyu if len(vals) == 2 else st.kruskal
    result = method(*vals)
    print(
        label,
        "N",
        list(map(len, vals)),
        "medians",
        np.round([np.median(x) for x in vals], 5),
        "P",
        f"{result.pvalue:.8g}",
    )
    return result.pvalue


def spearman(label, x, y):
    ok = x.notna() & y.notna()
    rho, pval = st.spearmanr(x[ok], y[ok])
    print(label, int(sum(ok)), f"rho {rho:.7f} P", f"{pval:.7g}" if pval else "<1e-300")
    return rho, pval


print(
    "Figure S2A",
    "WES, WGS, both, WES zeros",
    crc.x.count(),
    crc.y.count(),
    crc.dropna(subset=["x", "y"]).shape[0],
    sum(crc.x == 0),
)
rho, pval = spearman("WES vs WGS", crc.x, crc.y)
assert round(rho, 2) == 0.81 and float(f"{pval:.2g}") == 2.3e-36
print("Figure 2 exploratory reconstructions")
c["onset"] = np.where(c.dage < 50, "early", np.where(c.dage > 60, "late", "NA"))
c["race3"] = c.race_cp.where(
    c.race_cp.isin(["WHITE", "BLACK OR AFRICAN AMERICAN", "ASIAN"])
)
bmi = (
    pd.to_numeric(c.weight, errors="coerce")
    / (pd.to_numeric(c.height, errors="coerce") / 100) ** 2
)
c["bmi_bins"] = pd.cut(bmi, [0, 25, 30, 35, 40, np.inf], right=False)
print(
    "Age quartiles",
    c.dage.quantile([0.25, 0.5, 0.75]).values,
    "BMI N mean SD",
    bmi.count(),
    round(bmi.mean(), 2),
    round(bmi.std(), 2),
)
print(
    "BMI>100 count",
    sum(bmi > 100),
    "maximum",
    round(bmi.max(), 2),
    "mean, SD excluding >100",
    round(bmi[bmi < 100].mean(), 3),
    round(bmi[bmi < 100].std(), 3),
)
for name in "gender_cp race3 onset bmi_bins ajcc node perineural_invasion_present venous_invasion lym muc loc msi cin cimp cms".split():
    groups = [
        a.x
        for val, a in c.groupby(name, observed=True)
        if (name == "bmi_bins" or not str(val).startswith("[")) and val != "NA"
    ]
    if len(groups) > 1:
        print_rank(name, groups)
ct = ct.copy()
ct["cimph"] = ct.cimp.eq("CIMP-H").astype(float).where(ct.cimp.notna())
for form in ["C(cms)+cimph", "C(cms)+C(cimp)", "C(site)", "muc+node+lym+C(loc)"]:
    for off in [0, 0.001, 0.01, 0.1, 1]:
        z = ct.assign(log=np.log10((ct.x + off).where(ct.x + off > 0)))
        fit = smf.ols("log~inst+" + form, z).fit()
        print(
            "MSI term",
            form,
            off,
            int(fit.nobs),
            f"{fit.params.inst:.5f} {fit.pvalues.inst:.6g}",
        )
        if off in [0.01, 0.1] and "cms" in form:
            print(
                "reference contrasts",
                fit.params.round(6).to_numpy(),
                fit.pvalues.round(6).to_numpy(),
            )
            tests = anova_lm(fit, typ=2)["PR(>F)"].dropna()
            print(
                "BH over three joint terms", st.false_discovery_control(tests).round(6)
            )
            if form == "C(cms)+cimph":
                alt = smf.ols("log~inst+cimph", z.dropna(subset=["cms"])).fit()
                print("CMS partial F, P, df", np.round(fit.compare_f_test(alt), 7))
                ci = fit.get_robustcov_results(cov_type="HC3")
                print(
                    "HC3 joint CMS P",
                    round(float(ci.f_test(np.eye(len(fit.params))[1:4]).pvalue), 6),
                )
            print(
                "joint term tests",
                [
                    (name, round(v, 6))
                    for name, v in anova_lm(fit, typ=2)["PR(>F)"].dropna().items()
                ],
            )
print("gastric zeros", gas.x.eq(0).sum())
for what, q in [("gastric", gas), ("gastric positives", gas[gas.x > 0])]:
    print_rank(what, [q.x[q.msi == x] for x in ["MSI", "MSS"]])
print(
    "gastric detection Fisher",
    f"{st.fisher_exact(pd.crosstab(gas.msi, gas.x > 0)).pvalue:.6g}",
)
print("Table S3 tumour rows only. No normal arm for the three-way post hoc tests.")
for measure in ["obs", "fn", "bf", "gal"]:
    print_rank(measure, [va.loc[va.msi == x, measure] for x in ["MSI", "MSS"]])
for a1, a2 in [("obs", "fn"), ("obs", "bf"), ("obs", "gal"), ("gal", "fn")]:
    spearman(a1 + " vs " + a2, va[a1], va[a2])
va = va.assign(
    norm=(va.gal - va.gal.min()) / (va.gal.max() - va.gal.min()),
    inst=(va.msi == "MSI").astype(int),
)
for val in ["obs", "np.log10(obs)", "np.log10(obs+.1)", "np.log10(obs+1)"]:
    fit = smf.ols(val + "~inst+norm", va).fit()
    print(
        "Figure 8D sensitivity",
        val,
        "MSI and glycan P",
        fit.pvalues.values[1:].round(8),
    )

# Figure 4. Convert the vector centers using axes in PDF points. Use a vertical envelope as a sensitivity.


def plot(page):
    pts = []
    for t in page.get_drawings():
        r = t["rect"]
        if (
            len(t["items"]) != 4
            or abs(r.width - r.height) > 0.02
            or not 2 < r.width < 3
        ):
            continue
        x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        group = (x > 181) + (x > 335) + 3 * (y > 500)
        mid = [113.4604, 257.6834, 407.4424, 113.5924, 257.2204, 407.2954][group]
        dx = [54.773, 54.74, 54.773, 54.782, 54.85, 54.777][group]
        scale = [1, 1, 1, 0.3, 0.06, 0.2][group]
        top = [4, 4, 4, 6, 2.5, 2][group]
        base = 462.699 if group < 3 else 608.264
        col = t["fill"]
        pts.append(
            (
                chr(65 + group),
                (x - mid) / dx * scale,
                (base - y) / 72.968 * top,
                "red"
                if col[0] > col[2]
                else "blue"
                if col[2] > col[0] + 0.2
                else "grey",
                x,
                y,
            )
        )
    return pd.DataFrame(pts, columns="panel effect height color x y".split())


pts = plot(doc[10])
pts["p"] = 10 ** (-pts.height.clip(lower=0))
pts["q"] = pts.groupby("panel").p.transform(
    lambda a: st.false_discovery_control(a.clip(upper=1))
)


def pp(r, n):
    return 2 * st.t.sf(abs(r) * np.sqrt((n - 2) / (1 - r * r)), n - 2)


from scipy.optimize import brentq

for label, t in pts.groupby("panel"):
    top = [4, 4, 4, 6, 2.5, 2]["ABCDEF".index(label)]
    deltay = 0.1 * top / 72.968
    qlo, qhi = [
        st.false_discovery_control(10 ** (-(t.height + e).clip(lower=0)))
        for e in [deltay, -deltay]
    ]
    print(
        "Fig4",
        label,
        len(t),
        "colored",
        sum(t.color != "grey"),
        "nominal",
        sum(t.p < 0.05),
        "BH",
        sum(t.q < 0.05),
        "range at +/-0.1pt",
        int(sum(qhi < 0.05)),
        int(sum(qlo < 0.05)),
        "min q",
        round(t.q.min(), 7),
    )
    assert (t.color.ne("grey") == (t.p < 0.05)).all()
    if label in "DF":
        n, span = (457, 0.3) if label == "D" else (391, 0.2)
        dx = 0.1 * span / 54.75
        print(
            "Signature diagnostic. Caption N, effect, plotted P, P at caption N, compatible N under two-sided t approximation, +/- 0.1 pt."
        )
        for _, r in t[t.p < 0.05].sort_values("p").iterrows():
            f = lambda a, h: brentq(lambda n: pp(a, n) - 10 ** (-h), 2.001, 10000)
            low = f(abs(r.effect) + dx, r.height - deltay)
            high_n = f(abs(r.effect) - dx, r.height + deltay)
            print(
                n,
                f"{r.effect:.5f} {r.p:.7g} {pp(r.effect, n):.7g} {low:.1f} {high_n:.1f}",
            )
print("Simultaneous BH across 286 gene marks, then across 63 signature marks")
for cat in ["ABC", "DEF"]:
    sub = pts[pts.panel.isin(list(cat))]
    print(cat, int(sum(st.false_discovery_control(sub.p) < 0.05)))
print(
    "Figure 4 path-level data by panel and nominal P. x, -log10 P, estimated P, BH within panel"
)
for _, pt in pts.sort_values(["panel", "p"]).iterrows():
    print(pt.panel, pt.color, f"{pt.effect:.5f} {pt.height:.5f} {pt.p:.7g} {pt.q:.7g}")

# Independent variant and carrier table. The broad definition intentionally includes silent and noncoding rows.

import gzip


def cases(mc3, ids):
    with gzip.open(mc3, "rb") as f:
        fields = f.readline().rstrip().decode("ascii").split("\t")
        use = [
            "Hugo_Symbol",
            "Variant_Classification",
            "Variant_Type",
            "Tumor_Sample_Barcode",
            "Mutation_Status",
            "FILTER",
        ]
        cols = [fields.index(n) for n in use]
        wanted = {x.encode() for x in ids}
        for row in f:
            part = row.split(b"\t", 16)
            if part[15][:12] in wanted:
                fields = row.rstrip(b"\n").split(b"\t")
                yield tuple(fields[i].decode("ascii") for i in cols)


import zipfile


def geneset(p):
    with zipfile.ZipFile(p / "IntOGen-Drivers-20240920.zip") as z1:
        f = next(f for f in z1.namelist() if f.endswith("/Compendium_Cancer_Genes.tsv"))
        tab = pd.read_csv(z1.open(f), sep="\t")
    return sorted(
        set(tab.loc[tab.CANCER_TYPE.isin(["COAD", "COADREAD", "READ"]), "SYMBOL"])
    )


genes = geneset(p)

v = pd.DataFrame(
    list(cases(p / "mc3.v0.2.8.PUBLIC.maf.gz", crc.id)),
    columns="gene effect variant barcode status filter".split(),
)
v["id"] = v.barcode.str[:12]
v["protein"] = v.effect.str.match(
    "Missense|Nonsense|Frame|Splice|In_Frame|Nonstop|Translation"
)
assert set(v.id) <= set(c.index)
m = c.loc[c.index.isin(v.id)].copy()
print(
    "MC3 rows, barcodes, people, MSI known, MSS",
    len(v),
    v.barcode.nunique(),
    len(m),
    sum(m.msi != "NA"),
    sum(m.msi == "MSS"),
)
assert (len(m), sum(m.msi != "NA"), sum(m.msi == "MSS")) == (554, 518, 446)
m["wga"] = m.index.isin(v.id[v["filter"].str.contains("wga")]).astype(int)
print("People with a WGA-related flag on any row, other people. Descriptive only.")
print_rank("MC3 flag comparison", [m.loc[m.wga == k, "x"] for k in (1, 0)])
for g in ["MSS", "MSI-H"]:
    print_rank(g, [m.loc[(m.wga == k) & (m.msi == g), "x"] for k in (1, 0)])

import scipy.sparse as sparse


def gene_matrix(m, v):
    ix, allgenes = pd.factorize(v.gene, sort=True)
    jx = m.index.get_indexer(v.id)
    assert min(jx) >= 0
    mat = sparse.csr_matrix((np.ones(len(v)), (ix, jx)), shape=(len(allgenes), len(m)))
    mat.data[:] = 1
    return mat, allgenes


def diffs(m, v, offset=0.1):
    mat, idx = gene_matrix(m, v)
    y = np.log10(m.x.to_numpy() + offset)
    with np.errstate(divide="ignore", invalid="ignore"):

        def welch(mask):
            yy = y[mask]
            k = mat[:, mask]
            n1, s1, t1 = (k @ np.column_stack([np.ones_like(yy), yy, yy**2])).T
            n0 = len(yy) - n1
            s0 = yy.sum() - s1
            t0 = (yy**2).sum() - t1
            delta = s1 / n1 - s0 / n0
            v1 = (t1 - s1**2 / n1) / n1 / (n1 - 1)
            v0 = (t0 - s0**2 / n0) / n0 / (n0 - 1)
            df = (v1 + v0) ** 2 / (v1**2 / (n1 - 1) + v0**2 / (n0 - 1))
            return n1, delta, st.t.sf(abs(delta) / np.sqrt(v1 + v0), df) * 2

        def coeff(mask):
            yy = y[mask]
            k = mat[:, mask]
            z = (m.msi.to_numpy()[mask] == "MSI-H").astype(float)
            w = np.column_stack([np.ones_like(yy), z])
            wi = np.linalg.inv(w.T @ w)
            yr = yy - w @ wi @ w.T @ yy
            q = k @ w
            xx = q[:, 0] - (q @ wi * q).sum(axis=1)
            xy = k @ yr
            beta = xy / xx
            df = len(yy) - 3
            ss = yr.T @ yr - xy * beta
            t = abs(beta) / np.sqrt(ss / df / xx)
            return q[:, 0], beta, 2 * st.t.sf(t, df)

        a = welch(np.ones(len(y), dtype=bool))
        b = coeff(m.msi.to_numpy() != "NA")
        c = welch(m.msi.to_numpy() == "MSS")
    return pd.DataFrame(
        dict(zip("na ea pa nb eb pb nc ec pc".split(), [*a, *b, *c])), index=idx
    )


from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment


def match3(pts, w, tol=0.1):
    # Minimize the number of missing point matches before minimizing distances, with a separate assignment per panel.
    w = w.reindex(genes)
    errors = []
    for i, lab in enumerate("abc"):
        sub = pts[pts.panel == lab.upper()]
        xy = sub[["effect", "height"]].to_numpy()
        wz = np.column_stack([w["e" + lab], -np.log10(w["p" + lab])])
        scale = np.array([[54.773, 54.74, 54.773][i], 72.968 / 4])
        dist = cdist(np.nan_to_num(wz, nan=100) * scale, xy * scale)
        rows, cols = linear_sum_assignment(
            np.where(dist <= tol, dist, 100 + np.minimum(dist, 10) / 10000)
        )
        hit = np.full(len(w), np.inf)
        hit[rows] = dist[rows, cols]
        errors.append(hit)
    return pd.DataFrame(np.column_stack(errors), index=w.index, columns=["A", "B", "C"])


print(
    "IntOGen 2024 COAD/READ/COADREAD union",
    len(genes),
    "no exact symbol",
    sorted(set(genes) - set(v.gene)),
)
v1 = v.loc[v.gene.isin(genes)]
assert len(genes) == 96
for mode, vv in [("any listed variant", v1), ("protein subset", v1[v1.protein])]:
    for off in [0.001, 0.01, 0.1, 1]:
        w = diffs(m, vv, off)
        e = match3(pts, w)
        print(
            mode,
            off,
            "matches <=0.1 pt A B C",
            e.le(0.1).sum().tolist(),
            "all three",
            int(e.le(0.1).all(axis=1).sum()),
        )
        print(
            "MSS Welch P",
            [
                (s, round(w.loc[s, "pc"], 6))
                for s in ["APC", "TP53", "SOX9", "MTOR", "FAT3"]
            ],
        )
        if off == 0.1 and mode.startswith("any"):
            print("no full match", sorted(e.index[e.max(axis=1) > 0.1]))
            print(
                "Gene, all carriers, all Welch effect P, MSI known carriers, MSI adjusted beta P, MSS carriers, MSS Welch effect P, all marks matched"
            )
            for gene, r in w.sort_index().iterrows():
                print(
                    gene,
                    *[f"{x:.7g}" for x in r.values],
                    bool(e.loc[gene].max() <= 0.1),
                )
            for gene in [
                "APC",
                "TP53",
                "SOX9",
                "LRP1B",
                "PBRM1",
                "SMAD2",
                "BRAF",
                "MTOR",
                "FAT3",
                "KRAS",
            ]:
                sub = v1[v1.gene == gene]
                fl = m.index.isin(sub.id)
                print(
                    "Only outside protein subset",
                    gene,
                    sum(fl & ~m.index.isin(sub.loc[sub.protein, "id"])),
                )
                # Direct check using the library routines rather than the matrix computation
                data = m.assign(log=np.log10(m.x + off), mut=fl.astype(int))
                fit = smf.ols("log~mut+inst", data.loc[data.msi != "NA"]).fit()
                np.testing.assert_allclose(
                    [fit.params.mut, fit.pvalues.mut],
                    w.loc[gene, ["eb", "pb"]],
                    rtol=1e-7,
                )
                q = data.loc[data.msi == "MSS"]
                assert (
                    abs(
                        st.ttest_ind(
                            q.loc[q.mut == 1, "log"],
                            q.loc[q.mut == 0, "log"],
                            equal_var=False,
                        ).pvalue
                        - w.loc[gene, "pc"]
                    )
                    < 1e-8
                )
                adj = smf.ols("log~mut+wga", q).fit()
                adj2 = smf.ols("log~mut+C(site)", q).fit()
                print(
                    gene,
                    "MSS log10 + 0.1 with flag, then source site. Coefficient and nominal P",
                    *[
                        round(x, 6)
                        for x in [
                            adj.params.mut,
                            adj.pvalues.mut,
                            adj2.params.mut,
                            adj2.pvalues.mut,
                        ]
                    ],
                )


def transcripts(p, ids):
    with (p / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv").open(
        "rb"
    ) as f:
        head = f.readline().rstrip().decode("ascii").replace('"', "").split("\t")
        ix = [i for i, n in enumerate(head) if n[:12] in ids and n[13:15] == "01"]
        names = [head[i][:12] for i in ix]
        assert len(names) == len(set(names))
        genes = []
        vals = []
        for row in f:
            fields = row.rstrip(b"\r\n").split(b"\t")
            if len(fields) != len(head):
                raise ValueError("unexpected column count")
            genes.append(fields[0].strip(b'"').decode())
            vals.append(
                np.asarray(
                    [b"nan" if fields[i] in (b"NA", b"") else fields[i] for i in ix],
                    dtype=float,
                )
            )
    return pd.DataFrame(vals, index=genes, columns=names)


def matched(f, identifier, ids):
    v = pd.read_csv(f, sep="\t", low_memory=False)
    v = v[
        v[identifier].str[:12].isin(ids) & v[identifier].str[13:15].eq("01")
    ].set_index(identifier)
    v.index = v.index.str[:12]
    return v


ab = matched(p / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", "sample", crc.id)

rna = transcripts(p, set(c.index))

cn = (
    c[c.msi != "NA"]
    .assign(log=np.log10(c.x + 0.1), ms=(c.msi == "MSI-H").astype(float))
    .join(ab[["purity", "ploidy"]])
)
glist = "IL1B IL24 IL1A IL8 CXCL8 CXCL1 MIF PTGS2 MMP1 MMP10 CD274 CD276 IRF2BP2 CDH5 PECAM1".split()

pr = matched(p / "TCPA_TCGA_RPPA500.zip", "sample_id", cn.index)


def splitrho(t, c):
    rho = []
    for name in ["MSS", "MSI-H"]:
        tmp = t.loc[c.loc[t.index, "msi"] == name]
        rho.append(tmp.corrwith(c.loc[tmp.index, "x"], method="spearman"))
    return pd.DataFrame(rho, index=["MSS", "MSI"]).T


def regress(t, base, adjust):
    # Compute partial associations in batches with the same missingness.
    # Coefficient is the unstandardized change in marker per log10 unit of TBB + .1.
    results = []
    valid = base.dropna(subset=["log"] + adjust)
    a = t.loc[:, valid.index].to_numpy()
    flags = np.isfinite(a)
    for mask in np.unique(flags, axis=0):
        if mask.sum() < 50:
            continue
        take = (flags == mask).all(axis=1)
        d = valid.iloc[mask]
        z = np.column_stack([np.ones(len(d)), d[adjust].values])
        q = np.linalg.qr(z, mode="reduced")[0]
        y = a[take, :][:, mask]
        x = d.log.to_numpy()
        resid = y - (y @ q) @ q.T
        rx = x - q @ (q.T @ x)
        std = resid.std(axis=1)
        good = std > 1e-8
        resid = resid[good, :]
        num = resid @ rx
        beta = num / (rx @ rx)
        rr = num / np.sqrt(np.square(resid).sum(axis=1) * (rx @ rx))
        df = len(d) - z.shape[1] - 1
        pv = 2 * st.t.sf(abs(rr) * np.sqrt(df / (1 - rr**2)), df)
        out = pd.DataFrame(
            dict(n=len(d), coef=beta, partial=rr, p=pv), index=t.index[take][good]
        )
        results.append(out)
    aout = pd.concat(results)
    aout["q"] = st.false_discovery_control(aout.p)
    return aout


def showprofile(mat, cn, markers):
    nbase = cn.loc[mat.columns]
    unadj = regress(mat, nbase, ["ms"])
    adj = regress(mat, nbase, ["ms", "purity"])
    print(
        "Before / after including purity, rows tested and q < .10",
        len(unadj),
        int(sum(unadj.q < 0.1)),
        len(adj),
        int(sum(adj.q < 0.1)),
    )
    final = unadj.join(adj, rsuffix="2", how="inner")
    spearman(
        "Coefficients across rows with and without purity", final.coef, final.coef2
    )
    selected = mat.index[mat.index.str.split("|").str[0].isin(markers)]
    both = splitrho(mat.loc[selected].T, cn)
    print(
        "Name, N, partial r, raw P, BH q, with purity N, partial r, P, BH q, MSS rho, MSI-H rho"
    )
    for nm, t in final.join(both, how="inner").sort_index().iterrows():
        print(
            nm,
            *[
                f"{t[n]:.6g}"
                for n in [
                    "n",
                    "partial",
                    "p",
                    "q",
                    "n2",
                    "partial2",
                    "p2",
                    "q2",
                    "MSS",
                    "MSI",
                ]
            ],
        )
    return unadj


print("Abundance paired with primary tumour measurements")
print("RNA before MSI filter", rna.shape, "known MSI", len(cn))
for tag in ["x", "y"]:
    grid = crc.set_index("id")[[tag]].join(ab[["purity", "ploidy"]])
    for metric in ["purity", "ploidy"]:
        spearman(tag + " " + metric, grid[tag], grid[metric])
assert set(cn.index) <= set(rna.columns)
rn1 = np.log10(1 + rna.loc[:, cn.index])
expr = showprofile(rn1, cn, glist)
print(
    "RPPA", pr.shape, "known MSI, MSS", len(pr), sum(cn.loc[pr.index, "msi"] == "MSS")
)
prmarkers = "MIF B7H3 B7H4 COX2 EIF4G NOTCH1 KAP1 DVL3 BRAF".split()
up = showprofile(pr.T, cn, prmarkers)
rho = splitrho(pr[up.index], cn)
spearman("MSS and MSI-H RPPA associations", rho.MSS, rho.MSI)

for off in [0.01, 0.1, 1]:
    z = cn.assign(log=np.log10(cn.x + off))
    for nm in ["MIF", "B7H3", "B7H4", "EIF4G"]:
        q = z.join(pr[[nm]], how="inner").dropna(subset=[nm])
        fit = smf.ols(nm + "~ms+log", q).fit()
        print("protein", nm, len(q), off, round(fit.pvalues.log, 10))
    for data, label in [(rna, "raw"), (rn1, "log10(x+1)")]:
        f = smf.ols("rna~log+ms", z.assign(rna=data.loc["MIF|4282"])).fit()
        print("MIF RNA", label, off, round(f.pvalues.log, 7))


from bs4 import BeautifulSoup


def clean(s):
    return re.sub(r"\s+", " ", s).strip()


soup = BeautifulSoup((p / "article.xml").read_bytes(), "xml")
body = clean(soup.body.get_text(" ", strip=True))
lab = " ".join(doc[11].get_text().split())
print("Figure 5 labels H3/H4", [(name, name in lab) for name in ["B7-H3", "B7-H4"]])
print(
    "Text names B7-H3 with protein",
    bool(re.search("proteins.{0,190}B7-H3", body, re.I)),
)
for number, doi in [
    (27, "10.1016/j.celrep.2018.03.076"),
    (35, "10.1038/s41568-020-0290-x"),
    (64, "10.3748/wjg.v22.i11.3227"),
]:
    ref = soup.select_one("#bib" + str(number))
    link = ref.select_one('pub-id[pub-id-type="doi"]')
    assert doi == link.get_text(strip=True)
    print(
        "Ref",
        number,
        link.get_text(strip=True),
        len(soup.select('body xref[rid="bib' + str(number) + '"]')),
    )
assert "10.3748/wjg.v22.i11.3227" in str(ref)
earlier = clean(
    BeautifulSoup((li / "liw.html").read_bytes(), "lxml").get_text(" ", strip=True)
)
assert "52/88" in earlier and "0/13" in earlier
print(
    "Ref 64, nodal table: 52/88 vs 0/13, Fisher P",
    st.fisher_exact([[52, 36], [0, 13]]).pvalue,
)
source = clean(
    BeautifulSoup((sign / "article.xml").read_bytes(), "xml").get_text(" ", strip=True)
)
assert "21 mutational signatures" in source
for file in sorted(sign.glob("NIHMS962902-supplement-*.xlsx")):
    book = xl.load_workbook(file, read_only=True)
    print("Ref 27", [(w.title, w.max_row, w.max_column) for w in book])
