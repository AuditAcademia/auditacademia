"""Independent clinical and statistical audit of Bundgaard-Nielsen et al. (2019).
Read only local public files. Do not interpret arbitrary small signals as infection.
"""

import collections, math, itertools, sys, io
from pathlib import Path
from scipy.optimize import brentq
import numpy as np, pandas as pd, fitz
import scipy.stats as st
from PIL import Image
from bs4 import BeautifulSoup
import openpyxl as xl

q = Path(sys.argv[1])
p1, p2, p3, p4, p5 = [
    q / f"12885_2019_5571_MOESM{i}_ESM.{ext}"
    for i, ext in enumerate(["xlsx", "xlsx", "xlsx", "fa", "txt"], 1)
]
a, b = [xl.load_workbook(f, data_only=True) for f in [p1, p2]]
s = a.worksheets[0]
article = BeautifulSoup((q / "article.xml").read_bytes(), "xml")
tables = [
    [
        [c.get_text(" ", strip=True) for c in r.select("th,td")]
        for r in wrap.select("tr")
    ]
    for wrap in article.select("table-wrap")
]


def red(c):
    return c.fill.fgColor.value


def ok(c):
    return red(c) == red(s["A1"])


def say(*x):
    return " ".join("%.7g" % v for v in x)


assert [red(s[f"A{i}"]) for i in [1, 2, 3]] == ["FF92D050", "FFFF0000", "FFFFFF00"]
M = pd.read_excel(p3, index_col=0, dtype=str)
o = pd.read_csv(p5, sep="\t", index_col=0, keep_default_na=False)
w = o[M.index].T
tot = w.sum(axis=1)
keep = tot.index[(tot > 3123) & (~M.SampleGroup.isin(["Negative", "Positive"]))]
y = w.loc[keep].copy()
ob = y.div(y.sum(axis=1), axis=0)
tax = o.Genus
rel = ob.T.groupby(tax).sum().T


def gil(x):
    return M.loc[x, "SampleGroup"]


tg = gil(keep)

groups = ["Tumor", "Paired normal tissue", "Adenoma", "Diverticula"]
sets = [(0, 1, 21), (0, 31, 43), (1, 1, 18), (2, 1, 17)]
setrows = []
for l, (idx, x, k) in enumerate(sets):
    t = a.worksheets[idx]
    for i in range(9, t.max_row + 1):
        name = t.cell(i, x).value
        if not name:
            continue
        setrows.append(
            dict(
                id=name,
                grp=groups[l],
                row=i,
                age=t.cell(i, 2).value,
                stored=t.cell(i, 3).value,
                stage=t.cell(i, 9).value if idx == 0 else t.cell(i, 5).value,
                loc=t.cell(i, {0: 4, 1: 6, 2: 4}[idx]).value,
                **{u: ok(t.cell(i, k + 4 * j)) for j, u in enumerate(["F", "B"])},
                **{
                    "q" + u: t.cell(i, k + 4 * j).value
                    for j, u in enumerate(["F", "B", "ref"])
                },
                **{
                    v: t.cell(i, k + 9 + j).value if l > 1 else t.cell(i, 52 + j).value
                    for j, v in enumerate(["ad", "ca", "death"])
                },
            )
        )
df = pd.DataFrame(setrows).set_index("id")
df["sel"] = df.index.isin(M.LibID.str[4:])
df["keep"] = df.index.isin(M.loc[keep].LibID.str[4:])
df["both"] = df.F & df.B

df["side"] = np.where(
    df["loc"].isin(
        [
            "Caecum",
            "Ascedens",
            "Ascendens",
            "Transversum",
            "Right colon flexur",
            "Right colon",
        ]
    ),
    "R",
    np.where(
        df["loc"].isin(["Left colon", "Sigmoideum", "Descendens", "Left colon flexur"]),
        "L",
        "?",
    ),
)
AA = rel["g__Acinetobacter"]
rrr = rel.filter(regex=r"^g__Prevotella( |$)").sum(axis=1)
data1 = (
    pd.DataFrame(
        dict(
            sample=M.loc[keep].LibID.str[4:],
            ac=AA * 100,
            p9=rel["g__Prevotella 9"] * 100,
            pr=rrr * 100,
            st=rel["g__Streptococcus"] * 100,
        )
    )
    .set_index("sample")
    .join(df)
)

doc = fitz.open(q / "article.pdf")


def grab(nm):
    p = doc[nm - 1]
    b = p.get_images()[0][0]
    return np.asarray(
        Image.open(io.BytesIO(doc.extract_image(b)["image"])).convert("RGB")
    ).astype(int)


a1, a2, a5 = map(grab, [7, 8, 10])


def spans(arr):
    nz = np.where(arr)[0]
    return [
        (int(q[0]), int(q[-1]))
        for q in np.split(nz, np.where(np.diff(nz) > 1)[0] + 1)
        if len(q)
    ]


def matching():
    assert len(df) == df.index.nunique() == 375
    assert len(set(M.index)) == 44
    assert int(df.sel.sum()) == 40 and df.keep.sum() == 35
    print("Table 2, listed N, sum by sex, sums by age in article and file 1")
    for j, gp in enumerate(groups):
        r = df[df.grp == gp]
        u = tables[1]
        ages = ["<40", "40-49", "50-59", "60-69", "70-79", "80-89", ">90"]
        counts = [int(u[i][1 + 2 * j]) for i in range(5, 12)]
        assert counts == [int(sum(r.age == age)) for age in ages]
        print(
            gp,
            u[1][1 + 2 * j],
            sum(int(u[i][1 + 2 * j]) for i in (13, 14)),
            sum(counts),
            len(r),
        )
        print(
            " Side R L other", *[int(sum(r.side == side)) for side in ["R", "L", "?"]]
        )
        print(
            " Years stored range / median / over ten",
            r.stored.min(),
            r.stored.max(),
            r.stored.median(),
            sum(r.stored > 10),
        )
        if j >= 2:
            print(" Pathology field", sorted(collections.Counter(r.stage).items()))
    print("Table 3, diverticular disease", *[a[-3:-1] for a in tables[2][-3:-1]])
    print(
        "Mean result flags by sheet and column, File 1. Green, red, yellow, other and largest difference from average of three recorded numbers"
    )
    for j, (i, ide, k) in enumerate(sets + [(3, 1, 10)]):
        t = a.worksheets[i]
        rows = [
            r
            for r in range(9, t.max_row + 1)
            if t.cell(r, ide).value and len(str(t.cell(r, ide).value)) < 9
        ]
        for h in [k - 8, k - 4, k, k + 4, k + 8]:
            if j == 4 and h == 2:
                continue
            flags = [red(t.cell(r, h)) for r in rows]
            nums = [
                np.abs(
                    np.mean([t.cell(r, col).value for col in range(h - 3, h)])
                    - t.cell(r, h).value
                )
                for r in rows
                if all(
                    isinstance(t.cell(r, col).value, (float, int))
                    for col in range(h - 3, h + 1)
                )
            ]
            counts = [flags.count(red(s[f"A{z}"])) for z in [1, 2, 3]]
            print(
                j,
                h,
                *counts,
                len(rows) - sum(counts),
                len(nums),
                say(max(nums, default=0)),
            )
    print("Files 1, 2, 3 and 5, cross-file comparisons")
    ids = []
    num = 0
    for i, k in [(0, 20), (0, 41), (1, 17), (2, 16)]:
        t = b.worksheets[i]
        for r in range(4, 14):
            f = t.cell(r, 1 if k != 41 else 29).value
            ids.append(f)
            for col, m in [(k, "F"), (k + 4, "B")]:
                item = t.cell(r, col)
                assert ok(item) == bool(df.loc[f, m]) and np.isclose(
                    item.value, df.loc[f, "q" + m]
                )
                num += 1
    assert set(ids) == set(df.index[df.sel])
    print("Selected identifiers and matched mean/flag comparisons", len(ids), num)
    for seq, row in M.iterrows():
        f = row.LibID[4:]
        if f not in df.index:
            continue
        rec = df.loc[f]
        assert row["Age range"] == rec.age and row.SampleGroup == rec.grp
        if row.Location != rec["loc"]:
            print("Location wording differs", f, row.Location, rec["loc"])
        if row.SampleGroup == groups[1]:
            continue
        for lab, k in [("Adenoma", "ad"), ("CRC", "ca"), ("Months", "death")]:
            if pd.isna(row[lab]):
                continue
            v = str(row[lab]).lower()
            if v != str(rec[k]).replace("-", "no").lower():
                print(
                    "Follow-up difference, beyond 60 months?",
                    k,
                    v,
                    rec[k],
                    v.isdigit() and int(v) > 60,
                )
    # Each red plus mark has a red background around it. Avoid the printed black glyph itself.
    assert a5.shape[:2] == (1262, 1949)
    order = sorted(
        data1.index,
        key=lambda k: (
            [groups[3], groups[2], groups[0], groups[1]].index(data1.loc[k, "grp"]),
            k,
        ),
    )
    expected = np.array([[0] * 35] + [data1.loc[order, m].tolist() for m in ["F", "B"]])
    for shift in [-4, 0, 4]:
        locs = (
            np.array([479 + 38.75 * j + shift for j in range(35)]).round().astype(int)
        )
        cuts = np.array(
            [
                [np.mean(a5[y : y + 10, x - 10 : x + 10, 0]) > 213 for x in locs]
                for y in (1107, 1152, 1210)
            ]
        )
        print(
            "Figure 5B pixel shift, positive cells in figure, file, matches",
            shift,
            cuts.sum(),
            expected.sum(),
            sum((cuts == expected).ravel()),
        )
        for j, h in zip(*np.where(cuts != expected)):
            print(
                " Difference",
                order[h],
                ["S", "F", "B"][j],
                int(cuts[j, h]),
                int(expected[j, h]),
            )
    print(
        "Nonspecific negative, File 1 AU24, File 2 AS6",
        red(s["AU24"]),
        red(b.worksheets[0]["AS6"]),
    )


matching()


def compare(a, n, b, m):
    print(
        int(a),
        int(n),
        int(b),
        int(m),
        "difference and Fisher P",
        say(a / n - b / m, st.fisher_exact([[a, n - a], [b, m - b]]).pvalue),
    )


def paired(first, second):
    a, b = first.to_numpy(bool), second.to_numpy(bool)
    small, large = sum(a & ~b), sum(~a & b)
    print(
        "N, both, first only, second only, neither, difference, exact discordance P",
        len(a),
        sum(a & b),
        small,
        large,
        sum(~a & ~b),
        say(np.mean(a * 1.0 - b), st.binomtest(small, small + large).pvalue),
    )


def blocked(d, k, m, strata):
    # Exact conditional reference distribution stratified by measured variables.
    vals = [1.0]
    observed = 0
    info = 0
    exposed = 0
    reference = 0
    num = den = 0
    for group, r in d.groupby(strata):
        n = len(r)
        h = int((r.grp == k).sum())
        ne = int(r[m].sum())
        e = int(r.loc[r.grp == k, m].sum())
        if h == 0 or h == n:
            continue
        probs = st.hypergeom.pmf(np.arange(h + 1), n, ne, h)
        vals = np.convolve(vals, probs)
        observed += e
        exposed += h
        reference += n - h
        num += e * (n - h - ne + e) / n
        den += (ne - e) * (h - e) / n
        info += int(0 < ne < n)
    assert abs(sum(vals) - 1) < 1e-8
    print(
        "  stratify",
        ",".join(strata),
        "overlap N (by group), informative strata, MH OR, conditional P",
        exposed,
        reference,
        info,
        say(
            num / den if den else np.inf, sum(vals[vals <= vals[observed] * (1 + 1e-8)])
        ),
    )


def tissue():
    print(
        "Figure 1A. Positive by group, F and B. Pairs use only patients with both samples."
    )
    t, n, ad, d = [df.loc[df.grp == k] for k in groups]
    ta = t.copy()
    ta.index = ta.index.str[:-1]
    tx = ta.loc[n.index.str[:-1]].copy()
    tx.index = n.index
    assert all(tx.stage == n.stage)
    for k, marker in enumerate(["F", "B"]):
        print(marker, [(int(sub[marker].sum()), len(sub)) for sub in (d, ad, t, n)])
        for u, v in [(d, ad), (t, ad), (t, d), (n, ad), (n, d)]:
            x, y1 = u[marker].sum(), v[marker].sum()
            print(u.grp.iloc[0], v.grp.iloc[0], end=" ")
            compare(x, len(u), y1, len(v))
            if v is ad:
                subset = pd.concat([u, v])
                for dims in [["loc"], ["stored"], ["stored", "age", "side"]]:
                    blocked(subset, u.grp.iloc[0], marker, dims)
                un = u[u["loc"] == "Sigmoideum"]
                vn = v[v["loc"] == "Sigmoideum"]
                print("  sigmoid only", end=" ")
                compare(sum(un[marker]), len(un), sum(vn[marker]), len(vn))
        print("Tumor, adjacent, associated tests", sum(tx[marker]), sum(n[marker]))
        paired(tx[marker], n[marker])
        if marker == "B":
            n2 = n[marker].copy()
            n2.loc["K016R"] = True
            print("Counterfactual if using Figure 5B K016R entry")
            paired(tx[marker], n2)
        print("Diverticulitis vs diverticulum")
        h = d.stage == "Diverticulitis"
        compare(sum(d.loc[h, marker]), sum(h), sum(d.loc[~h, marker]), sum(~h))
        print("Stage counts I-II-III-IV")
        mat = [
            [(u := t[t.stage == stage])[marker].sum(), len(u) - u[marker].sum()]
            for stage in ["I", "II", "III", "IV"]
        ]
        print(np.array(mat).tolist(), "Pearson P", say(st.chi2_contingency(mat).pvalue))
        h = t.stage.isin(["III", "IV"])
        print("III-IV vs I-II", end=" ")
        compare(sum(t.loc[h, marker]), sum(h), sum(t.loc[~h, marker]), sum(~h))
    print("Double positives, pairs")
    paired(tx.both, n.both)
    print("Co-occurrence within tumors, B by F")
    compare(sum(t.both), sum(t.F), sum(~t.F & t.B), sum(~t.F))
    print("Both by stage, III-IV vs I-II")
    compare(sum(t.loc[h, "both"]), sum(h), sum(t.loc[~h, "both"]), sum(~h))
    print(
        "Adenoma fractions. Candidate common Ns for 3.0% and 5.9% to a tenth of a percentage point:",
        [
            i
            for i in range(6, 1000)
            if round(300 / i, 1) == 3 and round(600 / i, 1) == 5.9
        ],
    )
    print(
        "Figure 1 A and B, first few pixels inside each bar. Fraction in plot, fraction from workbook, difference in percentage points"
    )
    for j, (top, bottom) in enumerate([(60, 593.5), (795, 1365)]):
        for idx, u in enumerate(
            [d, ad, t, n]
            if not j
            else [t[t.stage == g] for g in ["I", "II", "III", "IV"]]
        ):
            for col, marker in zip([225, 330], ["F", "B"]):
                x = col + 304 * idx
                ink = np.median(a1[:, x : x + 10, 0], axis=1) < 221
                starts = [
                    lo for lo, hi in spans(ink) if hi >= bottom - 5 and lo < bottom - 3
                ]
                f = (bottom - min(starts)) / (bottom - top)
                v = u[marker].mean()
                print(j + 1, idx + 1, marker, say(f, v, 100 * (f - v)))
    print(
        "Figure 1C. Differences in mean reference-minus-target value, positives in each group only. Negative group test values are not quantitative bacterial loads."
    )
    for marker in ["F", "B"]:
        print(marker)
        for g1, g2 in [(t, n), (t, ad), (t, d), (ad, d)]:
            x, y1 = [
                (z.qref - z["q" + marker]).astype(float)[z[marker]] for z in (g1, g2)
            ]
            print(
                g1.grp.iloc[0],
                g2.grp.iloc[0],
                len(x),
                len(y1),
                "difference, SD of each group, independent Mann-Whitney P",
                say(
                    x.mean() - y1.mean(),
                    x.std(),
                    y1.std(),
                    st.mannwhitneyu(x, y1).pvalue,
                ),
            )
        mask = tx[marker] & n[marker]
        x, y1 = [(z.qref - z["q" + marker]).astype(float)[mask] for z in (tx, n)]
        print(
            "Among paired positives",
            len(x),
            "mean difference, paired signed-rank P",
            say((x - y1).mean(), st.wilcoxon(x, y1).pvalue),
        )


tissue()


def richness():
    print(
        "Files 3 to 5. Clinical sample counts, abundance table, and number of labeled records in the sequence file."
    )
    header_count = sum(row.startswith(b">") for row in p4.open("rb"))
    print(len(M), len(o), header_count)
    assert header_count == len(o) == 865 and len(M) == 44
    low = M[(tot <= 3123) & (M.SampleGroup.isin(groups))]
    print("Exclusions", list(zip(low.LibID.tolist(), tot.loc[low.index].tolist())))
    print(
        "Number retained, independent people represented, total, mean, SD, OTU rows nonzero",
        len(y),
        M.loc[keep].Person.nunique(),
        int(tot[keep].sum()),
        say(tot[keep].mean(), tot[keep].std()),
        int((y.sum() > 0).sum()),
    )
    support = y.sum(axis=0) > 0
    print(
        "Taxonomic assignment scenarios. Classify names ending in __ or absent as unknown."
    )
    for tag in ["Phylum", "Genus"]:
        names = o.loc[support, tag].astype(str)
        annotated = ~(names.str.endswith("__") | names.eq(""))
        print(
            tag,
            len(names),
            int(annotated.sum()),
            say(annotated.mean()),
            "of reads",
            say(y.loc[:, annotated.index[annotated]].values.sum() / y.values.sum()),
        )
    print("Figure 3, richness and Shannon index using natural log")
    for dd in [(y > 0).sum(axis=1), pd.Series(st.entropy(y.T), index=y.index)]:
        arrays = [dd[tg == g].to_numpy() for g in groups]
        for g, ar in zip(groups, arrays):
            print(
                g, "five number summary", say(*np.quantile(ar, [0, 0.25, 0.5, 0.75, 1]))
            )
        print(
            "Unpaired Kruskal-Wallis and ANOVA P",
            say(st.kruskal(*arrays).pvalue, st.f_oneway(*arrays).pvalue),
        )
    # Center square roots of sample proportions. The fitted values in a one-factor RDA are the group means.
    Z = np.sqrt(ob.to_numpy())
    Z -= Z.mean(axis=0)
    fit = np.stack([Z[tg == g].mean(axis=0) for g in tg])

    def axes(U):
        eig = np.linalg.eigvalsh(U @ U.T)[::-1]
        return 100 * eig[:2] / eig.sum()

    print("Figure 4 PCA percentages", say(*axes(Z)))
    print(
        "RDA, constrained share, within-constraint percentages and total percentages",
        say((share := (fit**2).sum() / (Z**2).sum()), *axes(fit), *(axes(fit) * share)),
    )
    print(
        "Source and selected counts by side, sample age and bacterial status. The ten selected tumor and adjacent specimens belong to the same ten people."
    )
    for gp in groups:
        v = df[df.grp == gp]
        for lab, u in [("all", v), ("selected", v[v.sel]), ("retained", v[v.keep])]:
            print(
                gp,
                lab,
                len(u),
                "R L other",
                *[sum(u.side == j) for j in ("R", "L", "?")],
                "F B both",
                *[sum(u[j]) for j in ["F", "B", "both"]],
            )
    sel = df[(df.grp == "Tumor") & df.sel]
    same = df[(df.grp == groups[1]) & df.sel]
    assert sorted(sel.index.str[:-1]) == sorted(same.index.str[:-1])
    print(
        "Conditional chance of drawing ten right-side cases assuming simple random sampling without replacement"
    )
    for n, ar in [(76, 41), (99, 49)]:
        print(n, ar, say(math.comb(ar, 10) / math.comb(n, 10)))
    print("Exact exploratory comparisons based on ranks. Acinetobacter versus adenomas")
    x = data1.query('grp=="Tumor"')
    ad = data1.query('grp=="Adenoma"')
    for col in ["ac", "pr", "st"]:
        print(
            col,
            "median percentages and Mann-Whitney P with tie correction",
            say(
                x[col].median(),
                ad[col].median(),
                st.mannwhitneyu(x[col], ad[col], method="asymptotic").pvalue,
            ),
        )
        print("  Right-side counts and ranges for tumor, adenoma, diverticula")
        for g in [groups[0], groups[2], groups[3]]:
            r = data1[(data1.grp == g) & (data1.side == "R")][col]
            print(g, len(r), say(r.min(), r.max()))
        u = data1.query('grp=="Tumor"')[col]
        v = data1.query('grp=="Paired normal tissue"')[col]
        delta = np.array([u[n[:-1] + "T"] - val for n, val in v.items()])
        null = np.array(list(itertools.product([-1, 1], repeat=len(v)))) @ delta
        print(
            "  Six matched pairs, tumor minus adjacent, mean percentage points and exact sign-flip P",
            say(delta.mean(), np.mean(abs(null) >= abs(sum(delta)) - 1e-9)),
        )
    assert x.ac.max() < ad.ac.min()
    print(
        "No cross-group ties, complete separation in 10 vs 9, two-sided exact rank P",
        say(2 / math.comb(19, 9)),
    )
    print(
        "Among ten right-sided tumors and one right-sided adenoma, minimum equal-tail rank P",
        say(2 / 11),
    )
    print(
        "Acinetobacter assignments, whole genus. Counts of reads alone do not identify their origin."
    )
    neg = M.index[M.SampleGroup == "Negative"]
    for idx in [*([keep[tg == g] for g in groups]), neg]:
        z = w.loc[idx, w.columns[tax == "g__Acinetobacter"]].sum(axis=1)
        perc = 100 * z / tot[idx]
        print(
            M.loc[idx[0], "SampleGroup"],
            len(idx),
            "nonzero, reads, denominator, min median max %",
            sum(z > 0),
            sum(z),
            sum(tot[idx]),
            say(perc.min(), perc.median(), perc.max()),
        )
    print(
        "Assigned reads in each control",
        w.loc[neg, tax == "g__Acinetobacter"].sum(axis=1).tolist(),
        tot[neg].tolist(),
    )
    for g in [
        "g__Acinetobacter",
        "g__Streptococcus",
        "g__Fusobacterium",
        "g__Bacteroides",
        "g__Prevotella 9",
    ]:
        print(g, "group,N,nonzero,mean%,median%,maximum%")
        for gp in groups:
            v = rel.loc[tg == gp, g] * 100
            print(gp, len(v), sum(v > 0), say(v.mean(), v.median(), v.max()))
    # Sensitivity only. Shared units are not necessarily contaminants.
    seen = w.loc[neg].sum(axis=0) > 0
    print("OTUs appearing in either negative sample", int(seen.sum()))
    rem = y.loc[:, ~seen]
    rec = rem.loc[:, tax == "g__Acinetobacter"].sum(axis=1) / rem.sum(axis=1)
    for g in groups:
        vals = rec[tg == g]
        print(
            "Retained units only, %",
            g,
            say(100 * vals.min(), 100 * vals.median(), 100 * vals.max()),
        )


richness()

from scipy.optimize import brentq


def survival(d, field, marker, rev=False, all_times=False):
    d = d[d.death != "?"]
    death = pd.to_numeric(d.death, errors="coerce").fillna(61).to_numpy()
    ad = pd.to_numeric(d.ad, errors="coerce").fillna(61).to_numpy()
    ca = pd.to_numeric(d.ca, errors="coerce").fillna(61).to_numpy()
    times = {
        "OS": death,
        "DFS": np.minimum(ad, ca),
        "C": ca,
        "A": ad,
        "DFD": np.minimum(np.minimum(ad, ca), death),
        "DFCr": np.minimum(ca, death),
    }[field]
    e = times <= 60
    v = times.copy()
    if field in ["DFS", "C", "A"] and not rev:
        v = np.minimum(times, death)
    tr = d[marker].to_numpy().astype(int)
    call = []
    surv = np.array([1.0, 1.0])
    vx = []
    tv = []
    for i in np.unique(v[e]):
        at_risk = np.bincount(tr[v >= i], minlength=2)
        hits = np.bincount(tr[(v == i) & e], minlength=2)
        surv *= 1 - np.divide(hits, at_risk, out=np.zeros(2), where=at_risk != 0)
        call.append([*at_risk, *hits])
        vx.append(surv.copy())
        tv.append(i)
    r0, r1, d0, d1 = np.array(call).T
    deaths = d0 + d1
    nn = r0 + r1

    def cox(b, efron):
        ll = score = info = 0
        for k in range(deaths.max()):
            q = deaths > k
            f = k / deaths if efron else 0
            den = r0 - f * d0 + np.exp(b) * (r1 - f * d1)
            px = np.exp(b) * (r1 - f * d1) / den
            ll -= np.log(den[q]).sum()
            score -= px[q].sum()
            info += (px * (1 - px))[q].sum()
        return np.array([ll + b * d1.sum(), score + d1.sum(), info])

    score = (d1 - r1 * deaths / nn).sum()
    var = (r1 * r0 * deaths * (nn - deaths) / (nn**2 * (nn - 1))).sum()
    if var <= 0:
        raise ValueError("No variation")
    z = score / var**0.5
    result = [
        sum(tr),
        len(tr) - sum(tr),
        d1.sum(),
        d0.sum(),
        surv[1],
        surv[0],
        st.chi2.sf(z**2, 1),
        score,
        var,
        np.exp(score / var),
    ]
    for tie in [True, False]:
        if d1.sum() * d0.sum() == 0:
            result += [np.nan] * 5
            continue
        beta = brentq(lambda h: cox(h, tie)[1], -25, 25)
        se = cox(beta, tie)[2] ** -0.5
        result += [
            np.exp(beta),
            np.exp(beta - 1.96 * se),
            np.exp(beta + 1.96 * se),
            beta,
            se,
        ]
    return (result, np.array(tv), np.array(vx)) if all_times else result


# Values read from Huangfu et al. Figure 2 (PDF page 4). Rows follow plot order.
panels = {
    "A": [
        (1.22190377, 0.56666349),
        (0.30133511, 0.20895092),
        (0.458458, 0.68874618),
        (0.3120042, 0.24269476),
        (0.25586514, 0.10475193),
        (0.52550842, 0.51422424),
        (0.61371483, 0.45678529),
        (0.38335926, 0.47957915),
        (0.68199271, 0.35193364),
    ],
    "B": [(1.10416759, 0.60791142), (0.69445424, 0.23259936), (0.56631507, 0.22308474)],
    "C": [
        (0.61581798, 0.68423434),
        (-0.11274384, 0.98622414),
        (0.44188758, 0.27310947),
        (0.5923085, 0.20959878),
        (0.5791616, 0.3089332),
    ],
}


def hazardpool(val):
    beta, se = np.array(val).T
    w = 1 / se**2
    mu = np.average(beta, weights=w)
    err = sum(w) ** -0.5
    q = sum(w * (beta - mu) ** 2)
    return np.r_[
        np.exp([mu, mu - 1.96 * err, mu + 1.96 * err]),
        mu / err,
        2 * st.norm.sf(abs(mu / err)),
        q,
        st.chi2.sf(q, len(val) - 1),
    ]


def outcomes():
    print(
        "Figure 2. Group, marker, endpoint, positives, negatives, events by group, survival by group, log-rank P, score and variance, one-step HR. Then Cox HR with 95% limits, log HR and SE for Efron and Breslow ties."
    )
    print(
        "OS death. DFS first new adenoma or cancer, death censored. A adenoma. C cancer. DFD composite including death. DFCr cancer or death."
    )
    for k in [groups[0], groups[2], groups[3]]:
        z = df[df.grp == k]
        print(
            k,
            "unavailable",
            sum(z.death == "?"),
            "empty adenoma cells",
            z.ad.isna().sum(),
        )
        for marker in ["F", "B"]:
            for f in ["OS", "DFS", "A", "C", "DFD", "DFCr"]:
                print(k, marker, f, say(*survival(z, f, marker)))
    t = df[df.grp == groups[0]]
    print(
        "Cox fit with high F defined as workbook positive. Death counts at each event month."
    )
    for group in [1, 0]:
        print(
            group,
            sorted(int(j) for j in t.loc[t.F == bool(group), "death"] if j != "-"),
        )
    res, times, km = survival(t, "OS", "F", all_times=True)
    for j, n in enumerate(times):
        print(
            "month",
            int(n),
            "survival in positive and negative groups",
            say(*km[j, ::-1]),
        )
    print(
        "Figure 2A. Color-line centers in a five-month end strip. Red line is partly obscured by purple near the top."
    )
    assert a2.shape[:2] == (1969, 1420)
    r, g, b = np.median(a2[158:218, 605:645], axis=1).T
    for title, mask, calc in [
        ("F+", b - r > 80, km[-1, 1]),
        ("F-", (r - b > 70) & (r > 166), km[-1, 0]),
    ]:
        yr = 158 + np.where(mask)[0]
        print(
            title,
            "y interval, fraction, calculated, distance in pixels",
            min(yr),
            max(yr),
            say(
                1 - (np.mean(yr) - 99.5) / 466,
                calc,
                abs(np.mean(yr) - (99.5 + (1 - calc) * 466)),
            ),
        )
    # Test every single omission. An adjusted model or a different endpoint may differ.
    hs = [survival(t.drop(index=id), "OS", "F")[10] for id in t.index]
    print("Cox HR range over all 99 single omissions", say(min(hs), max(hs)))
    assert max(hs) < 1
    print(
        "Lower bound on total null expected positive deaths without early censoring, all possible event orders",
        say(20 * (29 - 5) / (99 - 5)),
    )
    # Independent software cross-check on the observed deaths and time origin.
    from lifelines import CoxPHFitter
    from lifelines.statistics import logrank_test

    l = t.F
    z = pd.DataFrame(
        dict(
            F=l,
            time=pd.to_numeric(t.death, errors="coerce").fillna(60),
            event=t.death != "-",
        )
    )
    fit = CoxPHFitter().fit(z, "time", "event")
    altp = logrank_test(z.time[l], z.time[~l], z.event[l], z.event[~l]).p_value
    print(
        "lifelines Cox HR and SE, log-rank P",
        say(fit.hazard_ratios_.iloc[0], fit.standard_errors_.iloc[0], altp),
    )
    assert (
        np.isclose(fit.hazard_ratios_.iloc[0], res[10], rtol=1e-5)
        and abs(altp - res[6]) < 1e-9
    )
    print(
        "Exercise with one missing adenoma field in K073T. Treat it as missing follow-up and drop the row for this endpoint only."
    )
    print(say(*survival(t[t.ad.notna()], "DFS", "F")[:13]))
    print(
        "Huangfu Table 1 and Figure 2. A overall survival. B and C have the endpoints interchanged between plot labels and Results."
    )
    print("Model / HR / 95% CI / Z / P / Q / P for Q")
    for p, rows in panels.items():
        print(p, say(*hazardpool(rows)))
        if p == "B":
            continue
        i = 2 if p == "A" else 0
        print(
            "published input for Denmark, HR and SE(log HR)",
            say(math.exp(rows[i][0]), rows[i][1]),
        )
        print("delete Danish entry", say(*hazardpool(rows[:i] + rows[i + 1 :])))
        for ep in ["OS"] if p == "A" else ["DFS", "DFD", "DFCr", "A"]:
            f = survival(t, ep, "F")
            print(
                "replace with",
                ep,
                say(*hazardpool(rows[:i] + [f[13:15]] + rows[i + 1 :])),
            )
    print("Inverse HR from same data", say(1 / res[10]))


outcomes()


def sensitivities():
    print("Mean replacement and quality flag checks")
    for j, (i, ide, k) in enumerate(sets):
        t = a.worksheets[i]
        for r in range(9, t.max_row + 1):
            name = t.cell(r, ide).value
            if name not in df.index:
                continue
            if not ok(t.cell(r, k + 8)):
                print(
                    j, name, "non-green reference", df.loc[name, "F"], df.loc[name, "B"]
                )
            for h in range(k - 8, k + 9, 4):
                z = [t.cell(r, col).value for col in range(h - 3, h + 1)]
                if (
                    all(isinstance(x, (int, float)) for x in z)
                    and abs(sum(z[:3]) / 3 - z[-1]) > 0.01
                ):
                    print(
                        j,
                        name,
                        r,
                        h,
                        "recorded mean equals mean of two smallest",
                        np.isclose(np.mean(sorted(z[:3])[:2]), z[-1]),
                    )
    tt = df[(df.grp == "Tumor") & (df.index != "K045T")]
    aa = df[(df.grp == "Adenoma") & (df.index != "P039")]
    for m in ["F", "B"]:
        print("Excluding both non-green references,", m)
        compare(sum(tt[m]), len(tt), sum(aa[m]), len(aa))
    # Mirror the two-group analysis in the companion R program. Exchange tissue within each patient.
    lab = tax.copy()
    anon = lab.isin(["", "g__", "g__uncultured"])
    lab.loc[anon] = "unassigned_" + lab.index[anon].astype(str)
    both = ob.T.groupby(lab).sum().T
    first = M.loc[keep].LibID.str[4:]
    both.index = first
    normal = first[first.str.endswith("R")].to_list()
    cancer = [k[:-1] + "T" for k in normal]
    assert len(normal) == 6
    delta = both.loc[cancer].values - both.loc[normal].values
    valid = (both.loc[cancer + normal].sum() > 0).to_numpy()
    signs = np.array(list(itertools.product([-1, 1], repeat=6)))
    null = signs @ delta[:, valid]
    p = (np.abs(null) >= np.abs(null[-1]) - 1.0e-14).mean(axis=0)
    print(
        "Among six pairs, nonzero groups, minimum two-sided exact P for mean difference in proportions under exchange within pairs, smallest BH, under .01",
        valid.sum(),
        say(p.min(), st.false_discovery_control(p).min()),
        (p < 0.01).sum(),
    )
    print(
        "Mima reference 25. Tumors all / adjacent. Viljoen Table 4 reports toxin marker. Confirm target before borrowing prevalence."
    )
    print(say(76 / 598, 19 / 558))
    print("For Denmark compare File 1 within 76 paired people, then unpaired.")
    print(say(20 / 76, 30 / 76, 29 / 99))


sensitivities()
