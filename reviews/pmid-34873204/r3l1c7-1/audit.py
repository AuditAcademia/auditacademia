"""Tsuyuki et al., PMID 34873204. Read only the local public records listed in README.md."""

from pathlib import Path
from collections import Counter, defaultdict
import json, sys, re, math
import xml.etree.ElementTree as ET
import fitz
import numpy as np
import pandas as pd
from scipy import stats as st

base = Path(sys.argv[1])


def load(n):
    return json.loads((base / n).read_bytes())


doc = fitz.open(base / "article.pdf")
a = fitz.open(base / "41598_2021_2761_MOESM1_ESM.pdf")
diagram = fitz.open(base / "41598_2021_2761_MOESM2_ESM.pdf")
root = ET.parse(base / "article.xml")


def txt(t):
    return " ".join(" ".join(t.itertext()).split())


tables = [
    [[txt(x) for x in tr if x.tag in ("td", "th")] for tr in t.iter("tr")]
    for t in root.iter("table")
]
s1 = a[1].get_text()
s2 = a[2].get_text()


def pv(a, b, c, d):
    return st.fisher_exact([[a, b - a], [c, d - c]], alternative="two-sided").pvalue


def wilson(x, n):
    bounds = st.binomtest(x, n).proportion_ci(method="wilson")
    return bounds.low, bounds.high


def contrast(a, b, c, d):
    # Newcombe's difference interval with Wilson limits for each independent proportion.
    p, q = a / b, c / d
    l, u = wilson(a, b)
    v, w = wilson(c, d)
    return [
        round(100 * x, 3)
        for x in [
            p - q,
            p - q - math.hypot(p - l, w - q),
            p - q + math.hypot(q - v, u - p),
        ]
    ]


def report(label, a, b, c, d):
    print(
        label,
        f"{a}/{b} vs {c}/{d}",
        f"Fisher={pv(a, b, c, d):.7g}",
        "difference points [estimate, 95% limits]",
        contrast(a, b, c, d),
    )


print("Flow from Supplementary Figure S1")
print(
    "Counts in chart order",
    re.findall(r"\b(\d+) GCs?", " ".join(diagram[1].get_text().split())),
)
# Tables S3, S4 and S6 describe reagents and targets. Only check lists and target labels.
for i in [3, 4, 6]:
    print("S" + str(i), len(a[i].get_text().splitlines()), "extracted lines")
print("PIK3CA c.2119G>A in S6?", "c.2119G>A" in a[6].get_text())
print("S5 | sex and histology")
assert "38 (69.1)" in a[5].get_text() and "29 (52.7)" in a[5].get_text()
report("Male", 38, 55, 20, 35)
report("Differentiated", 29, 55, 15, 35)


def coverage(page, n):
    text = a[page].get_text()
    hdr, *rr = re.split(r"\bAMPL\d+", text)
    ids = ["B-GC" + q for q in re.findall(r"GC(\d+)T", hdr)]
    assert len(rr) == 190 and len(set(ids)) == n
    grid = [r.split()[: n + 4] for r in rr]
    meta = pd.DataFrame([r[:3] for r in grid], columns=["gene", "region", "length"])
    meta["id"] = re.findall(r"\bAMPL\d+", text)
    return meta, pd.DataFrame(
        [[int(q) for q in r[3:]] for r in grid], columns=ids + ["avg"]
    )


meta, b1 = coverage(7, 42)
meta2, b2 = coverage(8, 32)
assert meta.equals(meta2)
all_depth = pd.concat([b1.iloc[:, :-1], b2.iloc[:, :-1]], axis=1)
cnnames = sorted(u for u, v in Counter(meta.gene).items() if v >= 3)
ix = meta.gene.isin(cnnames)
allrows = meta.gene.notna()
print("S7 and S8 | depth matrix, genes, amplification gene set and number of regions")
print(
    all_depth.shape,
    all_depth.size,
    meta.gene.nunique(),
    len(cnnames),
    ix.sum(),
    cnnames,
)


def eligible(df):
    m = df.iloc[:, :-1]
    return m.loc[:, (m <= 50).sum(axis=0) < 0.10 * len(m)]


excluded = sorted(
    set(all_depth.columns) - set(eligible(b1).columns) - set(eligible(b2).columns)
)
print("Failed 10% rule", [(n, int((all_depth[n] <= 50).sum())) for n in excluded])
for df in b1, b2:
    y = eligible(df)
    print(
        "total,retained",
        df.shape[1] - 1,
        y.shape[1],
        "median depth retained",
        np.median(y),
    )
    for name, m in [("full", df.iloc[:, :-1]), ("retained", y)]:
        err = abs(m.mean(axis=1) - df.avg)
        print(
            name,
            "means within .50 and 1 read of printed average",
            int((err <= 0.50001).sum()),
            int((err <= 1).sum()),
            "max absolute error",
            round(err.max(), 3),
        )
print("TABLES 1, 2 and S2 | independent patient ledger")
amps = {
    a0: (b0, float(f))
    for a0, b0, f in re.findall(r"(B-GC\d+|S\d+)\s+([A-Z0-9]+)\s+([0-9.]+)", s2)
}
assert len(amps) == 10
cases = {}
alleles = Counter()
for j, t in enumerate(tables[:2]):
    for r in t[1:]:
        if len(r) == 6:
            name = r[0]
            assert name not in cases
            cases[name] = dict(gr=j, calls=[], hot=[], detail=[])
        gene = r[-5].split()[0]
        if gene == "No":
            continue
        cases[name]["calls"].append(gene)
        if " a" in r[-5]:
            cases[name]["hot"].append(gene)
        details = (gene, int(r[-4].replace(",", "")), float(r[-3]), r[-2], r[-1])
        cases[name]["detail"].append(details)
        alleles[gene] += 1
groups = [[n for n, v in cases.items() if v["gr"] == i] for i in [0, 1]]
assert [len(t) for t in groups] == [55, 35] and set(amps).issubset(cases)
assert set(all_depth) - set(excluded) == {n for n in cases if n.startswith("B-GC")}
for name, r in cases.items():
    print(
        name,
        ["current", "past"][r["gr"]],
        "calls",
        ",".join(r["calls"]) or "-",
        "marked",
        ",".join(r["hot"]) or "-",
        "amp",
        amps.get(name, "-"),
    )
print(
    "point entries",
    sum(alleles.values()),
    sorted(alleles.items()),
    "stops",
    sum(row[-1].endswith("Ter") for v in cases.values() for row in v["detail"]),
)


def aggregate(label, grp, amp):
    metrics = {
        "TP53": lambda s: "TP53" in cases[s]["calls"],
        "any point": lambda s: bool(cases[s]["calls"]),
        "oncogenic hotspot": lambda s: bool(cases[s]["hot"]),
        "amplification": lambda s: s in amp,
        "hotspot or amp": lambda s: bool(cases[s]["hot"]) or s in amp,
        "neither point nor amp": lambda s: not cases[s]["calls"] and s not in amp,
    }
    print(label)
    for key, func in metrics.items():
        x, y = grp
        report(key, sum(func(s) for s in x), len(x), sum(func(s) for s in y), len(y))
    print("mutation totals", [sum(len(cases[s]["calls"]) for s in u) for u in grp])


aggregate("Overall", groups, amps)
for typ in ["B", "S"]:
    aggregate(
        typ + " only", [[s for s in u if s.startswith(typ)] for u in groups], amps
    )
for i, df in enumerate((b1, b2)):
    aggregate(
        "New run " + str(i + 1),
        [[s for s in u if s in eligible(df)] for u in groups],
        amps,
    )
# Published pages 68 and 69 of Yoda et al., 2015, printed in the ministry scan
# on PDF pages 6 and 7. Transcribed values for the 18 retained case numbers.
old = {
    2: [("TP53", 496, 34.1, "c.581T>G")],
    4: [("TP53", 438, 74.2, "c.581T>G")],
    5: [("KRAS", 1626, 54.4, "c.38G>A"), ("SMARCB1", 50, 56, "c.1130G>A")],
    6: [("TP53", 2077, 24.7, "c.820G>C")],
    12: [("ERBB2", 24516, 63.8, "c.2264T>C")],
    13: [("TP53", 70, 15.7, "c.478A>G"), ("ERBB2", 482, 23.9, "c.2264T>C")],
    17: [],
    19: [],
    20: [],
    21: [],
    22: [],
    23: [("TP53", 565, 67.8, "c.537T>A")],
    31: [("KRAS", 1979, 56.6, "c.35G>T"), ("PTPN11", 7391, 56.8, "c.182A>G")],
    36: [("TP53", 1142, 34.9, "c.524G>A")],
    40: [],
    43: [("TP53", 239, 74.9, "c.1024C>T")],
    47: [("CTNNB1", 4591, 33.7, "c.121A>G")],
    124: [],
}
assert {"S" + str(i) for i in old} == {s for s in cases if s.startswith("S")}
for i, z in old.items():
    assert sorted(t[:4] for t in cases["S" + str(i)]["detail"]) == sorted(z)
assert {s: val for s, val in amps.items() if s.startswith("S")} == {
    "S17": ("ERBB2", 3.6),
    "S23": ("ERBB2", 10.5),
    "S36": ("ERBB2", 5.4),
}
print(
    "Reference 23 | matches for 18 older specimens,",
    sum(map(len, old.values())),
    "entries and 3 amplifications",
)
print("S2 and Figure 1 | compare profiles without patient IDs")
D = doc[5].get_drawings()
labels = "TP53 KRAS PIK3CA ERBB2 FBXW7 SMAD4 CTNNB1 ERBB4 PTPN11 SMARCB1 BRAF GNAS NOTCH1 NRAS PTEN MET ABL1 AKT1 ALK APC ATM CDH1 CDKN2A CSF1R EGFR FGFR1 FGFR2 FGFR3 FLT3 HNF1A HRAS IDH1 JAK2 JAK3 KDR KIT MLH1 MPL NPM1 PDGFRA RB1 RET SMO SRC STK11 VHL".split()
assert sorted(labels) == sorted(meta.gene.unique())
xs = 195.99 + np.arange(90) * 3.275
ys = 107.25 + np.arange(46) * 11.058
observed = [[] for _ in xs]
for z in D:
    r = z["rect"]
    x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
    if not (193 < x < 489 and 101 < y < 609):
        continue
    typ = (
        "M"
        if z["fill"] == (0, 0, 0) and len(z["items"]) == 11
        else "A"
        if z["fill"] == (1, 0, 0)
        else "-"
    )
    if typ == "-":
        continue
    # One red rectangle covers two neighboring cells.
    for col in (
        np.flatnonzero((r.x0 <= xs) & (xs <= r.x1))
        if typ == "A"
        else [np.argmin(abs(xs - x))]
    ):
        observed[col].append(labels[np.argmin(abs(ys - y))] + typ)


def profile(n):
    return tuple(
        sorted(
            set(
                [g + "M" for g in cases[n]["calls"]]
                + ([amps[n][0] + "A"] if n in amps else [])
            )
        )
    )


for xx, yy in zip(groups, [observed[:55], observed[55:]]):
    left = Counter(profile(n) for n in xx)
    right = Counter(tuple(sorted(row)) for row in yy)
    print(
        "profiles in table only",
        sorted((left - right).items()),
        "in figure only",
        sorted((right - left).items()),
    )
print("cells", len(labels) * 90, Counter(r[-1] for t in observed for r in t))
bars1 = next(
    t["items"]
    for t in D
    if len(t["items"]) == 47 and t["type"] == "f" and 60 < t["rect"].y0 < 64
)
bars2 = next(
    t["items"]
    for t in D
    if len(t["items"]) == 15 and t["type"] == "f" and 102 < t["rect"].y0 < 105
)
for gr in [0, 1]:
    tops = [
        round(t[1].height * 6 / 37.55) for t in bars1 if ((t[1].x0 < 374) == (gr == 0))
    ]
    print(
        "positive mutation counts from upper bars, printed ledger",
        sorted(Counter(tops).items()),
        sorted(
            Counter(
                len(cases[s]["calls"]) for s in groups[gr] if cases[s]["calls"]
            ).items()
        ),
    )
print(
    "Figure 1 right bars and mutation carriers",
    [
        (
            g,
            round(t[1].width * 90 / 62.29),
            sum(g in z["calls"] for z in cases.values()),
        )
        for g, t in zip(labels, bars2)
    ],
)
print("Figure 3 | rounded patient counts from bar heights vs ledger")
d3 = doc[8].get_drawings()
for j, (labs, baseline, span, top) in enumerate(
    [
        (
            "TP53 KRAS PIK3CA FBXW7 SMAD4 ERBB4 ERBB2 CTNNB1 GNAS NRAS PTPN11 SMARCB1 BRAF NOTCH1 PTEN".split(),
            139.54,
            78.89,
            50,
        ),
        (["ERBB2", "KRAS", "PIK3CA", "MET"], 276.84, 75.53, 10),
    ]
):
    bars = sorted(
        [
            t
            for t in d3
            if t["type"] == "f"
            and t["items"][0][0] == "re"
            and abs(t["rect"].y1 - baseline) < 0.1
            and t["rect"].height > 2
        ],
        key=lambda t: t["fill"][0],
    )
    for z, gp in zip(bars, groups):
        left, pitch = (192.25, 13.1) if j == 0 else (199.6, 37.0)
        heights = np.zeros(len(labs), int)
        for _, rect, _ in z["items"]:
            heights[round(((rect.x0 + rect.x1) / 2 - left) / pitch)] = round(
                rect.height * top * len(gp) / (span * 100)
            )
        gold = [
            sum(
                (g in cases[n]["calls"] if j == 0 else amps.get(n, ("-", 0))[0] == g)
                for n in gp
            )
            for g in labs
        ]
        print(len(gp), heights.tolist(), gold)
        assert heights.tolist() == gold
    for g in labs:
        x, y = [
            sum(
                (g in cases[n]["calls"] if j == 0 else amps.get(n, ("-", 0))[0] == g)
                for n in gp
            )
            for gp in groups
        ]
        print(g, x, y, round(pv(x, 55, y, 35), 6))


# Two distinct regressions. Centering x estimates the slope with an intercept.
# Leaving x alone fixes the intercept to zero.
def slope(x, y, free):
    x = np.array(x, dtype=float)
    if free:
        x = x - x.mean()
    return (x @ np.asarray(y)) / (x @ x)


def fold(df, background, free, mask):
    vals = eligible(df)

    def fit(m):
        return slope(background[m], vals.loc[m, :], free)

    a0 = pd.DataFrame({g: fit(meta.gene == g) for g in cnnames}, index=vals.columns)
    return a0.divide(fit(mask), axis=0)


fig = doc[7].get_drawings()
ii = [
    i
    for i, z in enumerate(fig)
    if abs(z["rect"].width - 87) < 0.12 and abs(z["rect"].height - 87) < 0.12
]
assert len(ii) == 7


def panel(i):
    m = ii[i]
    return fig[m]["rect"], fig[m + 1 : ii[i + 1] if i < len(ii) - 1 else len(fig)]


def center(z):
    r = z["rect"]
    return [(r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2]


print("FIGURE 2 | published labels, ratios of plotted slopes, sheet reconstructions")
table_pairs = {(s, g) for s, (g, t) in amps.items() if s.startswith("B")}
line_ratio = {}
N = 0
W = 0
for i, (case, ymax) in enumerate(
    zip([1, 45, 73, 43, 88, 38, 91], [250, 90, 12, 25, 6, 90, 9])
):
    name = "B-GC" + str(case)
    df = [b1, b2][int(case > 56)]
    xmax = [20, 3][int(case > 56)]
    r, P = panel(i)

    # Filled disks, including those with separate outlines. Remove text paths.
    def circles(q):
        return np.array(
            [
                center(z)
                for z in P
                if z["type"] in ["fs", "f"]
                and z["items"][0][0] == "c"
                and len(z["items"]) == 4
                and 3.7 < z["rect"].width < 4.1
                and z["fill"][0] == q
            ]
        )

    pp = circles(0)
    w = circles(1)
    gg = amps[name][0]
    idx = meta.gene == gg
    assert pp.shape == (190, 2) and len(w) == sum(idx)
    N += len(pp)
    W += len(w)
    x = eligible(df).mean(1)
    y = df[name]
    tx = r.x0 + x.to_numpy() * r.width / (xmax * 1000)
    ty = r.y1 - y.to_numpy() * r.height / (ymax * 1000)
    printed_x = r.x0 + df.avg.values * r.width / (xmax * 1000)
    seq = np.array([tx, ty]).T
    print(
        name,
        gg,
        "base, overlays",
        len(pp),
        len(w),
        "max abs differences in PDF points: x y, x from printed averages, overlays (x,y)",
    )
    print(
        np.round(abs(pp - seq).max(axis=0), 5).tolist(),
        round(abs(pp[:, 0] - printed_x).max(), 5),
        np.round(abs(seq[idx] - w).max(axis=0), 5).tolist(),
    )
    assert abs(pp - seq).max() < 0.4 and abs(seq[idx] - w).max() < 0.4
    # Read the two actual trend lines, independent of any regression fit.
    # Sort by horizontal extent. Repeated strokes in the first plot follow the same line.
    segments = [
        (p0, p1)
        for z in P
        if z["type"] == "s" and z["items"][0][0] == "l"
        for t, p0, p1 in z["items"]
        if t == "l" and abs(p0.x - p1.x) > 5 and abs(p0.y - p1.y) > 4
    ]
    moves = sorted(segments, key=lambda term: -abs(term[0].x - term[1].x))

    def result(ln):
        s, t = ln
        return (s.y - t.y) / (t.x - s.x) * ymax / xmax * r.width / r.height

    drawn = list(map(result, moves))
    assert len(drawn) >= 2 and np.ptp(drawn[1:]) < 0.01
    fit_pair = np.array([slope(x, y, True), slope(x[idx], y[idx], True)])
    print(
        "drawn endpoint coordinates",
        np.array([[p.x, p.y, q.x, q.y] for p, q in moves[:2]]).round(5).tolist(),
    )
    print(
        "drawn and refitted slopes (all, gene)",
        np.round(drawn[:2], 5).tolist(),
        fit_pair.round(5).tolist(),
    )
    assert abs(fit_pair - drawn[:2]).max() < 0.01
    line_ratio[name] = drawn[1] / drawn[0]
    forced = slope(x[idx], y[idx], False) / slope(x, y, False)
    print(
        "fold printed, drawn, forced through zero",
        amps[name][1],
        round(line_ratio[name], 6),
        round(forced, 6),
    )
    assert round(forced, 1) == amps[name][1]
print(N, "base points", W, "highlighting overlays")
print("B-GC label sensitivity over all", 72 * len(cnnames), "patient-gene pairs")
for free in (False, True):
    for subset in (ix, allrows):
        for ref in ("printed", "retained"):
            z = pd.concat(
                [
                    fold(
                        df,
                        df.avg if ref == "printed" else eligible(df).mean(1),
                        free,
                        subset,
                    )
                    for df in (b1, b2)
                ]
            )
            pairs = set(z.stack().loc[lambda v: v >= 3].index)
            match = sum(round(z.loc[s, g], 1) == amps[s][1] for s, g in table_pairs)
            print(
                "free intercept",
                free,
                "reference regions",
                sum(subset),
                ref,
                "one decimal matches",
                match,
                "above threshold",
                len(pairs),
                "missing",
                sorted(table_pairs - pairs),
                "extra",
                sorted(pairs - table_pairs),
            )
            print(
                "seven in figure order",
                [round(z.loc[s, amps[s][0]], 4) for s in line_ratio],
            )
            if ref == "retained" and sum(subset) == 190:
                print("calls", sorted((s, g, round(z.loc[s, g], 5)) for s, g in pairs))
                if not free:
                    assert pairs == table_pairs
                else:
                    print(
                        "Changes at cutoff, including original seven",
                        [
                            (s, g, round(z.loc[s, g], 4), cases[s]["gr"])
                            for s, g in sorted(pairs ^ table_pairs)
                        ],
                    )
                    # Leave older calls unchanged, with no raw depths for a refit.
                    old_cases = {s for s in amps if s.startswith("S")}
                    for name0, grp in [
                        ("all 26 genes", cnnames),
                        (
                            "only the four reported amplification genes",
                            ["ERBB2", "KRAS", "PIK3CA", "MET"],
                        ),
                    ]:
                        ampl = {s for s, g in pairs if g in grp} | old_cases
                        print(
                            "Counterfactual",
                            name0,
                            "amp positives",
                            [len(ampl & set(u)) for u in groups],
                            "unchanged hotspot set, union",
                            [
                                len({s for s in u if cases[s]["hot"] or s in ampl})
                                for u in groups
                            ],
                        )
                        left, right = [
                            sum(bool(cases[s]["hot"]) or s in ampl for s in u)
                            for u in groups
                        ]
                        report("hypothetical union", left, 55, right, 35)

print(
    "Omit the patient being evaluated from the reference mean, still fit through the origin"
)
for mask in [ix, allrows]:
    pairs = set()
    for df in [b1, b2]:
        sub = eligible(df)
        for n0 in sub.columns:
            x = sub.drop(columns=n0).mean(axis=1)
            y = sub[n0]
            full = slope(x[mask], y[mask], False)
            for gg in cnnames:
                sel = meta.gene == gg
                if slope(x[sel], y[sel], False) / full >= 3:
                    pairs.add((n0, gg))
    print(
        sum(mask),
        "regions, dropped calls",
        sorted(table_pairs - pairs),
        "added calls",
        sorted(pairs - table_pairs),
    )

print("Check for coherent gene-level elevation versus the regression choice")
for n0, gg in [
    ("B-GC45", "ERBB2"),
    ("B-GC91", "MET"),
    ("B-GC87", "FLT3"),
    ("B-GC6", "CDH1"),
    ("B-GC6", "STK11"),
    ("B-GC19", "FGFR3"),
]:
    d0 = b1 if n0 in b1 else b2
    z = eligible(d0)
    x = z.mean(1)
    y = z[n0]
    marker = meta.gene == gg
    base_slope = slope(x, y, False)
    ratio = slope(x[marker], y[marker], False) / base_slope
    leave = (z.sum(1) - y) / (len(z.columns) - 1)
    alt = slope(leave[marker], y[marker], False) / slope(leave, y, False)
    print(
        n0,
        gg,
        "through zero, other specimens, individual regions scaled to all-region zero fit",
        round(ratio, 5),
        round(alt, 5),
        np.round(y[marker] / x[marker] / base_slope, 3).tolist(),
    )
print("TABLE S1 | arithmetic audit of counts, P values and units")
paired = re.findall(
    r"(p\.[A-Za-z0-9]+)\s+(\d+) \(([\d.]+)\s*\)\s+(\d+) \(([^)]*)\)\s+(< 2.2 x 10-16|[.\d]+)",
    s1,
)
assert len(paired) == 18
assert sum(int(r[1]) for r in paired[:12]) == 47
print(
    "First twelve case counts sum to 47. All printed case frequencies agree with denominator 72."
)


def freq_match(x, s):
    if "x" in s:
        return f"{x:.2e}" == f"{float(s.replace(' x 10', 'e')):.2e}"
    return f"{x:.{len(s.partition('.')[2])}f}" == s


def matched(p, z):
    return p < 2.2e-16 if z.startswith("<") else f"{p:.3f}" == z


print(
    "AA label | case count | reference count | printed P | reference n 9546 | compatible even reference totals within 100 of 9546 (both frequency and P)"
)
for key, m, r, n, f0, z in paired:
    m, n = int(m), int(n)
    assert freq_match(m / 72, r)
    ar = [
        i
        for i in range(9446, 9547, 2)
        if freq_match(n / i, f0) and matched(pv(m, 72, n, i), z)
    ]
    print(key, m, n, z, f"{pv(m, 72, n, 9546):.7g}", min(ar), max(ar))
for den in [9540, 9542, 9544, 9546, 4773]:
    print(
        "Fixed N",
        den,
        "matches to P only",
        sum(matched(pv(int(m), 72, int(n), den), z) for _, m, r, n, f0, z in paired),
    )
print(
    "Allele counts vs carriers in KDR. S1 and independent Japanese reference population"
)
q = load("kdr37.json")
cv = load("kdr-cv.json")["result"]["134603"]
print(cv["title"], q["name"], q["mappings"][0]["location"])
assert q["mappings"][0]["start"] == 55972974 and any(
    u["db_id"] == "1870377" for u in cv["variation_set"][0]["variation_xrefs"]
)
pop = "1000GENOMES:phase_3:JPT"
gt = {
    x["genotype"]: x["count"]
    for x in q["population_genotypes"]
    if x["population"] == pop
}
ac = {
    x["allele"]: x["allele_count"] for x in q["populations"] if x["population"] == pop
}
print("JPT genotype and allele counts", sorted(gt.items()), sorted(ac.items()))
carrier = sum(c for t, c in gt.items() if "A" in t)
assert ac["A"] == sum(t.count("A") * c for t, c in gt.items())
report("S1 putative people vs alleles", 43, 72, 3819, 9546)
report("JPT mismatched units", 43, 72, ac["A"], sum(ac.values()))
report("JPT carrier sensitivity", 43, 72, carrier, sum(gt.values()))
# 3,819 copies among 4,773 diploid people permit between ceil(3819/2) and 3819 carriers.
print("Possible carrier range in 4,773 individuals with 3,819 copies", 1910, 3819)
predicted = 4773 * (1 - (1 - 3819 / 9546) ** 2)
print(
    "Hardy-Weinberg illustration at the printed frequency, estimated carriers",
    round(predicted, 4),
)
for t in [1910, 2850, round(predicted), 3819]:
    report("carrier scenario", 43, 72, t, 4773)
hits = np.arange(1910, 3820)


def ranges(v):
    return [
        (int(z[0]), int(z[-1]))
        for z in np.split(v, np.flatnonzero(np.diff(v) > 1) + 1)
        if len(z)
    ]


pvalues = np.array([pv(43, 72, int(v), 4773) for v in hits])
print(
    "Carrier totals with nominal P < .05 and P < .05/18",
    ranges(hits[pvalues < 0.05]),
    ranges(hits[pvalues < 0.05 / 18]),
)
# Possible cases with 43 carriers of unknown zygosity.
totals = np.arange(43, 87)
pa = np.array([pv(int(t), 144, 3819, 9546) for t in totals])
print(
    "Case copy ranges with P < .05 and P < .05/18",
    ranges(totals[pa < 0.05]),
    ranges(totals[pa < 0.05 / 18]),
)
for k in [43, 58, 86]:
    print("KDR", k, "of 144 vs 3819 of 9546", f"{pv(k, 144, 3819, 9546):.7g}")
print("PIK3CA 36 of 72 vs 0 of 4773", f"{pv(36, 72, 0, 4773):.8g}")
print("PIK3CA even if 36 copies among 144", f"{pv(36, 144, 0, 9546):.8g}")
v = load("clinvar-summary.json")["result"]["948059"]
print(
    v["title"],
    v["germline_classification"]["description"],
    v["germline_classification"]["review_status"],
    v["germline_classification"]["trait_set"][0]["trait_name"],
)
ref = load("pdbsnp.json")
print("rs", ref["refsnp_id"], "creation date", ref["create_date"])
print(
    "Current RefSNP history for the A allele",
    [
        (e["last_added_to_this_rs"], e["allele_in_cur_release"]["position"] + 1)
        for e in ref["present_obs_movements"]
        if e["allele_in_cur_release"]["inserted_sequence"] == "A"
    ],
)
print(
    "No direct record of the historical build 137 filter or class decisions for each individual."
)
