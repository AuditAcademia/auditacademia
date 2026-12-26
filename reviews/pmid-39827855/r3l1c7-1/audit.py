"""Independent statistical checks for Kodama et al. (2025). Read local public XML and four published figures."""

import sys
from pathlib import Path
from collections import Counter
from itertools import product, combinations
from math import comb, prod, sqrt, erfc
import xml.etree.ElementTree as ET
from functools import lru_cache
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu, chi2_contingency, binomtest
from PIL import Image

src, prior = [Path(s) for s in sys.argv[1:]]


def rows(folder):
    root = ET.parse(folder / "article.xml")

    def txt(t):
        return " ".join(" ".join(t.itertext()).split())

    return [
        [[txt(x) for x in tr if x.tag in ("td", "th")] for tr in a.iter("tr")]
        for a in root.iter("table")
    ]


demo, diff, undiff, genes = rows(src)
print("TABLE 1 | all categorical comparisons")


def exact_table(x, y):
    totals = [a + b for a, b in zip(x, y)]

    def weight(row):
        return prod(comb(t, z) for t, z in zip(totals, row))

    dist = [
        weight(row)
        for row in product(*(range(t + 1) for t in totals))
        if sum(row) == sum(x)
    ]
    den = comb(sum(totals), sum(x))
    assert sum(dist) == den
    num = sum(m for m in dist if m <= weight(x))
    pear = chi2_contingency(
        np.asarray([x, y])[:, np.array(totals) > 0], correction=False
    ).pvalue
    return num, den, num / den, pear, weight(x) / den


for j in [1, 4]:
    for r in demo[1:]:
        if "/" not in r[j]:
            continue
        a, b = [[int(t) for t in v.split("/")] for v in r[j : j + 2]]
        num, den, p, c, prob = exact_table(a, b)
        print(
            "D" if j == 1 else "U",
            r[0],
            a,
            b,
            "printed",
            r[j + 2],
            f"observed mass {prob:.6f} Fisher {num}/{den} = {p:.6f} Pearson {c:.6f}",
        )
a, b = [[int(t) for t in v.split("/")] for v in demo[6][1:3]]
for main in range(3):
    x, y = [(m[main], sum(m) - m[main]) for m in (a, b)]
    print(
        "D focus on",
        main + 1,
        x,
        y,
        "Fisher two-sided",
        round(fisher_exact([x, y]).pvalue, 6),
        "post higher one-sided",
        round(fisher_exact([x, y], alternative="less").pvalue, 6),
    )


# All possible p-values even if other subgroup counts with these sample sizes had been printed
def boxes(n, k):
    if k == 1:
        yield (n,)
        return
    for first in range(n + 1):
        for u in boxes(n - first, k - 1):
            yield (first,) + u


for k, codes in [(2, [0.209, 0.943]), (3, [0.834, 0.027]), (4, [0.943])]:
    observed = set()
    for a, b in product(boxes(5, k), repeat=2):
        if np.count_nonzero(np.add(a, b)) < 2:
            continue
        observed.add(exact_table(a, b)[0])
    print(
        "5+5 Fisher with up to",
        k,
        "categories, possible numerators /252",
        sorted(observed),
        "nearest to printed",
        [
            (u, round(min(observed, key=lambda p: abs(p / 252 - u)) / 252, 6))
            for u in codes
        ],
    )
sizes = (5, 5, 6, 4)
names = ("infected-D", "post-D", "infected-U", "post-U")
age, sd = np.array([list(map(float, demo[3][j].split("±"))) for j in (1, 2, 4, 5)]).T
mean = np.average(age, weights=sizes)
print(
    "Ages pooled, mean, SD",
    round(mean, 5),
    round(
        sqrt(
            ((np.array(sizes) - 1) @ sd**2 + np.array(sizes) @ (age - mean) ** 2) / 19
        ),
        5,
    ),
)
print("Methods group means pooled", np.average([72.8, 65, 69.5, 72.8], weights=sizes))
print(
    "TABLES 2-3 | case, % assigned as printed and recomputed, coverage depth, called, hotspot"
)
records = diff[1:] + undiff[1:]
mat = []
for i, r in enumerate(records, 1):
    assert r[0].endswith("case " + str(i))
    mapped, assigned, depth, n, h = [
        int(r[j].replace(",", "")) for j in (1, 2, 4, 8, 9)
    ]
    v = 100 * assigned / mapped
    print(i, r[3], f"{v:.4f}", depth, n, h)
    mat.append((n, h, n - h, v, depth))
mat = np.array(mat)
print(
    "match assigned %, rounding to two decimals",
    sum(round(z[3], 2) == float(r[3].strip("%")) for r, z in zip(records, mat)),
)
print("sum calls, hotspot", mat[:, :2].sum(axis=0).astype(int).tolist())
idx = np.array([14, 18])
print(
    "case 15 + 19",
    mat[idx, :2].sum(0).astype(int).tolist(),
    "fractions",
    np.round(mat[idx, :2].sum(0) / mat[:, :2].sum(0), 5).tolist(),
)
blocks = np.split(mat, np.cumsum(sizes)[:-1])
for name, z in zip(names, blocks):
    print(
        name,
        "means (all,hotspot,remainder,% assigned,depth)",
        z.mean(0).round(5).tolist(),
        "medians",
        np.median(z, axis=0).round(5).tolist(),
        "delete one, range of all means",
        [round(f((z[:, 0].sum() - z[:, 0]) / (len(z) - 1)), 4) for f in (min, max)],
    )


@lru_cache(None)
def choose(n, k):
    return np.array(list(combinations(range(n), k)))


def rank_test(x, y):
    # Compare all assignments of patient labels to the observed, tied midranks.
    z = list(x) + list(y)
    n, m = len(x), len(y)
    r2 = np.array([sum(2 * (int(w < t)) + int(w == t) for w in z) + 1 for t in z])
    dif = r2[choose(n + m, n)].sum(1) - n * (n + m + 1)
    return np.count_nonzero(abs(dif) >= abs(dif[0])) / len(dif)


print(
    "RAW printed counts | post-D vs each group. Two-sided absolute rank departure, asymptotic without / with continuity"
)
for j in [0, 2, 3]:
    for c, label in enumerate(["called", "hotspot", "remainder", "percent", "depth"]):
        a, b = blocks[1][:, c], blocks[j][:, c]
        print(
            names[j],
            label,
            round(rank_test(a, b), 6),
            *[
                round(
                    mannwhitneyu(
                        a,
                        b,
                        alternative="two-sided",
                        method="asymptotic",
                        use_continuity=z,
                    ).pvalue,
                    6,
                )
                for z in [False, True]
            ],
        )


def panel(i):
    return np.asarray(Image.open(src / ("fig%d.jpg" % i)).convert("L"))


print("Published image dimensions", [(i, tuple(panel(i).shape)) for i in range(1, 5)])
f2 = panel(2)
print("FIGURE 2 | dark, light, full stack. Conditional on dark meaning hotspot.")
# Centerline of the horizontal grid, 5 units apart.
marks = [27.5, 81.5, 135.5, 189.5, 243.5, 297.5]
step = (marks[-1] - marks[0]) / 25
tops = []
for j, (center, n) in enumerate(zip([100, 172, 312, 382, 455, 522], [5, 5, *sizes])):
    loc = []
    for offset in (-5, 0, 5):
        y = np.median(f2[:, center + offset - 3 : center + offset + 4], axis=1)
        # Infer grid-free black borders from the outline of each filled stack.
        run = np.flatnonzero(y[53:297] < 65) + 53
        z = [s for s in np.split(run, np.where(np.diff(run) > 1)[0] + 1) if s[0] < 295]
        assert len(z) == 2, (center, offset, z)
        top, bound = [np.average(s, weights=255.0 - y[s]) for s in z]
        loc.append([top, bound])
    top, bound = np.median(loc, axis=0)
    avg = np.array([bound - top, marks[-1] - bound, marks[-1] - top]) / step
    sums = np.rint(avg * n).astype(int)
    tops.append(sums[0])
    print(
        j + 1,
        np.round([top, bound], 2).tolist(),
        np.round(avg, 3).tolist(),
        "nearest group totals",
        sums.tolist(),
        "conditional raw hotspot total" if j >= 2 else "no table",
        int(blocks[j - 2][:, 1].sum()) if j >= 2 else "-",
    )
print(
    "Assume mean bar units are per person, compare dark to printed counts before any additional filters"
)
print(
    "table vs dark sums",
    [(int(v[:, 1].sum()), int(round(t))) for v, t in zip(blocks, tops[2:])],
)


def partitions(total, n, lo=0):
    if n == 1:
        if total >= lo:
            yield (total,)
        return
    for first in range(lo, total // n + 1):
        for rest in partitions(total - first, n - 1, first):
            yield (first,) + rest


def approx(x, y, adjust):
    n, m = len(x), len(y)
    u = sum(int(a > b) + 0.5 * int(a == b) for a in x for b in y)
    ties = sum(v**3 - v for v in Counter(x + y).values())
    var = n * m / 12 * ((n + m + 1) - ties / ((n + m) * (n + m - 1)))
    if var == 0:
        return 1.0
    return erfc(max(abs(u - n * m / 2) - adjust / 2, 0) / sqrt(2 * var))


print("FIGURE 2 | all integer profiles conditional on dark totals, ignoring case order")


def bounds(na, nb, ta, tb, goal, pa=None, pb=None):
    xa = list(partitions(int(ta), na))
    xb = list(partitions(int(tb), nb))
    if pa is not None:
        xa = [x for x in xa if all(r <= s for r, s in zip(x, sorted(pa)))]
    if pb is not None:
        xb = [x for x in xb if all(r <= s for r, s in zip(x, sorted(pb)))]
    out = []
    examples = {}
    for a, b in product(xa, xb):
        w = [rank_test(a, b), approx(a, b, False), approx(a, b, True)]
        for i, p in enumerate(w):
            if round(p, 3) == goal:
                examples.setdefault(i, (a, b, round(p, 7)))
        out.append(w)
    ps = np.array(out)
    print((na, nb, int(ta), int(tb)), len(out), "profile pairs", "target", goal)
    for i, stat in enumerate(["exact", "asymptotic", "corrected"]):
        r = ps[:, i]
        print(
            stat,
            "range",
            round(min(r), 7),
            round(max(r), 7),
            "rounding matches",
            int(sum(np.round(r, 3) == goal)),
            "below .01",
            sum(r < 0.01),
            "example",
            examples.get(i),
        )


for i in [0, 2, 3]:
    print("post-D vs", names[i])
    bounds(5, sizes[i], tops[3], tops[i + 2], 0.006)
    print(
        "Also assuming plotted entries form a subset of the hotspot column for every case"
    )
    bounds(5, sizes[i], tops[3], tops[i + 2], 0.006, blocks[1][:, 1], blocks[i][:, 1])
print("control vs infected-D")
bounds(5, 5, tops[0], tops[2], 0.016)
print(
    "smallest two-sided exact p, equal-sized groups via complement symmetry",
    2 / comb(10, 5),
)
print(
    "smallest absolute-deviation, two-sided for untied ranks 5 vs 4",
    2 / comb(9, 5),
    "single-assignment bound with ties",
    1 / comb(9, 5),
)
print("FIGURE 3 | shaded positions, exact comparisons")
f3 = panel(3)


def row3(offset):
    return np.array(
        [
            np.median(f3[110:127, 402 + 17 * i + offset : 410 + 17 * i + offset])
            for i in range(20)
        ]
    )


print("gray", row3(0).astype(int).tolist())
pd = row3(0) < 195
assert all(np.array_equal(pd, row3(z) < w) for z in (-2, 0, 2) for w in (170, 220))
print("shaded cases", list(map(int, np.flatnonzero(pd) + 1)))
# Figure 4 row labels, including repeated labels as printed.
gene_names = "HRAS STK11 FGFR3 TP53 VHL JAK3 SMARCB1 KRAS FLT3 ALK MLH1 FGFR1 CTNNB1 RET SMAD4 PDGFRA EGFR KIT KDR CDH1 GNAQ PTEN IDH2 ATM MET SMO NOTCH1 CSF1R FBXW7 NPM1 PIK3CA IDH1 ERBB4 ABL1 AKT1 BRAF CDKN2A ERBB2 EZH2 FGFR1 FGFR2 GNA11 GNAS HNF1A JAK2 JAK3 MPL NRAS PTPN11 RB1 SRC".split()
print(
    "FIGURE 4 | row count",
    len(gene_names),
    "distinct labels",
    len(set(gene_names)),
    [
        (v, [j + 1 for j, u in enumerate(gene_names) if u == v])
        for v, n in Counter(gene_names).items()
        if n > 1
    ],
)
f4 = panel(4)


def grid(line):
    ind = np.flatnonzero(line < 165)
    return [z.mean() for z in np.split(ind, np.flatnonzero(np.diff(ind) > 1) + 1)]


def centers(lines):
    return [round((a + b) / 2) for a, b in zip(lines, lines[1:])]


xs = centers([x for x in grid(f4[99:1170, :].mean(0)) if x > 80])
ys = centers([y for y in grid(f4[:, 90:].mean(1)) if y > 96])
print("dimensions", len(xs), len(ys))
assert len(ys) == len(gene_names) and len(xs) == 20


def grid4(z):
    return np.array(
        [[np.median(f4[y - z : y + z + 1, x - z : x + z + 1]) for x in xs] for y in ys]
    )


def pos(z, cut):
    return [(j + 1, i + 1, gene_names[i]) for i, j in zip(*np.where(grid4(z) < cut))]


found = sorted(pos(4, 166))
assert all(sorted(pos(z, cut)) == found for z in [2, 5] for cut in [135, 210])
print("shaded cells (case,row,label)", [(int(a), int(b), c) for a, b, c in found])
t4 = {}
for i, r in enumerate(genes[1:], 1):
    case, label, depth, frac, cdna, aa = r[-6:]
    assert case == "Case " + str(i)
    if label == "No mutation":
        continue
    t4[i] = label
    print(
        case,
        label,
        depth,
        frac,
        cdna,
        aa,
        "tumor fraction threshold compatible",
        float(frac) >= (20 if "del" in cdna else 10),
    )
assert sorted((a, c) for a, b, c in found) == sorted(t4.items())
print(len(xs) * len(ys), "cells compared, including duplicated labels")


def compare(pat, label):
    a = np.split(np.array(pat, dtype=int), np.cumsum(sizes)[:-1])
    print(label)
    for name, b in zip(names, a):
        interval = binomtest(sum(b), len(b)).proportion_ci()
        print(
            name, int(sum(b)), len(b), round(interval.low, 5), round(interval.high, 5)
        )
    pairs = [
        (f"{names[i]} vs {names[j]}", a[i], a[j])
        for i, j in [(0, 1), (1, 2), (1, 3), (2, 3)]
    ]
    pairs.append(("post-D vs other 15", a[1], np.r_[a[0], a[2], a[3]]))
    pairs.append(("pooled by status", np.r_[a[0], a[2]], np.r_[a[1], a[3]]))
    for pair, x, y in pairs:
        table = [[int(v.sum()), int(len(v) - v.sum())] for v in [x, y]]
        print(pair, table, "Fisher", round(fisher_exact(table).pvalue, 7))


compare(pd, "PDGFRA, synonymous change in Figure 3")
compare([i in t4 for i in range(1, 21)], "any retained mutation, Table 4")
compare([t4.get(i) == "TP53" for i in range(1, 21)], "TP53, Table 4")
print("REFERENCE 10 | earlier study, Tables 1 and 2")
by = {}
for t in rows(prior)[:2]:
    pairs = []
    for r in t[1:]:
        if len(r) == 6:
            key = r[0]
            assert key not in by
            by[key] = []
        label = r[-5].split()[0]
        if label == "No":
            continue
        by[key].append(label)
        pairs.append((key, label))
    print(
        "variant entries",
        len(pairs),
        "affected",
        len(set(k for k, u in pairs)),
        "TP53 carriers",
        len(set(k for k, u in pairs if u == "TP53")),
    )
freq = Counter(g for z in by.values() for g in z)
print(
    len(by),
    "tumors",
    sum(bool(z) for z in by.values()),
    "with point mutations",
    sum(freq.values()),
    "point mutations in",
    len(freq),
    "genes",
    sorted(freq.items()),
)

import fitz

with fitz.open(src / "panel.pdf") as file:
    lines = file[1].get_text().splitlines()
    start = lines.index("ABL1")
    listed = lines[start : start + 50]
    assert len(set(listed)) == 50 and listed[-1] == "VHL"
    print(
        "Manufacturer panel comparison, missing label",
        sorted(set(listed) - set(gene_names)),
        "unexpected label",
        sorted(set(gene_names) - set(listed)),
    )

print("JOINT FEASIBILITY | may the same people supply all three Figure 2 comparisons?")


# A compatible vector is an integer partition. Order of the counts within a group
# does not matter because all three plotted tests compare independent groups.
def profile_pool(n, total, spare=0, cap=None):
    return [
        p
        for t in range(int(total) - spare, int(total) + spare + 1)
        for p in partitions(t, n)
        if cap is None or all(a <= b for a, b in zip(p, sorted(cap)))
    ]


def checkjoint(slack, subset):
    # n, observed group sum, possible upper limits from Tables 2 and 3
    ctrl = profile_pool(5, tops[0], slack)
    a, b, c, d = [
        profile_pool(len(m), t, slack, m[:, 1] if subset else None)
        for m, t in zip(blocks, tops[2:])
    ]
    print(
        "sum tolerance",
        slack,
        "subset",
        subset,
        "pool sizes (control and four groups)",
        [len(v) for v in (ctrl, a, b, c, d)],
    )

    def tests(x, y):
        return (rank_test(x, y), approx(x, y, False), approx(x, y, True))

    ac = {(x, y): tests(x, y) for x in a for y in ctrl}
    ab = {(x, y): tests(x, y) for x in a for y in b}
    bc = {(x, y): tests(x, y) for x in b for y in c}
    bd = {(x, y): tests(x, y) for x in b for y in d}
    for j, method in enumerate(["exact", "asymptotic", "continuity"]):

        def fit(z):
            return round(z[j], 3) == 0.006

        A = Counter(x for (x, y), q in ac.items() if round(q[j], 3) == 0.016)
        C = Counter(x for (x, y), q in bc.items() if fit(q))
        sum2 = sum(C[y] for (x, y), q in ab.items() if fit(q))
        sum3 = sum(A[x] * C[y] for (x, y), q in ab.items() if fit(q))
        print(
            method,
            "two .006 brackets",
            sum2,
            "plus .016",
            sum3,
            "min per contrast",
            *[round(min(t[j] for t in v.values()), 7) for v in (ab, bc, bd)],
        )


checkjoint(0, False)
checkjoint(0, True)
checkjoint(1, True)
checkjoint(1, False)
print("PDGFRA check, one marker changed and multiplicity")
print(
    "4/5 vs 0/5 or 5/5 vs 1/5",
    fisher_exact([[4, 1], [0, 5]]).pvalue,
    fisher_exact([[5, 0], [1, 4]]).pvalue,
)
print(
    "Bonferroni if ten separate SNP screens", 10 * fisher_exact([[5, 0], [0, 5]]).pvalue
)
