"""Statistical review of the printed mutant tables, Python 3.10+, SciPy.
No raw experimental measurements inferred. Run in an empty working directory.
"""

import csv, math, itertools
from fractions import Fraction
from scipy.stats import fisher_exact, binomtest


def save(f, h, rows):
    with open(f + ".csv", "w", encoding="utf8", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(h.split())
        w.writerows(rows)


def exact(a, n, b, m):
    # Two-sided fixed-margin probability ordering using integer weights.
    k = a + b
    mass = lambda x: math.comb(n, x) * math.comb(m, k - x)
    p = sum(
        mass(i) for i in range(max(0, k - m), min(k, n) + 1) if mass(i) <= mass(a)
    ) / math.comb(n + m, k)
    assert abs(p - fisher_exact([[a, n - a], [b, m - b]]).pvalue) < 1.0e-11
    return float("%.10g" % p)


def r(v):
    return round(v, 8)


def ci(a, n):
    x = binomtest(a, n).proportion_ci(0.95)
    return [r(100 * x.low), r(100 * x.high)]


# Drobetsky, Turcotte & Chateauneuf 1995, p. 2351. Table 1 order.
cols = ["historical", "UVC", "UVB", "UVA", "SSL"]
n = [86, 59, 74, 54, 36]
data = {
    "CT": ([22, 33, 49, 12, 13], [26, 57, 66, 22, 36]),
    "TC": ([9, 4, 0, 5, 1], [10, 7, 0, 9, 3]),
    "GT": ([11, 0, 1, 2, 0], [13, 0, 1, 4, 0]),
    "CG": ([9, 5, 1, 5, 0], [10, 9, 1, 9, 0]),
    "TA": ([2, 3, 2, 1, 2], [2, 5, 3, 2, 6]),
    "TG": ([2, 3, 7, 20, 9], [2, 5, 9, 37, 25]),
    "tandem": ([0, 6, 5, 6, 11], [0, 10, 7, 11, 31]),
    "non_tandem": ([1, 4, 6, 2, 0], [1, 7, 8, 4, 0]),
    "CC_TT": ([0, 3, 4, 3, 9], [0, 5, 5, 5, 25]),
    "insertions": ([1, 0, 0, 0, 0], [1, 0, 0, 0, 0]),
    "deletions": ([18, 0, 0, 0, 0], [21, 0, 0, 0, 0]),
    "frameshifts": ([6, 1, 2, 1, 0], [7, 2, 3, 2, 0]),
    "duplications": ([5, 0, 1, 0, 0], [6, 0, 1, 0, 0]),
}
percs = []
tests = []
for j, g in enumerate(cols):
    assert sum(v[0][j] for k, v in data.items() if k != "CC_TT") == n[j]
    assert data["CC_TT"][0][j] <= data["tandem"][0][j]
    for name, (a, f) in data.items():
        value = Fraction(a[j] * 100, n[j])
        percs.append(
            [
                g,
                name,
                a[j],
                n[j],
                f[j],
                r(float(value)),
                round(value),
                f[j] != round(value),
            ]
        )
save("table1", "group class count N printed exact_pct nearest differs", percs)
print("percentages", [v for v in percs if v[-1]])


def contrast(name, x, m, y, l):
    tests.append([name, x, m, y, l, r(100 * x / m), r(100 * y / l), exact(x, m, y, l)])


def holm(p):
    result = [None] * len(p)
    h = 0
    for rank, j in enumerate(sorted(range(len(p)), key=lambda i: p[i])):
        h = min(1, max(h, (len(p) - rank) * p[j]))
        result[j] = float("%.10g" % h)
    return result


for t in ["CT", "CC_TT", "TG"]:
    for j, k in [(4, 2), (4, 1), (4, 3), (3, 2), (3, 1), (3, 0)]:
        contrast(
            t + "_" + cols[j] + "_vs_" + cols[k],
            data[t][0][j],
            n[j],
            data[t][0][k],
            n[k],
        )
contrast("GT_UVA_vs_history", 2, 54, 11, 86)
contrast("GT_UVA_vs_UVB", 2, 54, 1, 74)
contrast("deletion_UVA_vs_history", 0, 54, 18, 86)
contrast("narrow_UVA_vs_history", 0, 54, 24, 86)
contrast("narrow_UVA_vs_deJong", 0, 54, 1, 30)
contrast("narrow_backgrounds", 1, 30, 24, 86)
contrast("with_frameshifts_backgrounds", 2, 30, 30, 86)
contrast("with_frameshifts_UVA_vs_history", 1, 54, 30, 86)
contrast("with_frameshifts_UVA_vs_deJong", 1, 54, 2, 30)
contrast("position241_all_1987_vs_preliminary", 6, 34, 6, 30)
contrast("position241_all_1987_vs_deJong", 6, 34, 7, 30)
contrast("position241_singles_1987_vs_deJong", 5, 26, 7, 27)
contrast("SSL_reclassify_one", 8, 36, 7, 74)
contrast("UVB_reclassify_one", 9, 36, 8, 74)
contrast("CC_TT_SSL_vs_pooled_lamps", 9, 36, 7, 128)
save("lab_tests", "contrast x N y M x_pct y_pct Fisher_two_sided", tests)
ix = [0, 6, 12]
save(
    "multiplicity_lab",
    "contrast P Holm_three",
    [
        [tests[i][0], tests[i][-1], p]
        for i, p in zip(ix, holm([tests[i][-1] for i in ix]))
    ],
)
# Exploratory test. If SSL is a fixed mixture of the two empirical spectra,
# every component share must lie between the corresponding endpoints.
mix = []
for name in ["CT", "TG", "CC_TT"]:
    a, b, s = (Fraction(data[name][0][i], n[i]) for i in [3, 2, 4])
    w = (s - b) / (a - b)
    mix.append([name, *[r(float(x)) for x in (a, b, s, w)], str(w), 0 <= w <= 1])
save("mixtures", "class UVA UVB SSL implied_UVA_share fraction feasible", mix)
print("mixture", mix)
# Background illustrations use the same categories in both historical samples.
# Model zero as independent draws with no induced events in these three rows.
zero = []
adj = []
for b in [0, 0.20, 0.25, 0.30, 1 / 3]:
    for label, x, m in [("table1", 24, 86), ("deJong", 1, 30)]:
        zero.append([label, r(b), x, m, r(54 * b * x / m), r((1 - b * x / m) ** 54)])
    adj.append([r(b), r(100 * (20 / 54 - b * 2 / 86) / (1 - b))])
save("background", "source assumed_share structural N expected prob_zero", zero)
save("adjustment", "assumed_background adjusted_TG_pct", adj)
# Total mutant fractions vs class composition. Ratios assume common background.
# Approximate interval covers sampling of class fractions only.
share = (20 / 54) / (7 / 74)
se = math.sqrt(1 / 20 - 1 / 54 + 1 / 7 - 1 / 74)
est = []
for a, b in itertools.product([3, 4, 5], [20, 25, 30]):
    t = share * a / b
    est.append(
        [
            a,
            b,
            r(share),
            r(t),
            r(t * math.exp(-1.96 * se)),
            r(t * math.exp(1.96 * se)),
            r(a * (2 / 54) / (11 / 86)),
            r(5000 * b / a),
            r(5000 * (b - 1) / (a - 1)),
        ]
    )
save(
    "yield",
    "UVA_fold UVB_fold TG_share_ratio TG_yield_ratio lo95 hi95 GT_UVA_vs_background total_fold_per_energy_ratio excess_per_energy_ratio",
    est,
)
print("TG pct CI", ci(20, 54), "midpoint", est[4])
# Figure 2 visual readings. The purple G in a boxed double is not an
# additional single. A top-row mark also sits at the right edge of the pair.
# Report sensitivity to one reclassification or count at either margin.
cases = []
for rule, x, N, y, M in [
    ("printed", 20, 54, 7, 74),
    ("pair_single_only", 9, 39, 3, 69),
    ("pair_alternate", 8, 38, 3, 69),
    ("run_single_only", 9, 34, 3, 41),
    ("run_alternate", 8, 34, 3, 41),
]:
    cases.append([rule, x, N, y, M, r(100 * x / N), r(100 * y / M), exact(x, N, y, M)])
for x, N, M in itertools.product([8, 9], [33, 34, 35], [40, 41, 42]):
    cases.append(
        ["run_grid", x, N, 3, M, r(100 * x / N), r(300 / M), exact(x, N, 3, M)]
    )
save("hotspot", "reading UVA_TG UVA_N UVB_TG UVB_N UVA_pct UVB_pct P", cases)
# Table 2 (1987), count isolates, not altered bases. 1988 Table 1 and
# 1995 Figure 2 tallies described in the verification notes.
uv = [
    [
        26,
        41,
        11,
        2,
        4,
        13,
        35,
        47,
        29,
        54,
        39,
        50,
        27,
        1,
        18,
        32,
        16,
        36,
        7,
        51,
        34,
        40,
        56,
        52,
        44,
        33,
    ],
    [10, 24, 49, 37],
    [43, 17, 25],
    [6],
]
ids = sum(uv, [])
assert len(ids) == len(set(ids)) == 34
save(
    "isolates",
    "category id touches_241",
    [
        [k, j, int(j in [2, 4, 13, 35, 47, 49])]
        for k, g in zip(["single", "tandem", "non_tandem", "other"], uv)
        for j in g
    ],
)
print(
    "UV ids gaps",
    len(set(range(1, 57)) - set(ids)),
    "relative frequency",
    75 / 1.7,
    "Hodis",
    100 * 103 / 150,
)


# One-sided checks of whether the SSL share exceeds BOTH single-source shares.
# Composite null: p_SSL <= max(p_UVA,p_UVB). At least one simple null must hold.
def one_sided(a, n, b, m):
    k = a + b
    return sum(
        math.comb(n, i) * math.comb(m, k - i) for i in range(a, min(k, n) + 1)
    ) / math.comb(n + m, k)


p1 = one_sided(9, 36, 3, 54)
p2 = one_sided(9, 36, 4, 74)
save("convex_test", "SSL_vs_UVA SSL_vs_UVB larger_one_sided_P", [[p1, p2, max(p1, p2)]])
# Vary the historical fraction while requiring the specified TG share.
print("mixture upper-edge P", p1, p2)
print("fraction required for half", (0.5 - 20 / 54) / (0.5 - 2 / 86))

rounding = []
for i in range(len(n)):
    for den in range(n[i] - 3, n[i] + 4):
        missed = [
            k for k, (a, f) in data.items() if round(Fraction(a[i] * 100, den)) != f[i]
        ]
        rounding.append([cols[i], n[i], den, len(missed), "/".join(missed)])
save("rounding", "column published_N assumed_N mismatches labels", rounding)
