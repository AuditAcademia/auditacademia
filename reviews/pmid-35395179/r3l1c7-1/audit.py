"""Audit printed aggregate results in Fu et al. Cell (2022). No read processing.
See README.md for inputs. Run from an empty output folder with python -I.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from statistics import median
import csv
import sys
import xml.etree.ElementTree as ET

import fitz
import numpy as np
import openpyxl
from scipy import stats as st
from scipy.spatial.distance import cdist

base = Path(sys.argv[1])
doc = fitz.open(base / "article.pdf")
assert len(doc) == 44


def save(name, fields, rows):
    with open(name + ".csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields.split())
        for row in rows:
            w.writerow([f"{a:.10g}" if isinstance(a, (float, np.floating)) else a for a in row])


def tab(i):
    book = openpyxl.load_workbook(base / f"s{i}.xlsx", data_only=True)
    assert len(book.worksheets) == 1
    return [r for r in book.active.values if any(a is not None for a in r)][1:]


class Mark:
    def __init__(self, v):
        r = v["rect"]
        self.x, self.y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        self.w, self.h = r.width, r.height
        self.path = "".join(t[0] for t in v["items"])
        self.fill = v["fill"]


@lru_cache(None)
def drawing(page):
    return [Mark(v) for v in doc[page - 1].get_drawings()]


def window(page, x0, y0, x1, y1):
    return [v for v in drawing(page) if x0 < v.x < x1 and y0 < v.y < y1]


def gap(a, b):
    return cdist(a, b, "cityblock") / 2


def normalize(a):
    return a / a.sum(axis=1)[:, None]


def stacks(page, box, n):
    # PDF stacks are drawn in legend order, top to bottom. Include zero-height paths.
    bars = defaultdict(list)
    for v in window(page, *box):
        if (
            v.fill
            and 2 < v.w < 19
            and v.path in ("ll", "re", "lll")
            and 0.02 < min(v.fill)
            and max(v.fill) < 0.999
        ):
            bars[round(v.x, 1)].append(v)
    cols = [bars[k] for k in sorted(bars)]
    assert len(cols) == n and all(len(c) == 20 for c in cols)
    assert all([v.fill for v in c] == [v.fill for v in cols[0]] for c in cols)
    heights = np.array([[v.h for v in c] for c in cols])
    assert np.ptp(heights.sum(axis=1)) < 0.12
    return normalize(heights)


def profiles():
    ind = stacks(43, (342, 569, 450, 682), 20)  # S7L
    main = stacks(14, (395, 100, 478, 195), 4)  # 7C
    mice = stacks(4, (395, 325, 441, 407), 3)  # 1H
    groups = ["EBC", "Normal", "Tumor", "Node"]
    # S7L's fourth entry is Unassigned. 7C breaks Alistipes out of Other.
    avg = np.array([g.mean(0) for g in np.split(ind, [4, 9, 17])])
    rebuilt = normalize(np.delete(avg, 3, axis=1))
    common = np.column_stack([main[:, :18], main[:, 18:].sum(1)])
    err = 100 * np.abs(rebuilt - common)
    assert err[:, :18].max() < 0.006
    save(
        "bars",
        "group profiles shared_genera max_gap_pp unassigned_pct",
        [
            (g, n, 18, err[i, :18].max(), 100 * avg[i, 3])
            for i, (g, n) in enumerate(zip(groups, [4, 5, 8, 3]))
        ],
    )
    # The three named categories plus an upper bound for the fourth.
    save(
        "reuse",
        "source named_pct unallocated_pct four_genus_upper_pct",
        [
            (
                "human_7C_tumor",
                100 * main[2, [1, 6, 8]].sum(),
                100 * main[2, 19],
                100 * main[2, [1, 6, 8, 19]].sum(),
            ),
            *[
                (
                    f"human_7C_{label}",
                    100 * main[j, [1, 6, 8]].sum(),
                    100 * main[j, 19],
                    100 * main[j, [1, 6, 8, 19]].sum(),
                )
                for j, label in [(1, "adjacent"), (3, "node")]
            ],
            ("mouse_1H", 100 * mice[2, [0, 1, 3, 4]].sum(), 0, 100 * mice[2, [0, 1, 3, 4]].sum()),
            ("mouse_1F_isolates", 100 * (71 + 45 + 20 + 12) / 161, 0, 100 * 148 / 161),
        ],
    )
    # Descriptive alternative distances on the displayed bins. No phylogeny implied.
    rows = []
    for label, x in [
        ("S7L_all", ind),
        ("S7L_drop_unassigned", normalize(np.delete(ind, 3, axis=1))),
        ("S7L_drop_unassigned_other", normalize(np.delete(ind, [3, 19], axis=1))),
    ]:
        a = np.array([g.mean(0) for g in np.split(x, [4, 9, 17])])
        rows.append([label, "group_means", *gap(a[3:], a[:3])[0]])
        d = gap(x[17:], x[:17])
        means = np.column_stack([c.mean(1) for c in np.split(d, [4, 9], axis=1)])
        rows.append([label, "mean_pairwise", *means.mean(0)])
        for j in range(3):
            rows.append([label, "node_" + str(j + 1), *means[j]])
        if label == "S7L_all":
            assert list(d.argmin(1)) == [11, 1, 2]
            costs = [
                np.mean([d[j, i] for j, i in enumerate(choice)])
                for choice in permutations(range(9, 17), 3)
            ]
            assert len(costs) == 336
            save(
                "linkage",
                "assignments min_average_gap max_average_gap",
                [(len(costs), min(costs), max(costs))],
            )
    rows.append(["7C", "group_means", *gap(main[3:], main[:3])[0]])
    save("distances", "panel method to_EBC to_normal to_tumor", rows)
    tumor = ind[9:17]
    save(
        "concentration",
        "S5_row n highest_k share_of_sum_pct",
        [
            (row, len(tumor), k, 100 * np.sort(tumor[:, j])[-k:].sum() / tumor[:, j].sum())
            for row, k, j in [(2, 3, 1), (3, 1, 7)]
        ],
    )


def workbooks():
    summary = []
    for i in [1, 2, 5]:
        a = sorted(tab(i), key=lambda v: v[4])
        p, q = np.array([[v[4], v[5]] for v in a]).T
        size = round(max(np.arange(1, len(q) + 1) * q / p))
        fitted = st.false_discovery_control(np.r_[p, np.ones(size - len(p))])[: len(p)]
        assert np.allclose(q, fitted, rtol=1e-10, atol=1e-14)
        summary.append([i, len(a), size, (q < 0.25).sum(), (q < 0.05).sum(), abs(q - fitted).max()])
    save("fdr", "table rows BH_size_if_leading below_025 below_005 max_abs_delta", summary)
    # Workbooks 3, 4, 6 and 7. No patient identifiers or assay sequences exported.
    a = tab(3)
    assert len({v[1] for v in a}) == len(a) == 100
    assert [k + 2 for k, v in enumerate(a) if v[0]] == [2, 6, 36, 91]
    rows = []
    for i, v in enumerate(tab(4), start=2):
        hits, n = map(int, v[2].split("/"))
        total, m = map(int, v[3].split("/"))
        prob = st.hypergeom.sf(hits - 1, m, total, n)
        assert hits == v[8] == len(v[7].split("/")) == len(v[9].split("/"))
        assert abs(prob / v[4] - 1) < 1e-10 and v[5] < 0.05 and v[6] < 0.05
        rows.append([i, hits, n, total, m, prob, abs(prob / v[4] - 1)])
    assert len(rows) == 120
    save("pathway_check", "row hits selected annotated background upper_tail relative_error", rows)
    assert len(tab(6)) == 18 and all(all(v) for v in tab(6))
    pts = tab(7)
    assert len({v[1] for v in pts}) == len(pts) == 11 and median(v[3] for v in pts) == 52
    print("All seven workbook checks passed")


def volcano():
    # 7H. Omit the three filled example markers at lower right.
    dots = [
        v
        for v in window(14, 384, 240, 510, 384)
        if v.fill and v.path == "ccccccccl" and not (v.x > 493 and v.y > 360)
    ]
    dots.sort(key=lambda v: v.y)
    assert len(dots) == 84
    x = np.array([(v.x - 443.18) * 5 / (480.24 - 443.18) for v in dots])
    p = np.array([10 ** ((v.y - 383.13) / 46.06) for v in dots])
    q = st.false_discovery_control(p)
    colors = ["red" if v.fill[0] > 0.9 else "green" if v.fill[1] > 0.9 else "gray" for v in dots]
    assert Counter(colors) == {"red": 5, "green": 9, "gray": 70}
    assert all((a != "gray") == (b < 0.25) for a, b in zip(colors, q))
    # Give every y position a conservative +/-0.2 PDF point tolerance.
    for offset in (-0.2, 0.2):
        test = st.false_discovery_control(np.minimum(p * 10 ** (offset / 46.06), 1))
        assert sum(test < 0.25) == 14 and sum(test < 0.05) == 0
    save(
        "volcano",
        "rank_by_height color log2FC inferred_p BH_if_only_84",
        [(k + 1, c, x[k], p[k], q[k]) for k, c in enumerate(colors)],
    )
    rows = []
    for j, k in [(0, 0), (1, 2)]:
        a = tab(5)[j]
        assert a[1] in ("Enterococcus", "Streptococcus")
        rows.append([j + 2, a[1], a[2], x[k], a[4], p[k], p[k] / a[4], a[5], q[k]])
    save("named", "row genus S5_logFC plot_logFC S5_p plot_p p_ratio S5_FDR plot_BH_if_84", rows)


def archive():
    # Public metadata only, one row per run. Verify the equivalent BioSample designation.
    with (base / "PRJNA681060.tsv").open(encoding="utf8") as f:
        runs = list(csv.DictReader(f, delimiter="\t"))
    with (base / "PRJNA681060.csv").open(encoding="utf8") as f:
        ncbi = list(csv.DictReader(f))
    assert len(runs) == len(ncbi) == 180
    assert {(v["run_accession"], v["sample_accession"], v["library_name"]) for v in runs} == {
        (v["Run"], v["BioSample"], v["LibraryName"]) for v in ncbi
    }
    samples = {
        r.get("accession"): {a.get("attribute_name"): a.text for a in r.iter("Attribute")}
        for n in [0, 90]
        for r in ET.parse(base / f"bios{n}.xml").getroot().findall("BioSample")
    }
    assert len(samples) == 180 and samples.keys() == {v["sample_accession"] for v in runs}
    humans = [
        v for v in runs if samples[v["sample_accession"]]["isolation_source"] == "Homo sapiens"
    ]
    assert len(humans) == 16 and all(
        v["sample_alias"] == samples[v["sample_accession"]]["source_material_id"] for v in humans
    )
    n = [sum(v["sample_alias"].startswith(k) for v in humans) for k in ("HuNor", "HuTu", "HuMet")]
    assert n == [5, 8, 3]
    save(
        "stages",
        "tissue Methods_e4 Figure_7A S7L_archive",
        [
            (s, k, len(g), m)
            for s, k, g, m in zip(("normal", "tumor", "node"), (6, 11, 4), human_dots()[2:], n)
        ],
    )


def blank_check():
    # Page e7. A plug-in binomial tail, conditional on masks and no smoothing.
    # k = 4 displayed EBC, 11 project EBC, 16 project EBC + NTC.
    # Hypothetical comparators only. Membership in the fitted control set is unknown.
    with (base / "PRJNA681060.tsv").open(encoding="utf8") as f:
        aliases = [v["sample_alias"] for v in csv.DictReader(f, delimiter="\t")]
    assert sum("_EBC" in v for v in aliases) == 11
    assert sum("_NTC" in v for v in aliases) == 5
    out = []
    n = 16
    for k in [4, 11, 16]:
        for x in range(1, n + 1):
            plugin = st.binom.sf(x - 1, n, 0 / k)
            fixed = st.fisher_exact([[x, n - x], [0, k]], alternative="greater").pvalue
            assert plugin == 0
            out.append([n, k, x, 0, plugin, fixed, 0.9**k * (1 - 0.9**n)])
    save(
        "blank_check",
        "samples blanks sample_hits blank_hits plugin_p Fisher_greater_p prob_zero_vs_any_at_equal_10pct",
        out,
    )


def human_dots():
    dots = [
        v
        for v in drawing(14)
        if v.fill and v.path == "cccc" and 2.3 < v.w < 2.32 and 2.3 < v.h < 2.32
    ]
    groups = [
        np.array([v.y for v in dots if abs(v.x - x) < 8.4]) for x in (129, 146, 163, 180, 197)
    ]
    assert list(map(len, groups)) == [17, 9, 6, 11, 4]
    return groups


def exact_rank(a, b):
    # Enumerate ranks conditional on plotted values. Doubled shorter tail.
    n = len(a)
    ranks = st.rankdata(np.r_[a, b])
    observed = sum(ranks[:n])
    scores = [sum(v) for v in combinations(ranks, n)]
    return min(
        1.0,
        2
        * min(sum(y >= observed for y in scores), sum(y <= observed for y in scores))
        / len(scores),
    )


def human():
    _, e, n, t, nodes = human_dots()
    rows = []
    for lab, a, b in [
        ("EBC_normal", e, n),
        ("EBC_tumor", e, t),
        ("EBC_node", e, nodes),
        ("normal_tumor", n, t),
    ]:
        # Stress one nearly tied cross-group pair in either direction.
        runs = [exact_rank(a + offset, b) for offset in [-0.01, 0, 0.01]]
        rows.append([lab, len(a), len(b), runs[1], min(runs), max(runs)])
    save("quantity", "comparison n1 n2 rank_p min_p max_p", rows)
    # 7D. Read only ordering, with ties possible within a group. See the annotated order in README.
    normal = [4, 5.6, 5.7, 6.4, 6.6]
    tumor = [0.2, 0.5, 0.6, 1.6, 1.9, 2.1, 5.9, 6.2]
    node = [1.4, 2.0, 2.9]
    tests = [exact_rank(normal, g) for g in [tumor, node]]
    holm = min(1.0, min(tests) * 2)
    save(
        "diversity",
        "contrast n_normal n_other rank_p Holm_two min_p_if_fully_paired",
        [
            (label, 5, len(g), test, max(holm, test), 2 / 2 ** min(5, len(g)))
            for label, g, test in zip(("tumor", "node"), (tumor, node), tests)
        ],
    )


def mouse_correlations():
    out = []
    counts = []
    for name, zero, unit in [("tissue", 369.33, 21.01), ("intracellular", 461.18, 15.755)]:
        a = [
            (o.x, (zero - o.y) * 50 / unit)
            for o in window(7, 120, zero - 65, 215, zero + 1)
            if o.fill and o.path == "cccc" and abs(o.w - 2.52) < 0.04
        ]
        x, y = np.array(a).T
        assert len(x) == 14 and max(abs(y - np.rint(y))) < 0.1
        # x is an affine rescaling of the printed log axis. Pearson r is unchanged.
        y = np.rint(y).astype(int)
        counts.append(sorted(y))
        r, p = st.pearsonr(x, y)
        omit = [st.pearsonr(np.delete(x, j), np.delete(y, j)).pvalue for j in range(14)]
        out.append([name, len(y), r * r, p, min(omit), max(omit), st.spearmanr(x, y).statistic])
    assert set(counts[0]) - set(counts[1]) == {68} and set(counts[1]) - set(counts[0]) == {109}
    save("correlations", "panel n r2 p omit_min_p omit_max_p spearman_rho", out)
    # Sorted marginal ranks do not pair the mice.
    save(
        "margins",
        "rank tissue_lung_count intracellular_lung_count",
        [(i + 1, *r) for i, r in enumerate(zip(*counts))],
    )


def marks(box, width, centers):
    # Colored markers often repeat as multiple paths. Count distinct centers once.
    pts = sorted(
        {
            (round(o.x, 3), round(o.y, 3))
            for o in window(7, *box)
            if o.fill and abs(o.w - width) < 0.015 and abs(o.h - width) < 0.015
        }
    )
    return [
        np.array([y for x, y in pts if np.argmin(np.abs(np.array(centers) - x)) == k])
        for k in range(len(centers))
    ]


def mouse_endpoints():
    D = marks((401, 184, 507, 265), 2.75, [415, 440, 466, 492])
    F = marks((260, 393, 371, 463), 2.29, [280, 301, 322, 344])
    G = marks((405, 390, 501, 463), 2.29, [416, 438, 459, 481])
    J = marks((392, 495, 508, 570), 2.06, [404, 424, 471, 491])
    D = [(262.57 - v) * 25 / (262.57 - 193.83) for v in D]
    # Separate calibrations on either side of the axis breaks.
    F = [
        np.rint(np.where(v > 431, (460.54 - v) * 60 / 21.39, 200 + (423.10 - v) * 400 / 20.43))
        for v in F
    ]
    G = [
        np.rint(np.where(v > 405, (460.07 - v) * 50 / 21.25, 200 + (402.63 - v) * 20 / 8.45))
        for v in G
    ]
    assert [len(y) for y in D + F + G + J] == [
        30,
        13,
        10,
        11,
        29,
        13,
        10,
        16,
        9,
        10,
        10,
        10,
        6,
        8,
        6,
        8,
    ]
    rows = []
    for j, b in enumerate(D[1:]):
        a = D[0]
        test = st.ttest_ind(b, a)
        low, high = test.confidence_interval()
        rows.append([j + 2, len(a), len(b), a.mean(), b.mean(), test.pvalue, low, high])
    save(
        "weights",
        "group_left_to_right n_control n_group control_g group_g pooled_p difference_low_g difference_high_g",
        rows,
    )
    out = []
    for panel, groups in [("3F", F), ("3G", G)]:
        a = groups[0]
        p = [st.mannwhitneyu(a, b, method="asymptotic").pvalue for b in groups[1:]]
        order = np.argsort(p)
        holm = np.zeros(3)
        holm[order] = np.minimum(1, np.maximum.accumulate(np.array(p)[order] * np.arange(3, 0, -1)))
        for j, b in enumerate(groups[1:]):
            out.append(
                [
                    panel,
                    j + 2,
                    len(a),
                    len(b),
                    a.mean(),
                    b.mean(),
                    np.median(a),
                    np.median(b),
                    a.mean() / b.mean(),
                    np.delete(a, a.argmax()).mean() / b.mean(),
                    p[j],
                    holm[j],
                ]
            )
    save(
        "lung",
        "panel group_left_to_right n_control n_group control_mean group_mean control_median group_median mean_ratio ratio_omit_top_control rank_p Holm_three",
        out,
    )
    # Changes of affine scale do not change these two-sided tests.
    save(
        "small_groups",
        "panel outcome n1 n2 pooled_p Welch_p exact_rank_p",
        [
            (
                "3J",
                label,
                len(u),
                len(v),
                st.ttest_ind(u, v).pvalue,
                st.ttest_ind(u, v, equal_var=False).pvalue,
                exact_rank(u, v),
            )
            for label, u, v in [("weight", *J[:2]), ("lung", *J[2:])]
        ],
    )


if __name__ == "__main__":
    workbooks()
    profiles()
    volcano()
    archive()
    blank_check()
    human()
    mouse_correlations()
    mouse_endpoints()
