"""Read Lawrence et al. (Nature 2013) archived XLS and emit JSON on stdout.

Python 3, xlrd 2 and numpy. Usage: python gp8workbook.py NIHMS471461-supplement-3.xls
No downloaded software is executed. No files, network access or other data
apart from the indicated public workbook are used by the calculations.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import re
from statistics import median

import numpy as np
import xlrd

EXPECTED = "f2a0052a775ba762b6f6b87b12d8abf32f8e47c1a74da696ba3a0e343ef7948d"


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(format(x, ".10g"))
    if isinstance(x, np.integer):
        return int(x)
    return x


def between_fraction(counts, groups, offset):
    # Within-type residual sum of squares vs a constant model.
    data = defaultdict(list)
    for n, g in zip(counts, groups):
        if n + offset > 0:
            data[g].append(math.log10(n + offset))

    def ss(y):
        avg = sum(y) / len(y)
        return sum((z - avg) ** 2 for z in y)

    all_y = [z for values in data.values() for z in values]
    return 1 - sum(ss(y) for y in data.values()) / ss(all_y)


def coding(s2):
    rows = s2[1:]
    assert len({r[1] for r in rows}) == len(rows)
    counts = [int(r[3]) for r in rows]
    assert all(r[3] == n and min(r[5:]) >= 0 for r, n in zip(rows, counts))
    # E gives events per bp, D gives the coding count. Infer a common
    # nominal denominator to the nearest megabase from nonzero pairs.
    mb = round(median(r[3] / r[4] for r in rows if r[4] > 0) / 1e6)
    groups = [r[0] for r in rows]
    summary = {}
    for g in sorted(set(groups)):
        sub = [r for r in rows if r[0] == g]
        x = [int(r[3]) for r in sub]
        positive = [v for v in x if v > 0]
        summary[g] = dict(
            n=len(x),
            datatype=Counter(r[2] for r in sub),
            events=sum(x),
            zero=len(x) - len(positive),
            median=median(x),
            median_per_Mb=median(x) / mb,
            median_per_Mb_excluding_zeros=median(positive) / mb,
            min_positive=min(positive),
            maximum=max(x),
            individual_positive_fold=max(x) / min(positive),
        )
    med = {g: d["median"] for g, d in summary.items()}
    med_pos = [d["median_per_Mb_excluding_zeros"] for d in summary.values()]
    # A nonempty positive median of integer counts is at least half a
    # count. For any subclass its median cannot exceed the all-class median
    # of the same specimens. With variable denominators, multiply this
    # upper bound by max(denominator)/min(denominator).
    bound = max(med.values()) / 0.5
    return dict(
        samples=len(rows),
        types=len(summary),
        datatype=Counter(r[2] for r in rows),
        types_with_genomes=len({r[0] for r in rows if r[2] == "genome"}),
        coding_counts=sum(counts),
        median_count=median(counts),
        mean_per_Mb=sum(counts) / len(counts) / mb,
        n_zero=counts.count(0),
        six_class_mismatches=sum(sum(r[5:]) != r[3] for r in rows),
        implied_common_Mb=mb,
        max_count_residual=max(abs(r[4] * mb * 1e6 - r[3]) for r in rows),
        low_type=min(med, key=med.get),
        high_type=max(med, key=med.get),
        median_fold=max(med.values()) / min(med.values()),
        positive_only_median_fold=max(med_pos) / min(med_pos),
        positive_individual_fold=max(counts) / min(v for v in counts if v > 0),
        log_rate_R2_by_type={str(z): between_fraction(counts, groups, z) for z in (0, 0.5, 1)},
        positive_subclass_median_fold_ceiling_if_common_Mb=bound,
        min_denominator_fold_to_exceed_1000_must_exceed=1000 / bound,
        by_type=summary,
    )


def compare(s2, s3, mb):
    by_id = {r[1]: (i, r) for i, r in enumerate(s2[1:], 2)}
    contexts = defaultdict(list)
    classes = []
    # Canonicalize the central reference to C or T as in S2. Collapse
    # the three alternative bases only when counting covered sites.
    tr = str.maketrans("ACGT", "TGCA")
    labels = s3[1][2:]
    for label, coverage in zip(labels, s3[0][2:]):
        src, alt = label.split("to")
        assert src[::2] == alt[::2] and src[1] != alt[1]
        if src[1] in "AG":
            src, alt = src.translate(tr)[::-1], alt.translate(tr)[::-1]
        contexts[src].append((alt[1], int(coverage)))
        classes.append(s2[0][5:].index("n_" + src[1] + "to" + alt[1]))
    assert len(contexts) == 32 and len(set(labels)) == 96
    assert all(
        len(set(a for a, _ in v)) == 3 and len(set(b for _, b in v)) == 1
        for v in contexts.values()
    )
    bp = sum(v[0][1] for v in contexts.values())
    assert set(Counter(classes).values()) == {16} and len(set(classes)) == 6

    matched = set()
    pairs = []
    s3counts = []
    delta = []
    for ix, row in enumerate(s3[2:], 3):
        sid = row[1]
        sy, other = by_id[sid]
        assert other[0] == row[0] and sid not in matched
        matched.add(sid)
        totals = [0] * 6
        for k, val in zip(classes, row[2:]):
            assert val >= 0 and val == int(val)
            totals[k] += int(val)
        s3counts.append(sum(totals))
        delta.append([v - int(z) for v, z in zip(totals, other[5:])])
        pairs.append(
            dict(

                S2_row=sy,
                S3_row=ix,
                S2=int(other[3]),
                S3=sum(totals),
                change=sum(totals) - int(other[3]),
            )
        )
    need = {r[1] for r in s2[1:] if r[3] >= 10}
    change = [r["change"] for r in pairs]
    a, b = sum(r["S2"] for r in pairs), sum(s3counts)
    return dict(
        n_S2_at_least_10=len(need),
        n_S3=len(matched),
        S3_at_least_10=sum(n >= 10 for n in s3counts),
        S3_min_count=min(s3counts),
        eligible_S2_absent_in_S3=len(need - matched),
        S3_below_10_in_S2=len(matched - need),
        matched_S2_sum=a,
        S3_sum=b,
        change=b - a,
        S3_higher=sum(z > 0 for z in change),
        equal=change.count(0),
        S3_lower=sum(z < 0 for z in change),
        six_categories_identical=sum(not any(row) for row in delta),
        any_category_lower=sum(min(row) < 0 for row in delta),
        change_by_class=dict(zip(s2[0][5:], map(sum, zip(*delta)))),
        contexts=len(contexts),
        average_covered_bp_once=bp,
        matched_event_ratio=b / a,
        nominal_coverage_ratio=bp / (mb * 1e6),
        examples=[
            max((r for r in pairs if r["S2"] < 10), key=lambda v: v["change"]),
            min(pairs, key=lambda v: v["change"]),
            max(pairs, key=lambda v: v["change"]),
        ],
    )


def associations(s4, s5, s6):
    # 0-based column numbers preserve the sheet layout except for the text field.
    table = np.asarray([[0] + r[1:] for r in s5[1:]], dtype=float)
    y = np.log10(table[:, 6])
    out = dict(
        S4_windows=len(s4) - 1,
        S5_genes=len(table),
        S5_replication_time_missing=np.isnan(table[:, 5]).sum(),
        S5_zero_expression=(table[:, 4] == 0).sum(),
        median_rate_per_bp=np.median(table[:, 6]),
        median_log10_per_bp=np.median(y),
        median_log10_per_Mb=np.median(y) + 6,
    )
    x = table.copy()
    x[:, 4] = np.log2(np.where(table[:, 4] > 0, table[:, 4], np.nan))
    estimates = {}
    # S6 Excel row, S5 zero-based column. S6 has additional technical
    # covariates whose raw values are not in S5.
    for row, col in [
        (6, 4),
        (7, 5),
        (8, 8),
        (9, 7),
        (10, 9),
        (19, 10),
        (22, 11),
        (23, 12),
        (24, 13),
        (28, 14),
        (30, 15),
    ]:
        ok = np.isfinite(x[:, col])
        r = np.corrcoef(x[ok, col], y[ok])[0, 1]
        vals = dict(n=ok.sum(), Pearson=r, S6=s6[row - 1][1])
        if col in (4, 5, 8, 10, 14, 15):
            slope, intercept = np.polyfit(x[ok, col], y[ok], 1)
            vals.update(slope_per_bp_log10=slope, intercept_per_bp_log10=intercept)
        estimates[s5[0][col]] = vals
    out["single"] = estimates
    multiple = {}
    for i in range(2, 6):
        cols = [5, 4, 8, 7, 9][:i]
        ok = np.isfinite(x[:, cols]).all(axis=1)
        X = np.column_stack([np.ones(ok.sum()), x[ok][:, cols]])
        Y = y[ok]
        fitted = X @ np.linalg.lstsq(X, Y, rcond=None)[0]
        multiple[s6[i + 10][0]] = dict(
            n=ok.sum(), Pearson=np.corrcoef(fitted, Y)[0, 1], S6=s6[i + 10][1]
        )
    out["multiple_in_sample"] = multiple
    ratios = {}
    for key, col, fraction in [
        ("expression_low_over_high_1pct", 4, 0.01),
        ("replication_late_over_early_1pct", 5, 0.01),
        ("replication_late_over_early_10pct", 5, 0.1),
    ]:
        lo, hi = np.nanquantile(table[:, col], [fraction, 1 - fraction])
        left = table[table[:, col] <= lo, 6]
        right = table[table[:, col] >= hi, 6]
        a, b = (left, right) if col == 4 else (right, left)
        ratios[key] = dict(numerator_n=len(a), denominator_n=len(b), fold=a.mean() / b.mean())
    out["extreme_groups_including_ties"] = ratios
    return out


def one_sided_hypergeom(n, successes, drawn, observed):
    # Hypergeometric right tail under a descriptive uniform-subset reference.
    # Genes may be correlated, so this is not calibrated for regional clustering.
    denominator = math.comb(n, drawn)
    numerator = sum(
        math.comb(successes, k) * math.comb(n - successes, drawn - k)
        for k in range(observed, min(drawn, successes) + 1)
    )
    return numerator / denominator


def regional_checks(s1, s4, s5):
    # Match each gene by chromosome and its first and last S4 windows.
    starts = {(r[0], int(r[1])) for r in s4[1:]}
    assert all(r[2] - r[1] + 1 == 100000 for r in s4[1:])

    def window(x):
        return 1 + 100000 * ((int(x) - 1) // 100000)

    profiles = defaultdict(list)
    for ix, r in enumerate(s5[1:], 2):
        c = int(r[1])
        lo, hi = window(r[2]), window(r[3])
        assert (c, lo) in starts and (c, hi) in starts
        profiles[(c, lo, hi)].append((ix, r))
    mismatches = sum(len({tuple(r[4:7]) for _, r in block}) > 1 for block in profiles.values())
    assert mismatches == 0
    by_interval = np.array([block[0][1][4:7] for block in profiles.values()], dtype=float)
    ok = np.isfinite(by_interval[:, 1])
    pos = by_interval[:, 0] > 0
    y = np.log10(by_interval[:, 2])
    expression_r = np.corrcoef(np.log2(by_interval[pos, 0]), y[pos])[0, 1]
    timing_r = np.corrcoef(by_interval[ok, 1], y[ok])[0, 1]

    def receptor(symbol):
        return bool(re.match("^OR[0-9]", symbol))

    or_bins = {key for key, block in profiles.items() if any(receptor(r[0]) for _, r in block)}
    example = profiles[(11, 4900001, 4900001)]
    S1 = {g for row in s1 for g in row if g}
    S5 = {r[0] for r in s5[1:]}
    assert len(s5) - 1 == len(S5)
    S1_or = {g for g in S1 if receptor(g)}
    S1_other = S1 - S1_or
    longest = {r[0] for r in s5[1:] if r[3] - r[2] + 1 > 1000000}
    matched = S1 & S5
    return dict(
        endpoint_window_triples=len(profiles),
        shared_triples=sum(len(v) > 1 for v in profiles.values()),
        genes_in_shared_triples=sum(len(v) for v in profiles.values() if len(v) > 1),
        triples_disagreeing_in_S5_E_to_G=mismatches,
        unique_E_to_G=len({tuple(r[4:7]) for r in s5[1:]}),
        correlations_one_weight_per_triple=dict(
            log_expression_R=expression_r,
            expression_n=pos.sum(),
            replication_time_R=timing_r,
            replication_time_n=ok.sum(),
        ),
        chr11_4900001_5000000=dict(
            Excel_rows=[i for i, _ in example],
            symbols=[r[0] for _, r in example],
            E_to_G=example[0][1][4:7],
        ),
        S5_OR_symbols=sum(receptor(g) for g in S5),
        S5_OR_endpoint_triples=len(or_bins),
        S1_OR_missing=len(S1_or - S5),
        S1_other_missing=len(S1_other - S5),
        S1_OR=len(S1_or),
        S1_other=len(S1_other),
        S1_matched=len(matched),
        S5_over_1Mb_genes=len(longest),
        S5_over_1Mb_in_S1=sorted(longest & matched),
        S5_over_1Mb_right_tail_uniform_reference=one_sided_hypergeom(
            len(S5), len(longest), len(matched), len(longest & matched)
        ),
        selected_spans_bp={
            r[0]: int(r[3] - r[2] + 1) for r in s5[1:] if r[0] in ("CNTNAP2", "CNTNAP4", "CNTNAP5")
        },
    )


def indicators(w, s1, s5, s7a, s7b):
    genes = set()
    red = set()
    t1 = w.sheet_by_name("Table S1")
    for i, row in enumerate(s1):
        for j, symbol in enumerate(row):
            if not symbol:
                continue
            assert symbol not in genes
            genes.add(symbol)
            font = w.font_list[w.xf_list[t1.cell_xf_index(i, j)].font_index]
            if w.colour_map.get(font.colour_index) == (255, 0, 0):
                red.add(symbol)
    cov = {r[0] for r in s5[1:]}
    assert s7a[8] == s7b[8] and s7a[3] == s7b[3]
    assert [r[1] for r in s7a[10:]] == [r[1] for r in s7b[10:]]
    ids = [r[1] for r in s7b[10:]]
    assert len(set(ids)) == len(ids)

    def calls(method, threshold=0.10):
        return {r[1] for r in s7b[10:] if r[method + 2] < threshold}

    counts = []
    for k in range(1, 12):
        a = calls(k)
        data = [(p[k + 2], q[k + 2]) for p, q in zip(s7a[10:], s7b[10:])]
        assert all(0 <= p <= q <= 1 for p, q in data)
        assert all(q1 <= q2 for p1, q1 in data for p2, q2 in data if p1 < p2)
        counts.append(
            dict(
                method=k,
                label=s7b[3][k + 2],
                reported_total=int(s7b[8][k + 2]),
                panel_below_10pct=len(a),
                panel_below_5pct=len(calls(k, 0.05)),
                panel_equal_10pct=[v for v, (_, q) in zip(ids, data) if q == 0.1],
            )
        )
    cv = calls(7)
    cv_rows = sorted(
        [
            dict(symbol=p[1], p=p[9], q=q[9], q_with_technical=q[10], q_pooled=q[11])
            for p, q in zip(s7a[10:], s7b[10:])
            if p[1] in cv
        ],
        key=lambda row: row["p"],
    )
    # If all reported hits are present, the final significant rank r
    # has q=m*p/r under BH. A smaller value from a later rank would
    # make that later rank significant too. Allow half the last shown
    # digit for each of the final p and q values in this workbook.
    last = cv_rows[-1]
    assert len(cv_rows) == s7b[8][9] and last["p"] == 4.6e-5 and last["q"] == 0.076
    rank = len(cv_rows)
    p, q = last["p"], last["q"]
    bound = dict(
        rank=rank,
        low_if_nearest_rounding=math.ceil(rank * (q - 0.0005) / (p + 0.5e-6)),
        high_if_nearest_rounding=math.floor(rank * (q + 0.0005) / (p - 0.5e-6)),
        q_using_18000_and_printed_p=18000 * p / rank,
    )
    return dict(
        S1_genes=len(genes),
        S1_red=len(red),
        S1_red_exactly_OR_digits=(red == {s for s in genes if re.match("^OR[0-9]", s)}),
        S1_symbols_missing_in_S5=len(genes - cov),
        S7_symbols_missing_in_S5=sorted(set(ids) - cov),
        indicators=len(ids),
        methods=counts,
        MutSig1_disagreement_with_S1=sorted(calls(1) ^ (set(ids) & genes)),
        CV_at_10pct=cv_rows,
        CV_outside_S1=sorted(cv - genes),
        CV_lost_at_5pct=sorted(cv - calls(7, 0.05)),
        CV_lost_adding_technical=sorted(cv - calls(8)),
        CV_gained_adding_technical=sorted(calls(8) - cv),
        overlap_5pct_CV_and_10pct_technical=sorted(calls(7, 0.05) & calls(8)),
        overlap_10pct_technical_and_pooled=sorted(calls(8) & calls(9)),
        BH_family_constraint=bound,
    )


def lawrence_pmf(k, n, x, m):
    """Exact S3 p. 25 H(k,n,x,m) for nonnegative integer counts.
    Beta-binomial with a=x+1, b=m-x+1, via binomial coefficients.
    """
    assert 0 <= k <= n and 0 <= x <= m
    return Fraction(math.comb(k + x, k) * math.comb(n - k + m - x, n - k), math.comb(n + m + 1, n))


def coverage_fields(s1, s4, s5, s7a, s7b):
    """Completeness of the three named S3 covariates under exact symbol matches."""
    by_gene = {r[0]: r for r in s5[1:]}
    full = {g for g, r in by_gene.items() if all(math.isfinite(float(r[i])) for i in (4, 5, 8))}
    baseline = {g for row in s1 for g in row if g}
    indicators = {r[1] for r in s7b[10:]}
    calls = {r[1] for r in s7b[10:] if r[9] < 0.1}
    chrom23 = [r for r in s5[1:] if r[1] == 23]
    windows = [r for r in s4[1:] if r[0] == 23]
    incomplete = {r[0]: (idx, r) for idx, r in enumerate(s5[1:], 2) if r[0] in indicators - full}
    examples = []
    for i, (p, q) in enumerate(zip(s7a, s7b), 1):
        if q[1] in incomplete:
            ix, r = incomplete[q[1]]
            examples.append(
                dict(symbol=q[1], S5_row=ix, S7_row=i, timing=r[5], p_cv=p[9], q_cv=q[9])
            )
    return dict(
        S5_complete=len(full),
        S5_missing_HiC=sum(r[8] == "NaN" for r in by_gene.values()),
        S5_chr23=len(chrom23),
        S5_chr23_missing_timing=sum(r[5] == "NaN" for r in chrom23),
        S4_chr23=len(windows),
        S4_chr23_missing_timing=sum(r[3] == "NaN" for r in windows),
        S1_complete=len(baseline & full),
        S7_complete=len(indicators & full),
        CV_significant_complete=len(calls & full),
        incomplete_exact_symbol_examples=examples,
    )


def seven_state_audit():
    """Check the p. 28 degree law by direct enumeration before testing p. 29.

    This small arithmetic example illustrates ordering at the point where the
    seven marginal distributions enter p. 28. No observed cases are assumed.
    """
    ids = range(1, 8)
    # Use two trials and synthetic background counts 0/98 ... 6/98.
    margins = {i: [lawrence_pmf(k, 2, i - 1, 98) for k in range(3)] for i in ids}
    assert all(sum(v) == 1 for v in margins.values())
    order = sorted(ids, key=lambda i: margins[i][1], reverse=True)
    prob = {rank: margins[category] for rank, category in enumerate(order, 1)}

    def empty(lo, hi):
        return math.prod(prob[j][0] for j in range(lo, hi + 1))

    def printed(a, b):
        if b > a:
            return 0
        if a == 0:
            return empty(1, 7)
        higher = empty(a + 1, 7)
        if b == 0:
            return prob[a][1] * empty(1, a - 1) * higher
        if a == b:
            return prob[a][2] * higher
        return prob[a][1] * (prob[b][1] + prob[b][2]) * empty(b + 1, a - 1) * higher

    # Each entry is 0, 1 or at least 2. Two copies suffice to recover
    # the highest two occupied ranks. An unfilled position has rank 0.
    by_pair = defaultdict(Fraction)
    for configuration in product(range(3), repeat=7):
        mass = math.prod(prob[i][configuration[i - 1]] for i in ids)
        ranks = [i for i in ids for _ in range(configuration[i - 1])]
        pair = tuple(sorted(ranks + [0, 0], reverse=True)[:2])
        by_pair[pair] += mass
    pairs = list(product(range(8), repeat=2))
    assert all(printed(*ij) == by_pair[ij] for ij in pairs)
    weights = [printed(*ij) for ij in pairs]
    assert sum(weights) == 1 and math.prod(weights) == 0
    return dict(
        constructed_input="N1=2, n2=category-1, N2=98 for categories 1 to 7",
        category_order_low_to_high_priority=order,
        category_7_priority_rank=order.index(7) + 1,
        category_at_rank_7=order[-1],
        assignments_checked=3**7,
        pairs_checked=len(pairs),
        impossible_pairs=weights.count(0),
        discrepancies_p28=0,
        total_p28=str(sum(weights)),
        mass_under_literal_p29_convolution=str(math.prod(weights)),
        mass_omitting_impossible_pairs=float(math.prod(v for v in weights if v)),
    )


def mathematical_checks():
    """Constructed examples for the printed equations, never empirical estimates."""
    comparisons = []
    for k, n, x, m in [(0, 1, 0, 100), (1, 1, 0, 100), (0, 100, 0, 10000), (5, 10000, 0, 10000)]:
        mass = lawrence_pmf(k, n, x, m)
        cdf = sum(lawrence_pmf(i, n, x, m) for i in range(k + 1))
        printed = 2 * min(cdf, 1 - cdf)
        inclusive = min(1, 2 * min(cdf, 1 - cdf + mass))
        comparisons.append(
            dict(
                observation=[k, n],
                reference=[x, m],
                prob_at_k=str(mass),
                CDF=str(cdf),
                Q_printed=float(printed),
                Q_equal_tails_including_k=float(inclusive),
                passes_printed=printed >= Fraction(1, 20),
                passes_inclusive=inclusive >= Fraction(1, 20),
            )
        )
    assert not any(row["passes_printed"] for row in comparisons)
    assert [row["passes_inclusive"] for row in comparisons] == [True, False, True, True]
    # One category, N1=2, x=1, X=2. Four degree pairs appear in the
    # Cartesian product. (0,1) is impossible by the table on p. 28.
    states = [lawrence_pmf(i, 2, 1, 2) for i in range(3)]
    assert states == [Fraction(3, 10), Fraction(2, 5), Fraction(3, 10)]
    mixture = sum(states)
    # Total finite mass of a convolution equals product of input masses.
    positive_only = math.prod(states)
    all_terms = positive_only * Fraction(0)
    assert mixture == 1 and all_terms == 0 and positive_only == Fraction(9, 250)
    return dict(
        p25_constructed_discrete_tails=comparisons,
        p28_p29_seven_categories=seven_state_audit(),
        p29_constructed_one_category=dict(
            N1=2,
            n2=1,
            N2=2,
            probabilities=dict(zip(["0,0", "1,0", "1,1", "0,1"], map(str, states + [0]))),
            printed_convolution_mass=str(all_terms),
            convolution_mass_omitting_impossible=str(positive_only),
            within_patient_mixture_mass=str(mixture),
            across_two_independent_mixtures_mass=str(mixture * mixture),
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    b = parser.parse_args().workbook.read_bytes()
    digest = sha256(b).hexdigest()
    if digest != EXPECTED:
        raise ValueError("Different XLS bytes. Check the archived version and column definitions.")
    with xlrd.open_workbook(file_contents=b, on_demand=True, formatting_info=True) as w:

        def read(label):
            sheet = w.sheet_by_name("Table S" + label)
            rows = [sheet.row_values(i) for i in range(sheet.nrows)]
            # Formatting extends beyond the final populated row of S5.
            while rows and all(v == "" for v in rows[-1]):
                rows.pop()
            return rows

        s1, s2, s3, s4, s5, s6, s7a, s7b = map(read, ["1", "2", "3", "4", "5", "6", "7a", "7b"])
        a = coding(s2)
        results = dict(
            sha256=digest,
            S2=a,
            S2_S3=compare(s2, s3, a["implied_common_Mb"]),
            S4_S5_S6=associations(s4, s5, s6),
            S1_S7=indicators(w, s1, s5, s7a, s7b),
            S1_S4_S5=regional_checks(s1, s4, s5),
            S3_coverage_fields=coverage_fields(s1, s4, s5, s7a, s7b),
            formula_illustrations=mathematical_checks(),
        )
    print(json.dumps(clean(results), indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
