"""Independent verification of reviews/pmid-24024839/r3l1c7-1 from primary sources.

Usage:
    python -I recheck.py <path-to-douil13> > recheck-results.txt
"""
from collections import Counter
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP
from html.parser import HTMLParser
from itertools import product
import json
from math import comb, exp, log, sqrt
from pathlib import Path
import re
import sys

import fitz
from scipy import stats


ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("douil13")


def page_text(filename: str, page_1based: int) -> str:
    with fitz.open(ROOT / filename) as doc:
        return " ".join(doc[page_1based - 1].get_text().split())


def round_pct_half_up(k: int, n: int) -> int:
    return (200 * k + n) // (2 * n)


def round_pct_half_even(k: int, n: int) -> int:
    val = (Decimal(100) * Decimal(k)) / Decimal(n)
    return int(val.quantize(Decimal("1"), rounding=ROUND_HALF_EVEN))


def clopper_pearson_pct(k: int, n: int) -> tuple[float, float]:
    ci = stats.binomtest(k, n).proportion_ci(0.95, method="exact")
    return (100.0 * float(ci.low), 100.0 * float(ci.high))


def exact_fisher_2x2(a: int, n: int, b: int, m: int) -> dict:
    total_events = a + b
    lo = max(0, total_events - m)
    hi = min(n, total_events)
    weights = [comb(n, i) * comb(m, total_events - i) for i in range(lo, hi + 1)]
    denom = comb(n + m, total_events)
    assert sum(weights) == denom
    obs_w = comb(n, a) * comb(m, b)
    p_exact = sum(w for w in weights if w <= obs_w) / denom
    p_scipy = float(stats.fisher_exact([[a, n - a], [b, m - b]]).pvalue)
    assert abs(p_exact - p_scipy) < 1e-11
    return {
        "counts": [a, n, b, m],
        "rates_pct": [round(100.0 * a / n, 6), round(100.0 * b / m, 6)],
        "diff_pct_pts": round(100.0 * (a / n - b / m), 6),
        "p_two_sided": p_exact,
    }


def wald_hr_test(hr: float, lo: float, hi: float) -> dict:
    z975 = float(stats.norm.ppf(0.975))
    se = log(hi / lo) / (2.0 * z975)
    z_val = abs(log(hr)) / se
    p_val = float(2.0 * stats.norm.sf(z_val))
    return {"hr": hr, "ci": [lo, hi], "se_log_hr": se, "p_two_sided": p_val}


def wald_interaction_test(
    g1: tuple[float, float, float], g2: tuple[float, float, float]
) -> dict:
    z975 = float(stats.norm.ppf(0.975))
    w1 = wald_hr_test(*g1)
    w2 = wald_hr_test(*g2)
    beta = log(g1[0] / g2[0])
    se = sqrt(w1["se_log_hr"] ** 2 + w2["se_log_hr"] ** 2)
    p_val = float(2.0 * stats.norm.sf(abs(beta) / se))
    return {
        "ratio_of_hrs": exp(beta),
        "ci_95": [exp(beta - z975 * se), exp(beta + z975 * se)],
        "se_log_ratio": se,
        "p_two_sided": p_val,
    }


class PlainHTML(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.chunks: list[str] = []

    def handle_data(self, data: str) -> None:
        self.chunks.append(data)


def main() -> None:
    out: dict = {}

    # 1. Parse Douillard et al. 2013 main article + appendix (39 pages)
    with fitz.open(ROOT / "NEJMoa1305275-combined.pdf") as doc:
        assert len(doc) == 39
        pages = [" ".join(p.get_text().replace("\xad", "").split()) for p in doc]

    assert "BRAF mutations were associated with" in pages[8]
    assert (
        "among patients without KRAS mutations in exon 2 and among those with NRAS mutations in exon 3."
        in pages[8]
    )

    # Parse all 641 rows of Supplement Table S1 (PDF pages 24..37, 0-based 23..36)
    s1_records: list[tuple[int, list[str]]] = []
    for idx in range(23, 37):
        toks = pages[idx].replace("†", "").replace(", ", ",").split()[1:]
        if idx == 23:
            toks = toks[toks.index("1") :]
        if idx == 36:
            toks = toks[: toks.index("641") + 8]
        assert len(toks) % 8 == 0
        for pos in range(0, len(toks), 8):
            pid = int(toks[pos])
            assert pid == len(s1_records) + 1 and toks[pos + 1] == "WT"
            s1_records.append((pid, toks[pos + 2 : pos + 8]))
    assert len(s1_records) == 641

    exon_cols = ["KRAS_ex3", "KRAS_ex4", "NRAS_ex2", "NRAS_ex3", "NRAS_ex4", "BRAF_ex15"]

    def is_mut(cell: str) -> bool:
        return cell not in ("WT", "FAIL")

    def classify_subset(cells: list[str]) -> str:
        if any(is_mut(c) for c in cells):
            return "positive"
        return "unknown" if "FAIL" in cells else "negative"

    exon_margins = {}
    for col_i, col_name in enumerate(exon_cols):
        col_vals = [rec[col_i] for _, rec in s1_records]
        exon_margins[col_name] = [
            sum(v == "WT" for v in col_vals),
            sum(is_mut(v) for v in col_vals),
            sum(v == "FAIL" for v in col_vals),
        ]
    assert list(exon_margins.values()) == [
        [614, 24, 3],
        [584, 36, 21],
        [615, 22, 4],
        [610, 26, 5],
        [629, 0, 12],
        [566, 53, 22],
    ]

    nras3_x_braf = {
        nr: dict(
            Counter(
                classify_subset([rec[5]])
                for _, rec in s1_records
                if classify_subset([rec[3]]) == nr
            )
        )
        for nr in ("negative", "positive", "unknown")
    }
    ras_x_braf = {
        rs: dict(
            Counter(
                classify_subset([rec[5]])
                for _, rec in s1_records
                if classify_subset(rec[:5]) == rs
            )
        )
        for rs in ("negative", "positive", "unknown")
    }
    assert nras3_x_braf["positive"] == {"negative": 26}
    assert all(classify_subset(rec[:5]) == "negative" for _, rec in s1_records if is_mut(rec[5]))

    ras_counts = dict(Counter(classify_subset(rec[:5]) for _, rec in s1_records))
    composite_counts = dict(Counter(classify_subset(rec) for _, rec in s1_records))
    multi_call_rows = [(pid, rec) for pid, rec in s1_records if any("," in c for c in rec)]
    all_fail_ids = [pid for pid, rec in s1_records if all(c == "FAIL" for c in rec)]
    both_definitive = sum(
        classify_subset(rec[:5]) != "unknown" and rec[5] != "FAIL" for _, rec in s1_records
    )
    complete_six = sum("FAIL" not in rec for _, rec in s1_records)

    out["table_s1_verification"] = {
        "rows_parsed": len(s1_records),
        "any_non_fail": 641 - len(all_fail_ids),
        "all_fail_patient_ids": all_fail_ids,
        "multi_call_records": multi_call_rows,
        "total_ras_mutation_calls": sum(
            len(c.split(",")) for _, rec in s1_records for c in rec[:5] if is_mut(c)
        ),
        "exon_margins_WT_Mut_FAIL": exon_margins,
        "nras_exon3_by_braf": nras3_x_braf,
        "expanded_ras_by_braf": ras_x_braf,
        "ras_evaluable_in_641": 641 - ras_counts["unknown"],
        "ras_counts_in_641": ras_counts,
        "composite_ras_or_braf_in_641": composite_counts,
        "complete_all_6_exons": complete_six,
        "both_ras_and_braf_definitive": both_definitive,
        "overall_ras_ascertained_of_1183": [440 + 641 - ras_counts["unknown"], 1183],
        "overall_composite_ascertained_of_1183": [
            440 + 641 - composite_counts["unknown"],
            1183,
        ],
        "both_separately_known_pct_of_1183": round(100.0 * both_definitive / 1183.0, 4),
        "new_ras_denominators_pct": {
            "108/620": round(100.0 * 108 / 620, 4),
            "108/641": round(100.0 * 108 / 641, 4),
            "108/656": round(100.0 * 108 / 656, 4),
        },
        "max_hidden_joint_nras3_braf_under_fail": sum(
            rec[3] != "WT" and rec[5] != "WT" for _, rec in s1_records
        ),
        "max_hidden_joint_any_ras_braf_under_fail": sum(
            "FAIL" in rec
            and classify_subset(rec[:5]) != "negative"
            and classify_subset([rec[5]]) != "negative"
            for _, rec in s1_records
        ),
    }

    # 2. Al-Shamsi et al. 2015 external citation check (1.6 / 10.8)
    al_raw = (ROOT / "alshamsi-2015.html").read_text("utf-8")
    parser = PlainHTML()
    parser.feed(al_raw)
    al_text = " ".join(" ".join(parser.chunks).split())
    ref39 = al_raw.split('id="B39"')[1].split("</li>")[0]
    out["alshamsi_2015_check"] = {
        "repeats_within_nras_exon3_phrase": (
            "among those with NRAS mutations in exon 3" in al_text
        ),
        "ref39_links_douillard_pmid_24024839": (
            "Douillard" in ref39 and "24024839" in ref39
        ),
    }

    # 3. Sample & event reconciliation + 73,500 integer allocation sensitivity (4.2, 4.5, 4.8)
    # Order: [Pmab+FOLFOX4, FOLFOX4 alone]
    n_groups = {
        "kras_ex2_wt": [325, 331],
        "kras_ex2_mt": [221, 219],
        "ras_wt": [259, 253],
        "new_ras_mt": [51, 57],
        "all_ras_mt": [272, 276],
    }
    ev_pfs = {
        "kras_ex2_wt": [199, 215],
        "kras_ex2_mt": [167, 157],
        "ras_wt": [156, 170],
        "new_ras_mt": [38, 35],
        "all_ras_mt": [205, 192],
    }
    ev_os_primary = {
        "kras_ex2_wt": [165, 190],
        "kras_ex2_mt": [152, 142],
        "ras_wt": [128, 148],
        "new_ras_mt": [35, 33],
        "all_ras_mt": [187, 175],
    }
    ev_os_updated = {
        "kras_ex2_wt": [256, 279],
        "kras_ex2_mt": [193, 195],
        "ras_wt": [204, 218],
        "new_ras_mt": [46, 46],
        "all_ras_mt": [239, 241],
    }

    for metric in (n_groups, ev_pfs, ev_os_primary, ev_os_updated):
        assert [
            a + b for a, b in zip(metric["kras_ex2_mt"], metric["new_ras_mt"])
        ] == metric["all_ras_mt"]

    unres_n = [
        a - b - c
        for a, b, c in zip(n_groups["kras_ex2_wt"], n_groups["ras_wt"], n_groups["new_ras_mt"])
    ]
    unres_pfs = [
        a - b - c
        for a, b, c in zip(ev_pfs["kras_ex2_wt"], ev_pfs["ras_wt"], ev_pfs["new_ras_mt"])
    ]
    unres_os1 = [
        a - b - c
        for a, b, c in zip(
            ev_os_primary["kras_ex2_wt"], ev_os_primary["ras_wt"], ev_os_primary["new_ras_mt"]
        )
    ]
    unres_os2 = [
        a - b - c
        for a, b, c in zip(
            ev_os_updated["kras_ex2_wt"], ev_os_updated["ras_wt"], ev_os_updated["new_ras_mt"]
        )
    ]
    assert [unres_n, unres_pfs, unres_os1, unres_os2] == [
        [15, 21],
        [5, 10],
        [2, 9],
        [6, 15],
    ]

    # Partition each arm's unresolved KRAS-exon-2-WT count into:
    # (died by primary OS cut, died between primary and updated OS cut, alive/censored at updated cut)
    strata = [
        [e1, e2 - e1, tot - e2] for tot, e1, e2 in zip(unres_n, unres_os1, unres_os2)
    ]
    assert strata == [[2, 4, 9], [9, 6, 6]]
    alloc_grid = list(product(*(range(c + 1) for arm in strata for c in arm)))
    assert len(alloc_grid) == 73500

    nt0, nc0 = n_groups["new_ras_mt"]
    at0, ac0 = ev_os_primary["new_ras_mt"]
    xt0, xc0 = ev_os_updated["new_ras_mt"]
    d1_vals, d2_vals, flips = [], [], []
    for i, j, k, r, s, z in alloc_grid:
        nt, nc = nt0 + i + j + k, nc0 + r + s + z
        d1 = 100.0 * ((at0 + i) / nt - (ac0 + r) / nc)
        d2 = 100.0 * ((xt0 + i + j) / nt - (xc0 + r + s) / nc)
        d1_vals.append(d1)
        d2_vals.append(d2)
        if (at0 + i) * nc < (ac0 + r) * nt and (xt0 + i + j) * nc < (xc0 + r + s) * nt:
            flips.append((i + j + k + r + s + z, [i, j, k, r, s, z]))
    min_flip = min(flips)

    out["flow_and_sensitivity"] = {
        "unresolved_in_656_N_PFS_OS1_OS2": [unres_n, unres_pfs, unres_os1, unres_os2],
        "strata_early_mid_no_death": strata,
        "pattern_count": len(alloc_grid),
        "new_ras_crude_os1_diff_base_min_max": [
            round(d1_vals[0], 4),
            round(min(d1_vals), 4),
            round(max(d1_vals), 4),
        ],
        "new_ras_crude_os2_diff_base_min_max": [
            round(d2_vals[0], 4),
            round(min(d2_vals), 4),
            round(max(d2_vals), 4),
        ],
        "min_patients_to_reverse_both_crude_os_diffs": {
            "count": min_flip[0],
            "example_pattern": min_flip[1],
        },
        "fig_s3a_denominator_typo": {
            "table2_and_at_risk_n": 221 + 51,
            "fig_s3a_printed": "205/275 (75)",
            "pct_205_over_272": round(100.0 * 205 / 272, 4),
            "pct_205_over_275": round(100.0 * 205 / 275, 4),
            "both_round_to_75_half_up_and_half_even": [
                round_pct_half_up(205, 272),
                round_pct_half_up(205, 275),
                round_pct_half_even(205, 272),
                round_pct_half_even(205, 275),
            ],
        },
    }

    # 4. Schoenfeld power & Wald HR / interaction checks (4.1, 6.2, 6.3, 6.4, 6.5, 7.15, 10.8)
    schoenfeld_events = (
        4.0
        * (float(stats.norm.ppf(0.975)) + float(stats.norm.ppf(0.90))) ** 2
        / (log(0.714) ** 2)
    )
    ras_wt_hrs = [(0.72, 0.58, 0.90), (0.78, 0.62, 0.99), (0.77, 0.64, 0.94)]
    new_mt_hrs = [(1.28, 0.79, 2.07), (1.29, 0.79, 2.10), (1.39, 0.91, 2.13)]
    all_mt_hrs = [(1.31, 1.07, 1.60), (1.25, 1.02, 1.55), (1.21, 1.01, 1.45)]

    out["survival_wald_checks"] = {
        "schoenfeld_balanced_events_hr0714_power90": round(schoenfeld_events, 4),
        "new_ras_mt": [
            {
                "endpoint": ep,
                "within": wald_hr_test(*g),
                "vs_ras_wt": wald_interaction_test(wt, g),
            }
            for ep, wt, g in zip(("PFS", "Primary_OS", "Updated_OS"), ras_wt_hrs, new_mt_hrs)
        ],
        "all_ras_mt": [
            {
                "endpoint": ep,
                "within": wald_hr_test(*g),
                "vs_ras_wt": wald_interaction_test(wt, g),
            }
            for ep, wt, g in zip(("PFS", "Primary_OS", "Updated_OS"), ras_wt_hrs, all_mt_hrs)
        ],
    }

    # 5. Central ORR Clopper-Pearson reconciliation (1.8, 7.11) & rounding bug check
    reg = json.loads((ROOT / "NCT00364013.json").read_text("utf-8-sig"))
    orr_mod = reg["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][2]
    reg_denoms = [int(c["value"]) for c in orr_mod["denoms"][0]["counts"]]
    reg_meas = orr_mod["classes"][0]["categories"][0]["measurements"]
    reg_resp = []
    for n_val, m_obj in zip(reg_denoms, reg_meas):
        pct_val = float(m_obj["value"])
        k_val = round(pct_val * n_val / 100.0)
        lo_cp, hi_cp = clopper_pearson_pct(k_val, n_val)
        assert [round(100.0 * k_val / n_val, 2), round(lo_cp, 2), round(hi_cp, 2)] == [
            float(m_obj["value"]),
            float(m_obj["lowerLimit"]),
            float(m_obj["upperLimit"]),
        ]
        reg_resp.append((k_val, n_val))
    assert reg_resp == [(175, 317), (154, 323), (85, 215), (85, 211)]

    def match_ema_orr(
        rate: int, lo: int, hi: int, max_n: int, fixed_k: int | None = None, half_up: bool = True
    ) -> list[tuple[int, int]]:
        rounding_mode = ROUND_HALF_UP if half_up else ROUND_HALF_EVEN
        pct_fn = round_pct_half_up if half_up else round_pct_half_even
        matches = []
        for n_i in range(1, max_n + 1):
            k_iter = [fixed_k] if fixed_k is not None else list(range(0, n_i + 1))
            for k_i in k_iter:
                if k_i > n_i or pct_fn(k_i, n_i) != rate:
                    continue
                c_lo, c_hi = clopper_pearson_pct(k_i, n_i)
                r_lo = int(Decimal(str(c_lo)).quantize(Decimal("1"), rounding=rounding_mode))
                r_hi = int(Decimal(str(c_hi)).quantize(Decimal("1"), rounding=rounding_mode))
                if (r_lo, r_hi) == (lo, hi):
                    matches.append((k_i, n_i))
        return matches

    # Bug check: verify half-up vs half-even yields identical candidate sets
    for args in ((40, 26, 55, 51, None), (54, 40, 67, 57, None), (59, 52, 65, 259, 149), (46, 40, 53, 253, 114)):
        assert match_ema_orr(*args, half_up=True) == match_ema_orr(*args, half_up=False)

    neg_cands = [match_ema_orr(59, 52, 65, 259, 149), match_ema_orr(46, 40, 53, 253, 114)]
    new_cands = [match_ema_orr(40, 26, 55, 51), match_ema_orr(54, 40, 67, 57)]
    reconciled_orr = []
    for arm_i, target_pool in enumerate(((40, 34, 46), (43, 37, 49))):
        arm_fits = []
        k_wt0, n_wt0 = reg_resp[arm_i]
        k_mt0, n_mt0 = reg_resp[arm_i + 2]
        for (k_neg, n_neg), (k_new, n_new) in product(neg_cands[arm_i], new_cands[arm_i]):
            k_un, n_un = k_wt0 - k_neg - k_new, n_wt0 - n_neg - n_new
            if not (0 <= k_un <= n_un <= unres_n[arm_i]):
                continue
            k_all, n_all = k_mt0 + k_new, n_mt0 + n_new
            c_lo, c_hi = clopper_pearson_pct(k_all, n_all)
            if (round_pct_half_up(k_all, n_all), round(c_lo), round(c_hi)) == target_pool:
                arm_fits.append(
                    {
                        "ras_wt": [k_neg, n_neg],
                        "new_ras_mt": [k_new, n_new],
                        "unresolved": [k_un, n_un],
                        "all_ras_mt": [k_all, n_all],
                    }
                )
        reconciled_orr.append(arm_fits)

    out["orr_reconciliation"] = {
        "registry_kras_ex2_cells": reg_resp,
        "new_ras_candidates_before_nesting": new_cands,
        "reconciled_nested_solutions": reconciled_orr,
    }

    # 6. Table 4 safety counts, Fisher exact tests, gap difference, and stop-reason overlap (5.10, 7.1, 7.2)
    t4_pairs = [
        (int(a), int(b))
        for a, b in re.findall(r"(\d+) \((\d+)\)", pages[9].split("Any adverse event")[-1])
    ]
    assert len(t4_pairs) == 48
    t4_denoms = [256, 250, 506, 268, 275, 543]
    t4_labels = [
        "any",
        "grade3",
        "grade4",
        "grade5",
        "serious",
        "discontinued",
        "stop_nonserious",
        "stop_serious",
    ]
    t4_results = {}
    for r_i, lbl in enumerate(t4_labels):
        row_cells = t4_pairs[6 * r_i : 6 * (r_i + 1)]
        for (cnt, pct_printed), den in zip(row_cells, t4_denoms):
            assert round_pct_half_up(cnt, den) == pct_printed
        assert row_cells[0][0] + row_cells[1][0] == row_cells[2][0]
        assert row_cells[3][0] + row_cells[4][0] == row_cells[5][0]
        for offset, prefix in ((0, "ras_wt_"), (3, "ras_mt_")):
            res = exact_fisher_2x2(
                row_cells[offset][0],
                t4_denoms[offset],
                row_cells[offset + 1][0],
                t4_denoms[offset + 1],
            )
            res["bonferroni_16"] = min(1.0, 16.0 * res["p_two_sided"])
            t4_results[prefix + lbl] = res

    # Difference of serious-AE risk differences between RAS-MT and RAS-WT
    p_mt_t, p_mt_c = 121 / 268, 84 / 275
    p_wt_t, p_wt_c = 110 / 256, 92 / 250
    sae_did = (p_mt_t - p_mt_c) - (p_wt_t - p_wt_c)
    sae_se = sqrt(
        p_mt_t * (1 - p_mt_t) / 268
        + p_mt_c * (1 - p_mt_c) / 275
        + p_wt_t * (1 - p_wt_t) / 256
        + p_wt_c * (1 - p_wt_c) / 250
    )
    z975 = float(stats.norm.ppf(0.975))

    # Inclusion-exclusion overlap for discontinuation reasons: nonserious + serious - any_discontinued
    # Columns: [RAS-WT Pmab, RAS-WT FOLFOX, RAS-WT Total, RAS-MT Pmab, RAS-MT FOLFOX, RAS-MT Total]
    disc_row = [c for c, _ in t4_pairs[5 * 6 : 6 * 6]]
    nonser_row = [c for c, _ in t4_pairs[6 * 6 : 7 * 6]]
    ser_row = [c for c, _ in t4_pairs[7 * 6 : 8 * 6]]
    overlap_all_6 = [ns + s - tot for ns, s, tot in zip(nonser_row, ser_row, disc_row)]

    out["table_4_safety"] = {
        "ras_mt_serious": t4_results["ras_mt_serious"],
        "ras_wt_serious": t4_results["ras_wt_serious"],
        "serious_gap_diff_in_diffs": {
            "diff": round(sae_did, 6),
            "ci_exact_z": [round(sae_did - z975 * sae_se, 6), round(sae_did + z975 * sae_se, 6)],
            "p_two_sided": float(2.0 * stats.norm.sf(abs(sae_did) / sae_se)),
        },
        "discontinuation_both_reasons_min_overlap_6cols": overlap_all_6,
    }

    # 7. Udar et al. 2018 & FDA P160038 checks (9.27, 10.8)
    udar_p4 = page_text("PMC6153611.1.pdf", 4)
    udar_p9 = page_text("PMC6153611.1.pdf", 9)
    assert "441 patients were compared" in udar_p4
    assert "1.21; P = 0.001" in udar_p9

    udar_s2_txt = page_text("432_2018_2688_MOESM1_ESM.pdf", 4)
    s2_col_n = [int(v) for v in re.findall(r"\(n=(\d+)\)", udar_s2_txt)]
    s2_cells = [(int(a), int(b)) for a, b in re.findall(r"(\d+) \((\d+)\)", udar_s2_txt)]
    assert s2_col_n == [106, 111, 163, 148, 324, 331] and len(s2_cells) == 78

    s2_incompat = {}
    s2_row1_fisher = None
    for row_i in range(13):
        rc = s2_cells[6 * row_i : 6 * (row_i + 1)]
        bad = [
            col_j + 1
            for col_j, ((cnt, pct_p), den) in enumerate(zip(rc, s2_col_n))
            if round_pct_half_up(cnt, den) != pct_p
        ]
        if bad:
            s2_incompat[f"row_{row_i + 1}"] = bad
        if row_i == 0:
            f_res = exact_fisher_2x2(
                sum(x[0] for x in rc[:4]),
                sum(s2_col_n[:4]),
                sum(x[0] for x in rc[4:]),
                sum(s2_col_n[4:]),
            )
            f_res["bonferroni_13"] = min(1.0, 13.0 * f_res["p_two_sided"])
            s2_row1_fisher = f_res

    udar_s4_pcts = [
        int(x.replace(".", ""))
        for x in re.findall(r"(\d+\.\d+)%", page_text("432_2018_2688_MOESM1_ESM.pdf", 7))
    ]
    assert udar_s4_pcts == [4739, 5261, 4739, 3982, 1278]
    s4_triple_fits = []
    for n_cand in range(1, 1184):
        ks = [round(r * n_cand / 10000.0) for r in udar_s4_pcts[2:]]
        if sum(ks) == n_cand and all(
            (20000 * k_i + n_cand) // (2 * n_cand) == r_i
            for k_i, r_i in zip(ks, udar_s4_pcts[2:])
        ):
            s4_triple_fits.append([n_cand, ks])

    fda_p40 = page_text("FDA-2017-P160038B.pdf", 40)
    assert "0.971 (0.592, 1.591)" in fda_p40 and "all nominally less than 1" in fda_p40

    out["udar_and_fda_p160038"] = {
        "paired_ppa": round(227 / 230, 6),
        "paired_npa": round(206 / 211, 6),
        "missing_sanger_in_528": exact_fisher_2x2(79, 311, 8, 217),
        "table_s2_evaluable_n_vs_text_claim": [sum(s2_col_n[:4]), 441],
        "table_s2_row1_colon_fisher": s2_row1_fisher,
        "table_s2_denominator_mismatches": s2_incompat,
        "table_s4_unique_3group_denominator_up_to_1183": s4_triple_fits,
        "fda_restricted_528_interactions": {
            "PFS": wald_interaction_test((0.700, 0.516, 0.948), (1.242, 0.976, 1.582)),
            "OS": wald_interaction_test((0.754, 0.555, 1.024), (1.156, 0.906, 1.476)),
        },
        "fda_all_valid_722_interactions": {
            "PFS": wald_interaction_test((0.756, 0.588, 0.970), (1.234, 1.003, 1.518)),
            "OS": wald_interaction_test((0.806, 0.626, 1.036), (1.086, 0.883, 1.336)),
        },
        "fda_table19_hrs_gt_1_count": sum(
            h > 1.0 for h in (0.756, 1.234, 1.134, 0.806, 1.086, 0.971)
        ),
    }

    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
