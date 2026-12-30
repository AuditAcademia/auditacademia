"""Independent verification script for AI Peer View of reviews/pmid-16236738/r3l1c7-1.

Rebuilds the headline finding (p. 1679 prose reversal vs Figure 2B vector geometry
and PHARMAC Table 6), Tables 1-4, Figure 1 flow, Fisher exact tests, pending-patient
tipping point, power, 6-test Holm sensitivity, EMA p. 25 O'Brien-Fleming OS boundary
check, Supplemental Figure 2 interaction, Olson 2013 meta-analyses (MH/IV/DL),
EBCTCG 2021 Peto log-rank pooling, ClinicalTrials.gov submission vs posting dates,
B-31 protocol §5.4.10 revision stamp, and Romond 2005 full-text term audit.

Usage:
    python verify.py <sources_dir> [output_file]

Reads local public source files only; makes no network requests.
"""
import json
import math
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as et

import fitz
from scipy import stats

SRC = Path(sys.argv[1])
OUT_PATH = Path(sys.argv[2]) if len(sys.argv) > 2 else None


def page_text(fname, page_1idx):
    with fitz.open(SRC / fname) as doc:
        return " ".join(doc[page_1idx - 1].get_text().split())


def fisher_2x2(a, n, b, m):
    res = stats.fisher_exact([[a, n - a], [b, m - b]], alternative="two-sided")
    return {
        "treated": f"{a}/{n} ({100 * a / n:.4f}%)",
        "control": f"{b}/{m} ({100 * b / m:.4f}%)",
        "diff_pp": round(100 * (a / n - b / m), 6),
        "fisher_p": float(res.pvalue),
    }


def main():
    out = {}
    z975 = float(stats.norm.ppf(0.975))

    # 1. Headline: p. 1679 prose reversal vs Figure 2B vector axes & PHARMAC Table 6
    p7 = page_text("article.pdf", 7)
    assert "94.3 percent in the tras- tuzumab group and 91.7 percent in the control group" in p7
    assert "at four years, the respective rates were 86.6 percent and 91.4 percent" in p7

    with fitz.open(SRC / "article.pdf") as doc:
        page = doc[6]  # p. 1679
        h_segs, v_segs = [], []
        for dr in page.get_drawings():
            for item in dr["items"]:
                if item[0] == "l":
                    p1, p2 = item[1], item[2]
                    if abs(p1.y - p2.y) < 0.05:
                        h_segs.append((min(p1.x, p2.x), max(p1.x, p2.x), (p1.y + p2.y) / 2))
                    elif abs(p1.x - p2.x) < 0.05:
                        v_segs.append(((p1.x + p2.x) / 2, min(p1.y, p2.y), max(p1.y, p2.y)))

        y_axis_x = [s[0] for s in v_segs if 345 < s[0] < 365 and (s[2] - s[1]) > 100][0]
        # 6 major y-ticks from 100% down to 50% (length ~ 2-6 pt attached to y-axis)
        raw_yt = sorted(set(
            round(s[2], 4) for s in h_segs
            if abs(s[1] - y_axis_x) < 1.5 and 1.5 < (s[1] - s[0]) < 6.0 and 430 < s[2] < 580
        ))
        # Deduplicate 100% curve-origin segment within 0.1 pt of 100% tick
        y_ticks = []
        for y in raw_yt:
            if not y_ticks or abs(y - y_ticks[-1]) > 1.0:
                y_ticks.append(y)
        assert len(y_ticks) == 6

        x_axis_y = [s[2] for s in h_segs if s[0] > 345 and (s[1] - s[0]) > 100 and 580 < s[2] < 620][0]
        x_ticks = sorted(set(
            round(s[0], 4) for s in v_segs
            if abs(s[1] - x_axis_y) < 1.5 and 1.5 < (s[2] - s[1]) < 6.0 and s[0] > 345
        ))
        assert len(x_ticks) == 6
        x_yr4 = x_ticks[4]

        hits = sorted(
            s[2] for s in h_segs
            if s[0] < x_yr4 < s[1] and 435 < s[2] < 575 and (s[1] - s[0]) < 80
        )
        clusters = []
        for y in hits:
            if not clusters or abs(y - clusters[-1][-1]) > 2.0:
                clusters.append([y])
            else:
                clusters[-1].append(y)
        assert len(clusters) == 2
        centers = [sum(c) / len(c) for c in clusters]
        est_pcts = [100.0 - 50.0 * (cy - y_ticks[0]) / (y_ticks[-1] - y_ticks[0]) for cy in centers]

    assert "Estimated 4-year OS 91.4% 86.6%" in page_text("NZ-PHARMAC-75.pdf", 11)
    out["headline_fig2b"] = {
        "y_ticks_100_to_50": y_ticks,
        "x_ticks_0_to_5": x_ticks,
        "x_year4": x_yr4,
        "curve_centers_y": centers,
        "estimated_pct_upper_lower": est_pcts,
        "curve_gap_pp": round(est_pcts[0] - est_pcts[1], 4),
        "printed_fig2b_labels": [91.4, 86.6],
        "printed_prose_treatment_first_order": [86.6, 91.4],
        "pharmac_table6_treatment_first": [91.4, 86.6],
    }

    # 2. Figure 1 flow, Tables 1-4, and discontinuations
    # Order: [B31_ctrl, B31_trast, N9831_ctrl, N9831_trast]
    assigned = [1024, 1019, 819, 814]
    declined = [18, 4, 13, 5]
    declined_fu = [8, 1, 4, 0]
    declined_pend = [10, 3, 9, 5]
    acc_fu = [864, 863, 803, 808]
    acc_pend = [142, 152, 3, 1]
    assert [a - d for a, d in zip(assigned, declined)] == [a + b for a, b in zip(acc_fu, acc_pend)]
    assert [a + b for a, b in zip(declined_fu, declined_pend)] == declined
    followed = [a + b for a, b in zip(declined_fu, acc_fu)]
    pending = [a + b for a, b in zip(declined_pend, acc_pend)]
    assert followed == [872, 864, 807, 808]
    assert pending == [152, 155, 12, 6]

    T_ass, C_ass = assigned[1] + assigned[3], assigned[0] + assigned[2]
    T_fu, C_fu = followed[1] + followed[3], followed[0] + followed[2]
    T_pend, C_pend = pending[1] + pending[3], pending[0] + pending[2]
    T_dec, C_dec = declined[1] + declined[3], declined[0] + declined[2]

    t2_rows = [
        [35, 15, 22, 12],   # local/regional
        [111, 60, 63, 30],  # distant
        [6, 2, 0, 1],       # contralateral
        [15, 2, 3, 3],      # other second primary
        [4, 4, 2, 4],       # death NED
    ]
    t2_sums = [sum(r[j] for r in t2_rows) for j in range(4)]
    assert t2_sums == [171, 83, 90, 50]
    assert [t2_sums[j] + [701, 781, 717, 758][j] for j in range(4)] == followed
    T_dfs, C_dfs = 83 + 50, 171 + 90
    assert (T_dfs, C_dfs) == (133, 261)

    tipping = min(i for i in range(T_pend + 1) if (T_dfs + i) / T_ass > C_dfs / C_ass)
    assert tipping == 127

    # Table 1: all 29 rows + category column sums
    t1_categories = {
        "Ineligible": [[20, 14, 19, 11, 64]],
        "Age": [[146, 138, 140, 129, 553], [304, 274, 306, 272, 1156], [294, 272, 280, 261, 1107], [128, 123, 138, 146, 535]],
        "Nodes": [[0, 4, 0, 0, 4], [0, 102, 0, 89, 191], [494, 386, 496, 403, 1779], [253, 203, 251, 205, 912], [125, 112, 117, 111, 465]],
        "ER": [[5, 2, 0, 1, 8], [407, 379, 416, 393, 1595], [460, 426, 448, 414, 1748]],
        "PR": [[7, 2, 1, 4, 14], [504, 472, 526, 486, 1988], [361, 333, 337, 318, 1349]],
        "Size": [[19, 10, 12, 4, 45], [355, 323, 322, 307, 1307], [372, 372, 386, 382, 1512], [126, 102, 144, 115, 487]],
        "Grade": [[21, 14, 15, 15, 65], [23, 8, 20, 13, 64], [256, 212, 239, 217, 924], [572, 573, 590, 563, 2298]],
        "Hormonal": [[0, 83, 0, 73, 156], [378, 331, 382, 349, 1440], [494, 393, 482, 386, 1755]],
        "Paclitaxel": [[806, 0, 805, 0, 1611], [66, 807, 59, 808, 1740]],
    }
    t1_den = [872, 807, 864, 808, 3351]
    t1_row_count = 0
    for cat, rows in t1_categories.items():
        for r in rows:
            assert sum(r[:4]) == r[4]
            t1_row_count += 1
        if cat != "Ineligible":
            assert [sum(r[j] for r in rows) for j in range(5)] == t1_den
    assert t1_row_count == 29

    # Table 4: 13 second primary rows
    t4_rows = [
        (1, 1, 2), (0, 1, 1), (1, 0, 1), (1, 0, 1), (2, 1, 3), (1, 0, 1), (3, 0, 3),
        (6, 4, 10), (1, 1, 2), (3, 0, 3), (4, 0, 4), (1, 0, 1), (2, 1, 3),
    ]
    assert all(c + t == tot for c, t, tot in t4_rows)
    assert (sum(c for c, _, _ in t4_rows), sum(t for _, t, _ in t4_rows), sum(tot for _, _, tot in t4_rows)) == (26, 9, 35)

    # Discontinuations (pp. 1678-1679)
    disc = [22, 164, 54, 27, 70, 27]
    assert sum(disc) == 364

    out["flow_and_tables"] = {
        "assigned_T_C": [T_ass, C_ass],
        "followed_T_C": [T_fu, C_fu],
        "pending_T_C": [T_pend, C_pend],
        "pending_declined_T_C": [declined_pend[1] + declined_pend[3], declined_pend[0] + declined_pend[2]],
        "pending_accepted_T_C": [acc_pend[1] + acc_pend[3], acc_pend[0] + acc_pend[2]],
        "declined_fisher": fisher_2x2(T_dec, T_ass, C_dec, C_ass),
        "dfs_crude_fisher": fisher_2x2(T_dfs, T_fu, C_dfs, C_fu),
        "tipping_pending_treated": tipping,
        "table1_rows_and_colsums_verified": t1_row_count,
        "table4_totals_C_T_All": [26, 9, 35],
        "discontinuations_of_1159": {"total": 364, "cardiac": 218, "pct_total": round(100 * 364 / 1159, 2), "pct_cardiac": round(100 * 218 / 1159, 2)},
    }

    # 3. Brain metastases (p. 1680)
    out["brain"] = {
        "B31_first_isolated": fisher_2x2(21, 864, 11, 872),
        "N9831_first_isolated": fisher_2x2(12, 808, 4, 807),
        "Joint_first_isolated": fisher_2x2(33, 1672, 15, 1679),
        "B31_first_or_subsequent": fisher_2x2(28, 864, 35, 872),
        "Joint_any_if_N9831_0_0": fisher_2x2(40, 1672, 39, 1679),
        "Joint_any_if_N9831_0_2": fisher_2x2(40, 1672, 41, 1679),
    }

    # 4. Power, 6-test Holm, and EMA p. 25 O'Brien-Fleming OS boundary
    ema_p25 = page_text("EMA-Herceptin-53.pdf", 25)
    assert "1.5 x 10-6" in ema_p25 and "154 deaths" in ema_p25 and "710 deaths" in ema_p25
    fda_p6 = page_text("FDA-2014-s5311-MedR.pdf", 6)
    assert "OS analysis at this time was not mature" in fda_p6

    power = {}
    for hr in (0.75, 0.784):
        ncp = math.sqrt(710 / 4) * abs(math.log(hr))
        power[str(hr)] = {
            "exact_z975": float(stats.norm.cdf(ncp - z975) + stats.norm.cdf(-ncp - z975)),
            "z_196": float(stats.norm.cdf(ncp - 1.96) + stats.norm.cdf(-ncp - 1.96)),
        }

    p_sec = [0.0001, 0.0001, 0.015, 0.02, 0.48, 0.002]
    order = sorted(range(len(p_sec)), key=p_sec.__getitem__)
    holm = [0.0] * len(p_sec)
    rmax = 0.0
    for r, idx in enumerate(order):
        rmax = max(rmax, min(1.0, p_sec[idx] * (len(p_sec) - r)))
        holm[idx] = round(rmax, 6)

    out["power_and_boundaries"] = {
        "power_710": power,
        "holm_6_secondary": holm,
        "os_info_fraction": round(154 / 710, 6),
        "ema_p25_obf_os_boundary": 1.5e-6,
        "z_for_ema_1.5e-6": round(float(stats.norm.isf(1.5e-6 / 2)), 4),
        "romond_os_p": 0.015,
        "z_for_romond_os_p": round(float(stats.norm.isf(0.015 / 2)), 4),
    }

    # 5. Supplemental Fig 2 trial interaction (B-31 vs N9831)
    se1 = math.log(0.58 / 0.35) / (2 * z975)
    se2 = math.log(0.76 / 0.38) / (2 * z975)
    diff = math.log(0.45 / 0.54)
    se_int = math.hypot(se1, se2)
    out["S2_trial_interaction"] = {
        "ratio": math.exp(diff),
        "ci95": [math.exp(diff - z975 * se_int), math.exp(diff + z975 * se_int)],
        "se": se_int,
        "p": float(2 * stats.norm.sf(abs(diff) / se_int)),
    }

    # 6. Olson 2013 meta-analysis recalculations (MH, IV, DL)
    def meta_rr(rows, z_crit=z975):
        lrrs = [math.log((a / n) / (c / m)) for a, n, c, m in rows]
        vs = [1 / a - 1 / n + 1 / c - 1 / m for a, n, c, m in rows]
        ws = [1 / v for v in vs]
        sw = sum(ws)
        est_iv = sum(w * x for w, x in zip(ws, lrrs)) / sw
        se_iv = 1 / math.sqrt(sw)
        Q = sum(w * (x - est_iv) ** 2 for w, x in zip(ws, lrrs))

        R = sum(a * m / (n + m) for a, n, c, m in rows)
        S = sum(c * n / (n + m) for a, n, c, m in rows)
        rr_mh = R / S
        var_mh = sum(((a + c) * n * m - a * c * (n + m)) / (n + m) ** 2 for a, n, c, m in rows) / (R * S)
        se_mh = math.sqrt(var_mh)
        lrr_mh = math.log(rr_mh)

        k = len(rows)
        tau2 = max(0.0, (Q - (k - 1)) / (sw - sum(w * w for w in ws) / sw)) if k > 1 else 0.0
        wdl = [1 / (v + tau2) for v in vs]
        swdl = sum(wdl)
        est_dl = sum(w * x for w, x in zip(wdl, lrrs)) / swdl
        se_dl = 1 / math.sqrt(swdl)
        return {
            "IV": {"rr": math.exp(est_iv), "ci": [math.exp(est_iv - z_crit * se_iv), math.exp(est_iv + z_crit * se_iv)], "p": float(2 * stats.norm.sf(abs(est_iv) / se_iv)), "Q": Q},
            "MH": {"rr": rr_mh, "ci": [math.exp(lrr_mh - z_crit * se_mh), math.exp(lrr_mh + z_crit * se_mh)], "p": float(2 * stats.norm.sf(abs(lrr_mh) / se_mh))},
            "DL": {"rr": math.exp(est_dl), "ci": [math.exp(est_dl - z_crit * se_dl), math.exp(est_dl + z_crit * se_dl)], "p": float(2 * stats.norm.sf(abs(est_dl) / se_dl)), "tau2": tau2},
        }

    o_printed = [(32, 1055, 17, 1046), (45, 1903, 21, 1087), (37, 1703, 32, 1698), (11, 260, 8, 268)]
    assert [sum(col) for col in zip(*o_printed)] == [125, 4921, 78, 4099]
    out["olson_2013"] = {
        "as_printed": meta_rr(o_printed),
        "N9831_seq_only": meta_rr([o_printed[0], (15, 1097, 21, 1087), o_printed[2], o_printed[3]]),
        "N9831_conc_only": meta_rr([o_printed[0], (29, 973, 19, 971), o_printed[2], o_printed[3]]),
        "N9831_change_B_mixed": meta_rr([o_printed[0], (41, 2046, 21, 1087), o_printed[2], o_printed[3]]),
        "no_B31": meta_rr(o_printed[1:]),
        "neither_US": meta_rr(o_printed[2:]),
        "among_events_printed": meta_rr([(32, 137, 17, 243), (45, 313, 21, 225), (37, 369, 32, 458), (11, 44, 8, 52)]),
        "among_events_conc": meta_rr([(32, 137, 17, 243), (29, 100, 19, 174), (37, 369, 32, 458), (11, 44, 8, 52)]),
    }

    # 7. EBCTCG 2021 Supplement p. 19
    eb_rows = [
        ("NSABP B-31", 3.3, 11.8, -67.8, 95.9),
        ("N9831 (closed C)", -3.7, 2.8, -10.1, 15.4),
        ("FinHer", -1.1, 1.3, -3.9, 10.3),
        ("N9831* (3-way)", -0.3, 19.9, -49.2, 99.6),
        ("HERA* (3-way)", -5.4, 24.7, -96.2, 212.4),
        ("PACS 04", 0.7, 4.4, -9.7, 29.2),
        ("BCIRG 006", -1.3, 10.5, -42.3, 82.8),
        ("NOAH", 0.3, 3.3, -8.2, 15.2),
    ]

    def peto(pairs):
        oe = sum(x for x, _ in pairs)
        v = sum(y for _, y in pairs)
        return {
            "O_minus_E": round(oe, 4),
            "V": round(v, 4),
            "rr": math.exp(oe / v),
            "ci": [math.exp(oe / v - z975 / math.sqrt(v)), math.exp(oe / v + z975 / math.sqrt(v))],
            "p": float(2 * stats.norm.sf(abs(oe) / math.sqrt(v))),
        }

    non_us = [r for r in eb_rows if not r[0].startswith(("NSABP", "N9831"))]
    out["ebctcg_2021"] = {
        "distinct_women": 8299 + 8328 - 1697 - 1066,
        "all_brain_printed": peto([(-7.5, 78.7)]),
        "all_outside_printed": peto([(-287.4, 560.7)]),
        "all_outside_summed_rows": peto([(r[3], r[4]) for r in eb_rows]),
        "non_us_5_brain": peto([(r[1], r[2]) for r in non_us]),
        "non_us_5_outside": peto([(r[3], r[4]) for r in non_us]),
    }

    # 8. Registry submit vs post dates, B-31 §5.4.10 revision stamp, and Romond text audit
    b31_reg = json.loads((SRC / "NCT00004067.json").read_text(encoding="utf-8"))["protocolSection"]
    n98_reg = json.loads((SRC / "NCT00005970.json").read_text(encoding="utf-8"))["protocolSection"]
    with fitz.open(SRC / "Perez-2014-Protocol2-B31.pdf") as d:
        p34 = d[33].get_text()
        p34_footer = [ln.strip() for ln in p34.splitlines() if ln.strip()][-1]
        p2_ver = [ln.strip() for ln in d[1].get_text().splitlines() if "Version Date" in ln][0]
        assert "ventricular hypertrophy on EKG" in p34 and p34_footer == "04/23/01"

    with fitz.open(SRC / "article.pdf") as d:
        art_full = "\n".join(p.get_text() for p in d)
    term_hits = {
        kw: len(re.findall(re.escape(kw), art_full, re.I))
        for kw in ["initiat", "mechanis", "microb", "inflam"]
    }
    assert term_hits["mechanis"] == 0 and term_hits["microb"] == 0 and term_hits["inflam"] == 0

    out["additional_audit_checks"] = {
        "NCT00004067_dates": {
            "start": b31_reg["statusModule"].get("startDateStruct"),
            "firstSubmit": b31_reg["statusModule"].get("studyFirstSubmitDate"),
            "firstPost": b31_reg["statusModule"].get("studyFirstPostDateStruct"),
        },
        "NCT00005970_dates": {
            "start": n98_reg["statusModule"].get("startDateStruct"),
            "firstSubmit": n98_reg["statusModule"].get("studyFirstSubmitDate"),
            "firstPost": n98_reg["statusModule"].get("studyFirstPostDateStruct"),
        },
        "B31_protocol_5_4_10": {"cover": p2_ver, "p34_footer_date": p34_footer},
        "romond_2005_term_counts": term_hits,
        "same_trial_counts": {
            "perez2011_treated_289_290_291": [2028 - 1739, 162 + 128, (137 + 7 + 11 + 8) + (100 + 9 + 12 + 7)],
            "perez2011_control_489": [2017 - 1528, 290 + 199, (243 + 10 + 28 + 9) + (174 + 5 + 15 + 5)],
            "perez2014_B31_header_vs_arms": [2101, 1047 + 1055],
            "FDA_vs_published_N": [2119 + 1944, 2119 - 17 + 1944],
            "deaths_trigger_FDA_journal": [710, 289 + 418, 286 + 418],
        },
    }

    text_out = json.dumps(out, indent=2, sort_keys=True) + "\n"
    if OUT_PATH is not None:
        OUT_PATH.write_text(text_out, encoding="utf-8", newline="\n")
    else:
        sys.stdout.write(text_out)


if __name__ == "__main__":
    main()
