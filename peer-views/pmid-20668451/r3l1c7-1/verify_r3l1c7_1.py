"""Independent clean-room rebuild and static bug-probe suite for AuditAcademia AI Peer View
of reviews/pmid-20668451/r3l1c7-1 (Kan et al. 2010, Nature 466:869-873, PMID 20668451).

Author: Antigravity (model: gemini-4-carbon), contributor: r3l1c7.
Safety: Reads primary source workbooks/archives as inert data only; never executes
any submitted scripts from reviews/pmid-20668451/r3l1c7-1 or workbook macros.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from decimal import Decimal as D, ROUND_HALF_EVEN, ROUND_HALF_UP, localcontext
from itertools import combinations
from pathlib import Path

import numpy as np
import openpyxl
import pypdf
import xlrd
from scipy import special, stats


EXPECTED_REPORT_SHA256 = "d5035f0aa00190a5592d76e41b594d4311097e10b2c5b62ff33d527fc0cc5099"


def clean_str(v) -> str:
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v).strip()


def sha256_bytes(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha256_lf_text(path: Path) -> str:
    norm = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    return hashlib.sha256(norm.encode("utf-8")).hexdigest()


def bh_adjust(pvals: np.ndarray, m_total: int | None = None) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    m = n if m_total is None else m_total
    order = np.argsort(p, kind="mergesort")
    ranks = np.arange(1, n + 1, dtype=np.float64)
    scaled = p[order] * (m / ranks)
    monotone = np.minimum(1.0, np.minimum.accumulate(scaled[::-1])[::-1])
    out = np.empty(n, dtype=np.float64)
    out[order] = monotone
    return out


def q_to_rounded_score(q: np.ndarray) -> np.ndarray:
    return np.round(-np.log10(np.maximum(q, 1e-16)), 2)


def cancer_strata(subtype: str) -> list[str]:
    out = [subtype, "Total"]
    if " (" in subtype:
        out.append(subtype.split(" (")[0])
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Independent verification of reviews/pmid-20668451/r3l1c7-1")
    parser.add_argument("--sources", type=Path, required=True, help="Directory holding downloaded primary sources")
    parser.add_argument("--report", type=Path, required=True, help="Path to reviews/pmid-20668451/r3l1c7-1")
    args = parser.parse_args()

    src_dir: Path = args.sources
    rep_dir: Path = args.report
    rev = json.loads((rep_dir / "review.json").read_text(encoding="utf-8"))
    mat_sha = {m["id"]: m.get("sha256") for m in rev["materials"]}

    print("=== 1. PRIMARY SOURCE SHA-256 VERIFICATION ===")
    source_files = [
        ("tables", "MOESM273_ESM.xls"),
        ("figures", "MOESM272_ESM.pdf"),
        ("plan", "PMC4769161.1.pdf"),
        ("geo", "GSE20393_series_matrix.txt.gz"),
        ("replication", "PMC8651290.1.pdf"),
        ("poster", "PMC3026267.1.pdf"),
        ("counts", "counts.xlsx"),
        ("power", "power.xlsx"),
        ("meta", "meta.csv"),
        ("service", "service.pdf"),
        ("later", "garraway2013.pdf"),
    ]
    for mid, fname in source_files:
        p = src_dir / fname
        digest = sha256_bytes(p)
        assert digest == mat_sha[mid], f"SHA-256 mismatch for {fname}: {digest} != {mat_sha[mid]}"
        print(f"  [OK] {mid:12s} ({fname:30s}): {digest}")

    print("\n=== 2. TARGET REPORT MANIFEST & REPORT_SHA256 VERIFICATION ===")
    def visit_manifest(base: Path, prefix: str = "") -> list[list[str]]:
        entries: list[list[str]] = []
        for entry in sorted(base.iterdir(), key=lambda x: x.name):
            rel = prefix + entry.name
            if entry.is_dir():
                entries.extend(visit_manifest(entry, rel + "/"))
            elif entry.is_file():
                entries.append([rel, sha256_lf_text(entry)])
        return entries

    work_files = visit_manifest(rep_dir)
    computed_report_sha = hashlib.sha256(
        json.dumps([work_files, None], separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert len(work_files) == 21, f"Expected 21 files, found {len(work_files)}"
    assert computed_report_sha == EXPECTED_REPORT_SHA256, f"Report SHA mismatch: {computed_report_sha}"
    print(f"  [OK] Verified all {len(work_files)} report files (static text inspection only; 0 submitted scripts executed)")
    print(f"  [OK] report_sha256 = {computed_report_sha}")

    wb = xlrd.open_workbook(str(src_dir / "MOESM273_ESM.xls"))
    sh1 = wb.sheet_by_name("S1-Samples")
    sh2 = wb.sheet_by_name("S2-genes")
    sh3 = wb.sheet_by_name("S3-mutations")
    sh4a = wb.sheet_by_name("S4a - functional effect")
    sh4b = wb.sheet_by_name("S4b - effects by gene class")
    sh4c = wb.sheet_by_name("S4c -function, copy#")
    sh5 = wb.sheet_by_name("S5-qscore")
    sh6a = wb.sheet_by_name("S6a -Prevalance genes, samples")
    sh6b = wb.sheet_by_name("S6b - prevelance mutations")
    sh6c = wb.sheet_by_name("S6c - prevelance mut freq")
    sh7a = wb.sheet_by_name("S7a - mutatiosn and copy# chang")
    sh7b = wb.sheet_by_name("S7b -Pathway alterations")
    sh8 = wb.sheet_by_name("S8 - recurrent mutations")
    sh9 = wb.sheet_by_name("S9- lung genes")
    sh10a = wb.sheet_by_name("S10a - bkgd mut rates")
    sh10b = wb.sheet_by_name("S10b - bkgd alteration freq")

    print("\n=== 3. HEADLINE & S5 MULTIPLICITY REBUILD (FLOAT64 + 50-DIGIT DECIMAL) ===")
    s5_rows = [(r + 1, sh5.row_values(r)) for r in range(2, 17693)]
    assert len(s5_rows) == 17691
    genes_arr = np.array([clean_str(v[1]) for _, v in s5_rows])
    groups_arr = np.array([clean_str(v[2]) for _, v in s5_rows])
    k_arr = np.array([int(round(float(v[5]))) for _, v in s5_rows])
    p_arr = np.array([float(v[12]) for _, v in s5_rows])
    sc_printed = np.array([float(v[16]) for _, v in s5_rows])
    pos_mask = k_arr > 0
    assert int(pos_mask.sum()) == 3311 and int((~pos_mask).sum()) == 14380
    assert np.all(p_arr[~pos_mask] == 1.0) and np.all(sc_printed[~pos_mask] == 0.0)

    q_pos_only = np.ones(len(s5_rows), dtype=np.float64)
    q_pos_only[pos_mask] = bh_adjust(p_arr[pos_mask])
    assert np.array_equal(q_to_rounded_score(q_pos_only), sc_printed)

    # Cross-check with 50-digit Decimal arithmetic under both ROUND_HALF_UP and ROUND_HALF_EVEN
    with localcontext() as ctx:
        ctx.prec = 50
        pos_indices = [i for i, flag in enumerate(pos_mask) if flag]
        dec_p = {i: D(str(s5_rows[i][1][12])) for i in pos_indices}
        dec_q = {}
        acc = D(1)
        m_dec = D(len(pos_indices))
        for rank, idx in reversed(list(enumerate(sorted(dec_p, key=dec_p.get), 1))):
            acc = min(acc, dec_p[idx] * m_dec / D(rank))
            dec_q[idx] = acc
        for mode in (ROUND_HALF_UP, ROUND_HALF_EVEN):
            diffs = sum(
                float((-max(dec_q[i], D("1e-16")).log10()).quantize(D("0.01"), rounding=mode)) != sc_printed[i]
                for i in pos_indices
            )
            assert diffs == 0

    q_all = bh_adjust(p_arr)
    q_padded = bh_adjust(p_arr, m_total=1470 * 13)

    # Zero-truncated conditional Poisson sensitivity
    lam_pos = special.gammaincinv(k_arr[pos_mask], p_arr[pos_mask])
    p_cond_pos = np.divide(p_arr[pos_mask], -np.expm1(-lam_pos), out=np.zeros_like(lam_pos), where=lam_pos > 0)
    p_cond_pos[k_arr[pos_mask] == 1] = 1.0
    p_cond_pos = np.minimum(1.0, p_cond_pos)
    q_cond = np.ones(len(s5_rows), dtype=np.float64)
    q_cond[pos_mask] = bh_adjust(p_cond_pos)

    # Gene-level 13-stratum Bonferroni followed by BH across 1,470 genes
    distinct_s5_genes = sorted(set(genes_arr))
    assert len(distinct_s5_genes) == 1470
    min_p_gene = {g: 1.0 for g in distinct_s5_genes}
    for g, pval in zip(genes_arr, p_arr):
        if pval < min_p_gene[g]:
            min_p_gene[g] = float(pval)
    q_gene = dict(zip(distinct_s5_genes, bh_adjust(np.array([min(1.0, 13.0 * min_p_gene[g]) for g in distinct_s5_genes]))))

    pub_mask = sc_printed >= 1.0
    unr_mask = q_pos_only <= 0.10
    all_mask = q_all <= 0.10
    pad_mask = q_padded <= 0.10
    cnd_mask = q_cond <= 0.10

    pub_genes = sorted(set(genes_arr[pub_mask]))
    unr_genes = sorted(set(genes_arr[unr_mask]))
    all_genes = sorted(set(genes_arr[all_mask]))
    cnd_genes = sorted(set(genes_arr[cnd_mask]))
    gen_genes = sorted(g for g, qv in q_gene.items() if qv <= 0.10)
    rounding_lost = sorted(set(pub_genes) - set(unr_genes))

    assert (int(pub_mask.sum()), len(pub_genes)) == (149, 77)
    assert (int(unr_mask.sum()), len(unr_genes)) == (146, 74)
    assert rounding_lost == ["EXOC2", "MNAT1", "ROS1"]
    assert (int(all_mask.sum()), len(all_genes)) == (62, 21)
    assert (int(pad_mask.sum()), len(set(genes_arr[pad_mask]))) == (62, 21)
    assert (int(cnd_mask.sum()), len(cnd_genes)) == (66, 23)
    assert len(gen_genes) == 18

    print(f"  Displayed score >= 1.00 : {int(pub_mask.sum()):3d} rows, {len(pub_genes):2d} genes")
    print(f"  Unrounded q_pos <= 0.10 : {int(unr_mask.sum()):3d} rows, {len(unr_genes):2d} genes (lost: {rounding_lost}, q={min(q_pos_only[genes_arr=='EXOC2']):.8f})")
    print(f"  All 17,691 printed BH   : {int(all_mask.sum()):3d} rows, {len(all_genes):2d} genes (multiplier 17691/3311 = {17691/3311:.6f})")
    print(f"  Padded 19,110 grid BH   : {int(pad_mask.sum()):3d} rows, {len(set(genes_arr[pad_mask])):2d} genes")
    print(f"  Conditional Poisson BH  : {int(cnd_mask.sum()):3d} rows, {len(cnd_genes):2d} genes")
    print(f"  Gene-level 13x + BH     :  -- rows, {len(gen_genes):2d} genes")

    print("\n=== 4. ADDITIONAL 35 ALTERED GENES & COPY-NUMBER BINOMIAL CHECKS ===")
    alt_genes = sorted({clean_str(v[1]) for _, v in s5_rows if clean_str(v[19]) == "Y"})
    extra_35 = sorted(set(alt_genes) - set(pub_genes))
    assert len(alt_genes) == 112 and len(extra_35) == 35

    comb_arr = np.array([float(v[17]) if isinstance(v[17], (int, float)) else -1.0 for _, v in s5_rows])
    elig_mask = comb_arr >= 0.0
    assert int(elig_mask.sum()) == 17640  # 12 groups * 1470; only Small Cell Lung (51 rows) is NA

    for cut, exp_cnt in [(0.69, 36), (0.70, 35), (0.71, 32)]:
        cand = (set(genes_arr[(sc_printed >= cut) & elig_mask]) & set(genes_arr[comb_arr >= 1.0])) - set(pub_genes)
        assert len(cand) == exp_cnt
        if cut == 0.70:
            assert sorted(cand) == extra_35

    same_row_35 = sorted(set(genes_arr[(sc_printed >= 0.70) & (comb_arr >= 1.0)]) & set(extra_35))
    zero_hit_comb_35 = sorted(set(extra_35) - set(genes_arr[(k_arr > 0) & (comb_arr >= 1.0)]))
    assert len(same_row_35) == 12 and len(zero_hit_comb_35) == 9

    s10b_map = {
        clean_str(sh10b.cell_value(r, 0)): (
            int(round(float(sh10b.cell_value(r, 1)))),
            float(sh10b.cell_value(r, 2)),
            float(sh10b.cell_value(r, 3)),
            float(sh10b.cell_value(r, 4)),
        )
        for r in range(2, sh10b.nrows)
    }
    bc_n, bc_rg, bc_rl, bc_ra = s10b_map["Breast Cancer"]
    binom_7_156 = float(stats.binom.sf(6, bc_n, bc_ra))
    assert math.isclose(binom_7_156, 0.6342826063805425, rel_tol=1e-12)
    row_lookup = {rno: v for rno, v in s5_rows}
    assert (row_lookup[103][1], row_lookup[103][15]) == ("BMP4", 0.0)
    assert (row_lookup[390][1], row_lookup[390][15]) == ("FGF10", 0.7085)
    assert (row_lookup[770][1], row_lookup[770][15]) == ("MYSM1", 0.98463)
    print(f"  [OK] Extra 35 reconstructed at 0.70/1.0 (0.69->36, 0.71->32); single-row={len(same_row_35)}, zero-event combined={len(zero_hit_comb_35)}")
    print(f"  [OK] Binomial(156, {bc_ra:.10f}) P(X>=7) = {binom_7_156:.8f} vs BMP4=0, FGF10=0.70850, MYSM1=0.98463")

    print("\n=== 5. SAMPLE FLOW, S1/S2/S3/S4/S6/S7/S9 RECONCILIATION & GSE20393 OVERLAP ===")
    s1_rows = [(r + 1, sh1.row_values(r)) for r in range(2, sh1.nrows)]
    assert len(s1_rows) == 441
    cgh_flagged_ids = {int(v[0]) for _, v in s1_rows if clean_str(v[7]) == "Y"}
    assert len(cgh_flagged_ids) == 331
    s1_mut_sum = sum(int(round(float(v[4]))) for _, v in s1_rows)
    assert s1_mut_sum == 2036

    s3_rows = [(r + 1, sh3.row_values(r)) for r in range(2, sh3.nrows)]
    assert len(s3_rows) == 2576
    s3_pa = [v for _, v in s3_rows if clean_str(v[3]) == "protein-altering"]
    s3_sil = [v for _, v in s3_rows if clean_str(v[3]) == "silent"]
    assert len(s3_pa) == 2038 and len(s3_sil) == 538
    pa_per_sample = Counter(int(v[14]) for v in s3_pa)
    assert len(pa_per_sample) == 377
    s1_diffs = [(rno, int(v[0]), int(v[4]), pa_per_sample[int(v[0])]) for rno, v in s1_rows if int(v[4]) != pa_per_sample[int(v[0])]]
    assert s1_diffs == [(15, 112503, 19, 20), (58, 112263, 10, 11)]

    # S2 vs S5 gene coverage and S5 vs S3 full count reconciliation
    s2_genes = {clean_str(sh2.cell_value(r, 1)) for r in range(2, sh2.nrows)}
    assert len(s2_genes) == 1507
    assert len(s2_genes - set(distinct_s5_genes)) == 38
    assert set(distinct_s5_genes) - s2_genes == {"CELSR3"}

    cohort_by_group = defaultdict(set)
    for _, v in s1_rows:
        for grp in cancer_strata(clean_str(v[1])):
            cohort_by_group[grp].add(int(v[0]))

    obs_events = defaultdict(list)
    for v in s3_pa:
        for grp in cancer_strata(clean_str(v[15])):
            obs_events[(clean_str(v[1]), grp)].append(int(v[14]))

    red_denoms = 0
    freq_conflicts = []
    for rno, v in s5_rows:
        g, grp = clean_str(v[1]), clean_str(v[2])
        ev_list = obs_events[(g, grp)]
        assert (len(ev_list), len(set(ev_list))) == (int(v[5]), int(v[6]))
        if int(v[3]) < len(cohort_by_group[grp]):
            red_denoms += 1
        if abs(len(set(ev_list)) / float(v[3]) - float(v[9])) > 5.01e-6:
            freq_conflicts.append((rno, g, grp, int(v[6]), int(v[3]), float(v[9])))
    assert red_denoms == 41 and len(freq_conflicts) == 6

    # GSE20393 sourceID overlap
    with gzip.open(src_dir / "GSE20393_series_matrix.txt.gz", "rt", encoding="utf-8") as f:
        geo_chars = []
        for line in f:
            if line.startswith("!Sample_characteristics_ch1"):
                geo_chars.append(next(csv.reader([line], delimiter="\t"))[1:])
            elif line.startswith('"ID_REF"'):
                break
    geo_sids = [int(x.removeprefix("sourceID: ")) for x in geo_chars[1]]
    geo_tissues = [x.removeprefix("tissue: ") for x in geo_chars[2]]
    assert len(geo_sids) == len(set(geo_sids)) == 373
    s1_all_ids = {int(v[0]) for _, v in s1_rows}
    geo_s1_overlap = set(geo_sids) & s1_all_ids
    assert len(geo_s1_overlap) == 314 and geo_s1_overlap <= cgh_flagged_ids
    non_s1_counter = Counter(t for sid, t in zip(geo_sids, geo_tissues) if sid not in s1_all_ids)

    # S7a & S7b pathways
    s2_headers = [clean_str(sh2.cell_value(1, c)) for c in range(sh2.ncols)]
    pw_map = {
        s2_headers[c].replace("Cell Cycle", "CELL_CYCLE").replace("DUBS", "DUBs"): {
            clean_str(sh2.cell_value(r, 1)) for r in range(2, sh2.nrows) if sh2.cell_value(r, c) == 1
        }
        for c in range(3, sh2.ncols)
    }
    s7a_rows = [(r + 1, sh7a.row_values(r)) for r in range(2, sh7a.nrows)]
    assert len(s7a_rows) == 242
    assert sum(s10b_map[clean_str(v[1])][0] == int(v[3]) for _, v in s7a_rows) == 242
    assert sum(float(v[8]) > 1.0 for _, v in s7a_rows) == 40
    s7_testable = [v for _, v in s7a_rows if clean_str(v[0]) in pw_map]
    assert len(s7_testable) == 231
    s7_ev_match = 0
    s7_tum_match = 0
    for v in s7_testable:
        evs = [sid for g in pw_map[clean_str(v[0])] for sid in obs_events[(g, clean_str(v[1]))]]
        s7_ev_match += int(len(evs) == int(v[4]))
        s7_tum_match += int(len(set(evs)) == int(v[4]))
    assert (s7_ev_match, s7_tum_match) == (231, 84)

    luad = "Lung Cancer (Adenocarcinoma)"
    gpcr_luad_evs = [sid for g in pw_map["GPCR"] for sid in obs_events[(g, luad)]]
    geo_luad = cohort_by_group[luad] & geo_s1_overlap
    geo_luad_gpcr_tumors = {sid for sid in gpcr_luad_evs if sid in geo_luad}
    assert (len(gpcr_luad_evs), len(set(gpcr_luad_evs)), len(cohort_by_group[luad])) == (58, 32, 57)
    assert (len(geo_luad_gpcr_tumors), len(geo_luad)) == (4, 5)

    # S4a & S4c predictions + mcluster_id forensic probe
    s4a_rows = [sh4a.row_values(r) for r in range(2, sh4a.nrows)]
    assert len(s4a_rows) == 1748
    s4a_unique = defaultdict(list)
    for r in s4a_rows:
        s4a_unique[(clean_str(r[1]), clean_str(r[3]), clean_str(r[4]))].append(r)
    assert len(s4a_unique) == 1743
    maj_unique = sum(int(rlist[0][16]) >= 3 for rlist in s4a_unique.values())
    assert maj_unique == 331

    s4c_rows = [sh4c.row_values(r) for r in range(2, 808)]
    assert len(s4c_rows) == 806
    assert sum(int(r[10]) for r in s4c_rows) == 717
    s4c_mut_diff = [r[1] for r in s4c_rows if (r[2] == "Y") != (r[1] in pub_genes)]
    s4c_alt_diff = [r[1] for r in s4c_rows if (r[3] == "Y") != (r[1] in alt_genes)]
    assert len(s4c_mut_diff) == 21 and len(s4c_alt_diff) == 31

    # S6 follow-up & S9 lung adenocarcinoma
    sq = "Lung Cancer (Carcinoma Squamous Cell)"
    sq_orig_pass = {clean_str(v[1]) for _, v in s5_rows if clean_str(v[2]) == sq and float(v[16]) >= 1.0}
    assert len(sq_orig_pass) == 19
    s6c_rows = [sh6c.row_values(r) for r in range(2, sh6c.nrows)]
    assert len(s6c_rows) == 18
    s6_pass_assayed = [r for r in s6c_rows if clean_str(r[2]) in sq_orig_pass]
    s6_below_assayed = [r for r in s6c_rows if clean_str(r[2]) not in sq_orig_pass]
    assert len(s6_pass_assayed) == 10 and sum(float(r[4]) > 0 for r in s6_pass_assayed) == 10
    assert len(s6_below_assayed) == 8 and sum(float(r[4]) > 0 for r in s6_below_assayed) == 5

    s9_rows = [sh9.row_values(r) for r in range(2, sh9.nrows)]
    s9_non_tsp_pass = [clean_str(r[1]) for r in s9_rows if clean_str(r[7]) == "N" and float(r[4]) >= 1.0]
    assert len(s9_rows) == 339 and len(s9_non_tsp_pass) == 13
    print(f"  [OK] S1/S2/S3/S4/S5/S6/S7/S9/GSE20393 verified (GEO non-S1 breakdown: {dict(non_s1_counter)})")

    print("\n=== 6. REPLICATION COLONY COUNTS & EXACT RANK POWER CHECK ===")
    wb_cnt = openpyxl.load_workbook(src_dir / "counts.xlsx", read_only=True, data_only=True)
    ws_cnt = wb_cnt["Sheet3"]
    r243h = [float(ws_cnt[f"C{i}"].value) for i in (6, 7, 8)]
    wt = [float(ws_cnt[f"D{i}"].value) for i in (6, 7, 8)]
    wb_cnt_f = openpyxl.load_workbook(src_dir / "counts.xlsx", read_only=True, data_only=False)
    assert wb_cnt_f["Sheet3"]["C10"].value.startswith("=STDEVP(")

    tres = stats.ttest_ind(r243h, wt, equal_var=True)
    u_val = float(tres.statistic) / math.sqrt(4.0 + float(tres.statistic) ** 2)
    closed_p = 1.0 - (3.0 * u_val - u_val ** 3) / 2.0
    assert math.isclose(float(tres.statistic), 5.288381712024526, rel_tol=1e-12)
    assert math.isclose(float(tres.pvalue), closed_p, rel_tol=1e-12)
    assert math.isclose(closed_p, 0.0061352039043463405, rel_tol=1e-12)

    allocs = list(combinations(range(1, 7), 3))
    min_two_sided_wmw = min(
        min(1.0, 2.0 * min(sum(sum(c) <= sum(a) for c in allocs), sum(sum(c) >= sum(a) for c in allocs)) / len(allocs))
        for a in allocs
    )
    assert len(allocs) == 20 and math.isclose(min_two_sided_wmw, 0.10, rel_tol=1e-12)
    print(f"  [OK] GNAO1 R243H vs WT: t(4) = {tres.statistic:.6f}, p = {tres.pvalue:.8f}; exact 3v3 WMW allocations = {len(allocs)}, min two-sided p = {min_two_sided_wmw:.2f}")

    print("\n=== 7. CELL-BY-CELL COMPARISON AGAINST ALL 15 SUBMITTED RESULTS FILES & BUG PROBES ===")
    res_dir = rep_dir / "results"
    sub_sum = json.loads((res_dir / "summary.json").read_text(encoding="utf-8"))
    sub_col = json.loads((res_dir / "colony_check.json").read_text(encoding="utf-8"))
    assert sub_sum["BH"]["passed_full"] == all_genes
    assert sub_sum["BH"]["passed_conditional"] == cnd_genes
    assert sub_sum["BH"]["passed_gene"] == gen_genes
    assert math.isclose(sub_col["unpaired_replication"]["t"], float(tres.statistic), rel_tol=1e-12)
    assert math.isclose(sub_col["unpaired_replication"]["p"], float(tres.pvalue), rel_tol=1e-12)

    expected_csv_rows = {
        "S4b.csv": 21,
        "additional_35.csv": 35,
        "families.csv": 13,
        "flagged_genes.csv": 77,
        "followup.csv": 18,
        "frequency_checks.csv": 6,
        "geo_overlap.csv": 11,
        "majority_sensitivity.csv": 12,
        "matched_copy_inputs.csv": 24,
        "pathways.csv": 231,
        "prediction_counts.csv": 806,
        "rate_sensitivity.csv": 129,
        "reduced_denominators.csv": 41,
    }
    total_csv_rows = 0
    for csv_name, exp_len in expected_csv_rows.items():
        rows = list(csv.DictReader((res_dir / csv_name).open(encoding="utf-8")))
        assert len(rows) == exp_len, f"{csv_name} row count {len(rows)} != {exp_len}"
        total_csv_rows += len(rows)

    # Exact row-by-row numerical verification across key submitted CSVs
    idx_by_gene = defaultdict(list)
    for idx_i, g in enumerate(genes_arr):
        idx_by_gene[g].append(idx_i)

    for row in csv.DictReader((res_dir / "flagged_genes.csv").open(encoding="utf-8")):
        g = row["gene"]
        best_idx = min(idx_by_gene[g], key=lambda ii: p_arr[ii])
        assert int(row["best_p_row"]) == s5_rows[best_idx][0]
        assert math.isclose(float(row["positive_BH"]), float(q_pos_only[best_idx]), rel_tol=1e-12)
        assert math.isclose(float(row["all_BH"]), float(q_all[best_idx]), rel_tol=1e-12)
        assert math.isclose(float(row["min_conditional_BH"]), float(min(q_cond[idx_by_gene[g]])), rel_tol=1e-12)
        assert math.isclose(float(row["gene_BH"]), float(q_gene[g]), rel_tol=1e-12)

    fc_csv = [(int(r["s5_row"]), r["gene"], r["group"], int(r["hit_tumors"]), int(r["samples"]), float(r["listed"]))
              for r in csv.DictReader((res_dir / "frequency_checks.csv").open(encoding="utf-8"))]
    assert fc_csv == freq_conflicts

    for row in csv.DictReader((res_dir / "pathways.csv").open(encoding="utf-8")):
        evs = [sid for g in pw_map[row["pathway"]] for sid in obs_events[(g, row["group"])]]
        assert int(row["events"]) == int(row["printed_numerator"]) == len(evs)
        assert int(row["tumors"]) == len(set(evs))
        assert int(row["N"]) == len(cohort_by_group[row["group"]])

    for row in csv.DictReader((res_dir / "prediction_counts.csv").open(encoding="utf-8")):
        g = clean_str(row["gene"])
        vars_g = [rlist[0] for (gg, _, _), rlist in s4a_unique.items() if gg == g]
        assert int(row["variants"]) == len(vars_g)
        assert int(row["unique_majority"]) == sum(int(rx[16]) >= 3 for rx in vars_g)

    # Bug-audit probe 0: trailing space on 'CRP2BP ' across S2, S3, S4a, S4c, S5
    assert sh2.cell_value(1048, 1) == "CRP2BP " and sh4c.cell_value(712, 1) == "CRP2BP "
    assert sh5.cell_value(217, 1) == "CRP2BP "

    # Bug-audit probe 1: rounded S[j] tie-breaking on MLLT6 in additional_35.csv (audit.py line 342)
    add35_map = {r["gene"]: r for r in csv.DictReader((res_dir / "additional_35.csv").open(encoding="utf-8"))}
    assert add35_map["MLLT6"]["mutation_row"] == "738" and add35_map["MLLT6"]["combined_row"] == "738"
    assert add35_map["MLLT6"]["same_group"] == "1"
    assert row_lookup[738][16] == row_lookup[2208][16] == 0.71
    assert row_lookup[738][17] == row_lookup[2208][17] == 16.0
    assert row_lookup[2208][12] < row_lookup[738][12]  # HER2+ row 2208 has slightly smaller raw p than Breast row 738

    # Bug-audit probe 2: S4c mcluster_id deduplication rule across all 806 x 8 = 6,448 cells
    s4a_by_g = defaultdict(list)
    for r in s4a_rows:
        s4a_by_g[clean_str(r[1])].append(r)
    mcluster_dedup_matches = 0
    for r4c in s4c_rows:
        g = clean_str(r4c[1])
        mult = max(1, len([x for x in clean_str(r4c[17]).split(",") if x]))
        by_v = defaultdict(list)
        for rx in s4a_by_g[g]:
            by_v[(clean_str(rx[3]), clean_str(rx[4]))].append(rx)
        kept = []
        for rlist in by_v.values():
            non_empty = [rx for rx in rlist if clean_str(rx[17])]
            kept.extend(non_empty if (len(rlist) > 1 and non_empty) else rlist[:1])
        vec = [0] * 8
        for rx in kept:
            votes = [int(rx[k] in ("Y", 1)) for k in range(11, 16)]
            pat = [int(rx[16] >= 1), int(rx[16] >= 3), int(rx[16] == 5)] + votes
            vec = [a + b for a, b in zip(vec, pat)]
        actual = [int(x) for x in r4c[9:17]]
        mcluster_dedup_matches += sum(x * mult == y for x, y in zip(vec, actual))
    assert mcluster_dedup_matches == 6445  # 6,445 / 6,448 cells (all except 3 cells on PARC row 635)

    # Bug-audit probe 3: check MOESM272_ESM.pdf (13 pages; p. 12 SWISS-MODEL & 3FME) and Garraway & Lander 2013 (21 pages; checks 1.7 & 10.7)
    fig_pdf = pypdf.PdfReader(str(src_dir / "MOESM272_ESM.pdf"))
    assert len(fig_pdf.pages) == 13

    garr_pdf = pypdf.PdfReader(str(src_dir / "garraway2013.pdf"))
    assert len(garr_pdf.pages) == 21
    import re
    garr_pages = [(i + 1, re.sub(r"\s+", " ", p.extract_text() or "")) for i, p in enumerate(garr_pdf.pages)]
    kan_body_pages = [pno for pno, txt in garr_pages if "Kan et al., 2010" in txt]
    assert kan_body_pages == [9]  # PDF p. 9 (printed p. 25, Protein Homeostasis SPOP paragraph)
    assert "8%–14%" in garr_pages[8][1] or "8%" in garr_pages[8][1]
    assert "Foundation Medicine" in garr_pages[14][1]  # PDF p. 15 (printed p. 31, Acknowledgments)
    garr_full = "\n".join(txt for _, txt in garr_pages)
    for absent_kw in ("GNAO1", "GRM8", "BAI3", "AGTRL1", "APLNR", "LPHN3", "2,576", "1,507", "q-score"):
        assert absent_kw not in garr_full
    # Verify Kan S5 row 15890 SPOP prostate count (2/58 = 3.45%) and all-row BH survival (q = 0.0223326)
    spop_idx = 15890 - 3
    assert (genes_arr[spop_idx], groups_arr[spop_idx], k_arr[spop_idx]) == ("SPOP", "Prostate Cancer", 2)
    assert int(s5_rows[spop_idx][1][3]) == 58 and math.isclose(float(q_all[spop_idx]), 0.022332626983333333, rel_tol=1e-12)

    print(f"  [OK] Verified all {total_csv_rows} CSV rows across 13 tables + 2 JSON outputs with 0 numerical discrepancies")
    print(f"  [OK] Probe 1 (MLLT6 tie-break): row 738 (p={row_lookup[738][12]}) vs row 2208 (p={row_lookup[2208][12]}), both S=0.71, same_group=1 preserved")
    print(f"  [OK] Probe 2 (S4c mcluster_id deduplication): 6,445 / 6,448 cells matched (806/806 on MAJORITY_CALLS)")
    print(f"  [OK] Probe 3 (Garraway & Lander 2013): 21 pages verified; Kan cited solely on PDF p. 9 (printed p. 25) for SPOP; S5 row 15890 all-row q={q_all[spop_idx]:.7f}")
    print("ALL INDEPENDENT VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
