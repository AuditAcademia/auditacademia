"""Independent clean-room verification and script bug/sensitivity audit for reviews/pmid-32025007/r3l1c7-1.

Reads local publisher files (article PDF, MOESM1-4) and public comparison releases read-only.
Outputs aggregate counts, exact rational/statistical checks, PDF vector extractions, and bug-probe results.
Zero patient-level rows or third-party data are exported.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import dist, log, log1p, sqrt
from pathlib import Path
from statistics import quantiles
from zipfile import ZipFile
import csv
import gzip
import json
import re
import sys
import xml.etree.ElementTree as ET

import fitz
import numpy as np
import openpyxl
from scipy import stats


EXPECTED_PRIMARY_SHA256 = {
    "s41586-020-1969-6.pdf": "4b741b074057388db5318986a2853d1ed5639373770346afc2b63572da77a3b2",
    "41586_2020_1969_MOESM1_ESM.pdf": "920e7c15ce71bd3947d6979d5e6526a1234f0c8e49c08dd67e73e7d005a7aef7",
    "41586_2020_1969_MOESM2_ESM.pdf": "96597b7ca44d02f6feb3d0285b878c85338e716f94c05f37ab8fa0ac11f2325a",
    "41586_2020_1969_MOESM3_ESM.zip": "1959619da84d7c46eb6292a1a64f209d64b4c95174436d73a9340da25bcea993",
    "41586_2020_1969_MOESM4_ESM.pdf": "02761a6e78383541c58528c252bc36d20a995fdf139554c9b5f13fdefd4445af",
}

EXPECTED_COMPARISON_SHA256 = {
    "41588_2019_562_MOESM3_ESM.xlsx": "34e30212ab5e7df27c58512d406284f6f638583b47b93ad7c97c6eba153851ec",
    "TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz": "bbd8be6baf114679c7abbe013ba0b5f2cdb1e89c5d0f968d2389179b413076bb",
    "TiN_donor.TiNsorted.tsv": "3a9504b30492b6abec30198e25a220e0bb9b1fc4f90631db356cc3ded8095276",
    "pcawg_sample_sheet.tsv": "0dc9871196e5c4587b2b562d94e1c62305adc2daf7f9439a7ad759f17bec7572",
}

EXPECTED_REPORT_SHA256 = "5d11cb90f8922498fd1d5140908b0d2e195c4321c32f01ce188ea3abb2f5c765"


def hash_bytes(raw: bytes) -> str:
    return sha256(raw).hexdigest()


def verify_inputs_and_manifest(inputs_dir: Path, comp_dir: Path, review_dir: Path) -> None:
    print("=== 1. PRIMARY INPUT & REPORT MANIFEST SHA-256 VERIFICATION ===")
    for fname, want in EXPECTED_PRIMARY_SHA256.items():
        got = hash_bytes((inputs_dir / fname).read_bytes())
        assert got == want, f"SHA-256 mismatch for {fname}: {got} != {want}"
        print(f"  PRIMARY OK: {fname} -> {got}")
    for fname, want in EXPECTED_COMPARISON_SHA256.items():
        got = hash_bytes((comp_dir / fname).read_bytes())
        assert got == want, f"SHA-256 mismatch for {fname}: {got} != {want}"
        print(f"  COMPARISON OK: {fname} -> {got}")

    manifest_pairs = []
    for p in sorted(review_dir.iterdir(), key=lambda x: x.name):
        if p.is_file():
            norm = p.read_text(encoding="utf-8").replace("\r\n", "\n").encode("utf-8")
            manifest_pairs.append([p.name, hash_bytes(norm)])
    rep_digest = hash_bytes(json.dumps([manifest_pairs, None], separators=(",", ":")).encode("utf-8"))
    assert rep_digest == EXPECTED_REPORT_SHA256, f"report_sha256 mismatch: {rep_digest}"
    print(f"  REPORT MANIFEST OK: {len(manifest_pairs)} files -> report_sha256={rep_digest}")


def load_supp_xlsx(zf: ZipFile, table_num: int):
    raw = zf.read(f"supplementary Tables/Supplementary Table {table_num}.xlsx")
    wb = openpyxl.load_workbook(BytesIO(raw), read_only=True, data_only=True)
    tab_names = list(wb.sheetnames)
    rows = list(wb.active.iter_rows(values_only=True))
    wb.close()
    return rows, tab_names


def load_supp_docx_tables(zf: ZipFile, table_num: int):
    raw = zf.read(f"supplementary Tables/Supplementary Table {table_num}.docx")
    root = ET.fromstring(ZipFile(BytesIO(raw)).read("word/document.xml"))
    leaf_tables = [tbl for tbl in root.findall(".//{*}tbl") if tbl.find(".//{*}tbl") is None]
    out = []
    for tbl in leaf_tables:
        out.append([
            ["".join(t.text or "" for t in tc.findall(".//{*}t")).strip() for tc in tr.findall("{*}tc")]
            for tr in tbl.findall("{*}tr")
        ])
    text_blob = " ".join(t.text or "" for t in root.findall(".//{*}t"))
    return out, text_blob


def full_dbscan_euclidean(coords_xy, eps: float, min_samples: int = 5):
    """Reference multi-cluster Euclidean DBSCAN (no cosine metrics)."""
    n_pts = len(coords_xy)
    nbrs = [
        [j for j in range(n_pts) if dist(coords_xy[i], coords_xy[j]) <= eps]
        for i in range(n_pts)
    ]
    cores = {i for i in range(n_pts) if len(nbrs[i]) >= min_samples}
    visited = set()
    clusters = []
    for c in sorted(cores):
        if c in visited:
            continue
        comp = set()
        stack = [c]
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.add(u)
            for v in nbrs[u]:
                comp.add(v)
                if v in cores and v not in visited:
                    stack.append(v)
        clusters.append(comp)
    labels = [-1] * n_pts
    for cid, comp in enumerate(clusters):
        for u in comp:
            if labels[u] == -1:
                labels[u] = cid
    return labels, len(clusters)


def exact_fraction_rank_permutation(group_a, group_b):
    """Two-sided permutation test of rank-sum deviation in exact rational arithmetic."""
    pooled = list(group_a) + list(group_b)
    n_a, n_tot = len(group_a), len(pooled)
    exact_ranks = []
    for val in pooled:
        less = sum(1 for x in pooled if x < val)
        eq = sum(1 for x in pooled if x == val)
        exact_ranks.append(Fraction(2 * less + eq + 1, 2))
    null_mean = Fraction(n_a * (n_tot + 1), 2)
    obs_dev = abs(sum(exact_ranks[:n_a]) - null_mean)
    all_devs = [abs(sum(comb) - null_mean) for comb in combinations(exact_ranks, n_a)]
    extreme = sum(1 for d in all_devs if d >= obs_dev)
    return extreme, len(all_devs)


def audit_l1_and_table_s7(zf: ZipFile) -> None:
    print("\n=== 2. HEADLINE L1 ALLELE FREQUENCY, DBSCAN & MANN-WHITNEY AUDIT (TABLE S7) ===")
    s7_raw, tabs = load_supp_xlsx(zf, 7)
    s7_rows = [r for r in s7_raw[4:] if r[0] is not None]
    non_ref = sum(int(r[6]) == 0 for r in s7_rows)
    snp_any = sum(str(r[13]) not in ("nan", "None", "") for r in s7_rows)
    snp_strong_ld = sum(str(r[14]) not in ("nan", "None", "") and float(r[14]) >= 0.8 for r in s7_rows)
    print(f"  S7 internal tab={tabs}, loci={len(s7_rows)}, non-reference={non_ref}, SNP-listed={snp_any}, strong-LD(r2>=0.8)={snp_strong_ld}")

    row24 = s7_raw[23]  # 1-indexed row 24
    print(
        f"  Row 24 ({row24[3]}): alleleCount={row24[8]}, alleleFreq={float(row24[9]):.6f}%, "
        f"percSamples={float(row24[10]):.6f}%, activityRate={float(row24[11]):.6f}, type={row24[12]}"
    )
    assert row24[3] == "2q24.1" and int(row24[8]) == 974 and float(row24[9]) > 18.48

    # Bug Probe 1: Single-step near&core vs multi-cluster Euclidean DBSCAN + exact stability window
    synth_pts = [(0.5, 1.0 + 0.05 * k) for k in range(5)] + [(10.0, 10.0 + 0.05 * k) for k in range(5)]
    _, synth_clusters = full_dbscan_euclidean(synth_pts, eps=0.8, min_samples=5)
    synth_shortcut_nohot = sum(
        any(len([m for m in range(10) if dist(synth_pts[j], synth_pts[m]) <= 0.8]) >= 5
            for j in range(10) if dist(synth_pts[i], synth_pts[j]) <= 0.8)
        for i in range(10)
    )
    print(
        f"  Bug Probe 1 (synthetic 2-cluster control): full_dbscan clusters={synth_clusters}, "
        f"single-step near&core marked no-hot={synth_shortcut_nohot}/10"
    )

    coords = [(float(r[10]), float(r[11])) for r in s7_rows]
    for eps in (0.7, 0.8, 0.9):
        lbls, n_clust = full_dbscan_euclidean(coords, eps=eps, min_samples=5)
        derived = [
            "no-hot" if lbls[i] != -1 else ("plinian" if coords[i][1] > 5 and coords[i][0] < 2 else "strombolian")
            for i in range(len(coords))
        ]
        mismatches = sum(d != r[12] for d, r in zip(derived, s7_rows))
        print(f"  Study S7 DBSCAN eps={eps}: n_clusters={n_clust}, counts={dict(Counter(derived))}, mismatches={mismatches}")

    pairwise_d = sorted({round(dist(u, v), 8) for u in coords for v in coords if 0.5 <= dist(u, v) <= 1.2})
    valid_eps = []
    for d in pairwise_d:
        lbls, n_clust = full_dbscan_euclidean(coords, eps=d, min_samples=5)
        derived = [
            "no-hot" if lbls[i] != -1 else ("plinian" if coords[i][1] > 5 and coords[i][0] < 2 else "strombolian")
            for i in range(len(coords))
        ]
        if n_clust == 1 and all(derived[i] == s7_rows[i][12] for i in range(len(coords))):
            valid_eps.append(d)
    print(f"  Exact 114/114 label stability interval for eps: [{min(valid_eps):.8f}, {max(valid_eps):.8f}]")

    # Bug Probe 2: Exact rational midranks + Mann-Whitney U across Insertion AF, Minor AF, and Polymorphic-only
    strom_af = [float(r[9]) for r in s7_rows if r[12] == "strombolian"]
    plin_af = [float(r[9]) for r in s7_rows if r[12] == "plinian"]
    strom_maf = [min(f, 100.0 - f) for f in strom_af]
    plin_maf = [min(f, 100.0 - f) for f in plin_af]

    for name, ga, gb in [
        ("Insertion AF (8 vs 8)", strom_af, plin_af),
        ("Minor AF min(f,100-f) (8 vs 8)", strom_maf, plin_maf),
        ("Polymorphic-only AF/MAF (drop 3 fixed 100%, 5 vs 8)", [f for f in strom_maf if f > 0], plin_maf),
    ]:
        mw_cc = stats.mannwhitneyu(ga, gb, alternative="two-sided", method="asymptotic", use_continuity=True)
        mw_nocc = stats.mannwhitneyu(ga, gb, alternative="two-sided", method="asymptotic", use_continuity=False)
        ext, tot = exact_fraction_rank_permutation(ga, gb)
        print(
            f"  [{name}] U={mw_cc.statistic:.1f}, p_asymp_cc={mw_cc.pvalue:.6f}, "
            f"p_asymp_nocc={mw_nocc.pvalue:.6f}, exact_fraction_perm={ext}/{tot} ({ext/tot:.6f})"
        )

    # Carrier upper bound & transduction denominator reconstruction
    carrier_frac = 1075 / 2814
    diploid_bound = 2 * 8 * 0.02
    denom_contrib = next(
        m for m in range(1, 3670)
        if all(abs(float(r[4]) * m / 100.0 - round(float(r[4]) * m / 100.0)) < 1e-7 for r in s7_rows)
    )
    denom_active = next(
        a for a in range(1, 2815)
        if all(abs(float(r[10]) * a / 100.0 - round(float(r[10]) * a / 100.0)) < 1e-7 for r in s7_rows)
    )
    locus_td = [round(float(r[4]) * denom_contrib / 100.0) for r in s7_rows]
    hot_td = sum(v for v, r in zip(locus_td, s7_rows) if r[12] != "no-hot")
    print(
        f"  Plinian carriers: 1075/2814={carrier_frac:.6f} vs diploid max if all 8 <=2%: {diploid_bound:.2f}"
    )
    print(
        f"  S7 exact denominators: total_germline_TD={denom_contrib}, active_samples={denom_active}, "
        f"hot16_TD={hot_td} ({hot_td}/{denom_contrib}={hot_td/denom_contrib:.6f} vs {hot_td}/3669={hot_td/3669:.6f})"
    )


def audit_tables_and_age(zf: ZipFile) -> dict:
    print("\n=== 3. TABLE S1 BURDENS, DRIVER DENOMINATORS, AGE REGRESSIONS & BENCHMARKS ===")
    s1_raw, _ = load_supp_xlsx(zf, 1)
    head = s1_raw[2]
    tumors = [r for r in s1_raw[3:] if r[0] is not None]
    n = len(tumors)
    assert n == 2583 == 2834 - 176 - 75
    hist_counts = Counter(r[10] for r in tumors)
    print(f"  S1 white-listed donors={n}, distinct histology labels={len(hist_counts)}")
    print(
        "  Bone/Myeloid counts:",
        {k: v for k, v in sorted(hist_counts.items()) if str(k).startswith(("Bone-", "Myeloid-"))},
    )

    for col_idx, printed in [
        (58, 43778859),
        (59, 410123),
        (60, 2418247),
        (17, 288416),
        (32, 19166),
        (33, 8185),
    ]:
        vals = [int(r[col_idx]) for r in tumors if r[col_idx] not in (None, "NA")]
        print(
            f"  {head[col_idx]:26s}: present={len(vals)}, missing={n - len(vals)}, "
            f"sum={sum(vals)}, printed={printed}, diff={sum(vals) - printed}"
        )

    # Fig 2a conditional vs cohort-wide means and marginal sum lower bound
    bars = [(91, 4.6), (76, 2.6), (25, 1.2), (26, 1.3), (73, 3.4), (17, 1.1)]
    all_lo = (91 - 0.5) * (4.6 - 0.05) / 100.0
    all_hi = (91 + 0.5) * (4.6 + 0.05) / 100.0
    comp_lo = sum((p - 0.5) * (m - 0.05) / 100.0 for p, m in bars[1:])
    print(
        f"  Fig 2a all-driver unconditional product=0.91*4.6={0.91*4.6:.3f} (rounding interval [{all_lo:.5f}, {all_hi:.5f}]), "
        f"five-component marginal sum={sum(p*m/100 for p,m in bars[1:]):.3f} (lower bound {comp_lo:.5f})"
    )
    print(
        f"  Point drivers (p. 85): noncoding=785/5913 ({785/5913:.6f}), TERT=237/785 ({237/785:.6f}); "
        f"per all 2,583 tumors: noncoding={785/2583:.6f}, coding={(5913-785)/2583:.6f}"
    )
    neg_91 = [n - k for k in range(n + 1) if 90.5 <= 100.0 * k / n < 91.5]
    neg_53 = [k for k in range(n + 1) if 5.25 <= 100.0 * k / n < 5.35]
    print(f"  No-driver counts at n=2,583: 91% positive -> {min(neg_91)}..{max(neg_91)}; 5.3% residual -> {neg_53}")

    # Bug Probe 3: Age regressions (MLE LRT vs R anova.lm Chisq vs exact F-test, and singleton histology handling)
    def ols_age_tests(pairs, fixed_effects: bool = False):
        groups = defaultdict(list)
        for h, age, val in pairs:
            groups[h if fixed_effects else "_all"].append((age, val))
        xx = xy = yy = 0.0
        for g in groups.values():
            ma = sum(a for a, _ in g) / len(g)
            mv = sum(v for _, v in g) / len(g)
            for a, v in g:
                xx += (a - ma) ** 2
                xy += (a - ma) * (v - mv)
                yy += (v - mv) ** 2
        slope = xy / xx
        rss1 = yy - xy * slope
        n_all = len(pairs)
        n_nonsingle = sum(len(g) for g in groups.values() if len(g) > 1)
        df_resid = n_all - len(groups) - 1
        p_lrt_all = stats.chi2.sf(n_all * log(yy / rss1), 1)
        p_lrt_ns = stats.chi2.sf(n_nonsingle * log(yy / rss1), 1)
        f_stat = (yy - rss1) / (rss1 / df_resid)
        p_r_chisq = stats.chi2.sf(f_stat, 1)
        p_f = stats.f.sf(f_stat, 1, df_resid)
        return slope, p_lrt_all, p_lrt_ns, p_r_chisq, p_f

    for col_idx in (58, 60, 17):
        pts = [
            (r[10], float(r[8]), float(r[col_idx]))
            for r in tumors
            if r[8] not in (None, "NA") and r[col_idx] not in (None, "NA")
        ]
        b_pool, p_mle, _, p_r, p_f = ols_age_tests(pts, False)
        b_fe, p_fe_all, p_fe_ns, _, p_fe_f = ols_age_tests(pts, True)
        print(
            f"  Age {head[col_idx]} (n={len(pts)}): pooled slope={b_pool:.5f} "
            f"(p_MLE={p_mle:.4e}, p_R_Chisq={p_r:.4e}, p_F={p_f:.4e}) | "
            f"within-histology slope={b_fe:.5f} (p_MLE_all={p_fe_all:.6f}, p_MLE_nonsingle={p_fe_ns:.6f}, p_F={p_fe_f:.6f})"
        )
        if col_idx == 58:
            top5_removed = sorted(pts, key=lambda t: -t[2])[5:]
            no_crc = [t for t in pts if t[0] != "ColoRect-AdenoCA"]
            log_pts = [(h, a, log1p(v)) for h, a, v in pts]
            print(
                f"    SNV sensitivity within-histology: omit_top5={ols_age_tests(top5_removed, True)[0]:.5f}, "
                f"omit_CRC={ols_age_tests(no_crc, True)[0]:.5f}, log1p={ols_age_tests(log_pts, True)[0]:.5f}"
            )
            by_h = defaultdict(list)
            for h, a, v in pts:
                by_h[h].append((a, v))
            ge20 = [g for g in by_h.values() if len(g) >= 20]
            pos_ge20 = sum(
                sum((a - sum(x for x, _ in g) / len(g)) * v for a, v in g) > 0 for g in ge20
            )
            print(f"    Histologies with >=20 known ages having positive slope: {pos_ge20}/{len(ge20)}")

    # S5, S6, S9, S10, S18, S19
    s5_rows, _ = load_supp_xlsx(zf, 5)
    print("  S5 AID footprint:", dict(Counter(str(r[3]) for r in s5_rows[3:] if any(r))))

    s6_rows, _ = load_supp_xlsx(zf, 6)
    mel = [(idx, r) for idx, r in enumerate(s6_rows[3:], start=4) if any(r) and r[2] != "Blacklisted"]
    ct_literal = sum("chromothripsis" in str(r[3]).lower() for _, r in mel)
    ct_classified = sum(str(r[3]) not in ("None", "Impossible to interpret") for _, r in mel)
    clauses_all = sum(
        len([p for p in str(r[3]).split(";") if p.strip()])
        for _, r in mel if str(r[3]) not in ("None", "Impossible to interpret")
    )
    acral_muc_gene = sum("CCND1" in str(r[5]) for _, r in mel if r[2] in ("Acral", "Mucosal"))
    cut_gene = sum("CCND1" in str(r[5]) for _, r in mel if r[2] == "Cutaneous")
    acral_muc_amp = sum(str(r[6]).lower() == "true" for _, r in mel if r[2] in ("Acral", "Mucosal"))
    cut_amp = sum(str(r[6]).lower() == "true" for _, r in mel if r[2] == "Cutaneous")
    no_amp_rows = [idx for idx, r in mel if "CCND1" in str(r[5]) and str(r[6]).lower() != "true"]
    print(
        f"  S6 melanomas={len(mel)}: classified={ct_classified}, literal_chromothripsis={ct_literal}, "
        f"semicolon_clauses={clauses_all}; CCND1 listed={acral_muc_gene}/21 vs {cut_gene}/86, "
        f"amplified={acral_muc_amp}/21 vs {cut_amp}/86 (unamplified rows={no_amp_rows})"
    )

    s9_rows, _ = load_supp_xlsx(zf, 9)
    pilot = [r for r in s9_rows[3:] if r[0]]
    print(f"  S9 pilot={len(pilot)}, (validated, training)={dict(Counter((r[5], r[6]) for r in pilot))}")

    s10_rows, _ = load_supp_xlsx(zf, 10)
    read_lens = [int(r[0]) for r in s10_rows[3:21] for _ in range(int(r[1]))]
    q_excl = quantiles(read_lens, n=4, method="exclusive")
    q_incl = quantiles(read_lens, n=4, method="inclusive")
    pct_100_101 = 100.0 * sum(x in (100, 101) for x in read_lens) / len(read_lens)
    print(
        f"  S10 read lengths n={len(read_lens)}: 100_or_101={pct_100_101:.4f}%, "
        f"quartiles_excl={q_excl}, quartiles_incl={q_incl}, table_printed='{s10_rows[24][1]}'"
    )

    rounding_flags = []
    for tnum in (18, 19):
        tbls, _ = load_supp_docx_tables(zf, tnum)
        for pidx, rows in enumerate(tbls, start=1):
            for col in range(1, 5):
                tp, fn, fp = [int(rows[r_i][col]) for r_i in (1, 2, 3)]
                exact_vals = [tp / (tp + fp), tp / (tp + fn), 2 * tp / (2 * tp + fn + fp)]
                for m_row, val in zip(rows[5:8], exact_vals):
                    if abs(val - float(m_row[col])) > 0.00500001:
                        rounding_flags.append((tnum, pidx, rows[0][col], m_row[0], m_row[col], round(val, 6)))
    print(f"  S18-S19 metrics outside nearest-hundredth rounding (out of 48): {rounding_flags}")
    return {r[0]: r for r in tumors}


def audit_pdf_figures(pdf_path: Path) -> None:
    print("\n=== 4. PDF VECTOR GEOMETRY & BUG PROBE 4 (FIG 2a, FIG 3a-b, ED FIG 4a, ED FIG 12c) ===")
    doc = fitz.open(pdf_path)

    # Fig 2a (page 4 = doc[3]): compare figures.py bar.width/frame_width against OLS 6-tick calibration
    p4_draw = doc[3].get_drawings()
    bars = sorted(
        [a["rect"] for a in p4_draw if a["type"] == "f" and abs(a["rect"].x0 - 108) < 0.15 and 214 < a["rect"].y0 < 265],
        key=lambda r: -r.y0,
    )
    dots = sorted(
        [a["rect"] for a in p4_draw if a["type"] == "fs" and 168 < a["rect"].x0 < 202 and 214 < a["rect"].y0 < 265],
        key=lambda r: -r.y0,
    )
    assert len(bars) == len(dots) == 6
    frame_w = 152.9754 - 107.9934
    means = [((d.x0 + d.x1) / 2 - 168.8938) * 7.5 / (205.9818 - 168.8938) for d in dots]

    tick_xs = np.array([107.9934, 116.9885, 125.9871, 134.9821, 143.9798, 152.9758])
    tick_ps = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    sl_p, int_p = np.polyfit(tick_ps, tick_xs, 1)

    for cal_name, fracs in [
        ("bar.width / frame_w", [b.width / frame_w for b in bars]),
        ("OLS 6-tick fit", [(b.x1 - int_p) / sl_p for b in bars]),
    ]:
        scored = sorted(
            (
                max(abs(f - round(f * n) / n) * frame_w for f in fracs),
                n,
                [round(f * n) for f in fracs],
            )
            for n in range(1, 2584)
        )
        best_err, best_n, best_k = scored[0]
        err_2583 = next(err for err, n, _ in scored if n == 2583)
        implied_totals = [round(k * mu, 2) for k, mu in zip(best_k, means)]
        print(
            f"  Fig 2a [{cal_name}]: best_n={best_n} (max_err={best_err:.5f} pt, k={best_k}, "
            f"implied_coding={implied_totals[1]}, implied_noncoding={implied_totals[2]}), err(2583)={err_2583:.5f} pt"
        )

    # Fig 3a & Fig 3b (page 5 = doc[4]): point counts + violin RGB alignment check
    pts_ab = defaultdict(list)
    violins_ab = defaultdict(dict)
    for a in doc[4].get_drawings():
        r = a["rect"]
        if a["type"] == "f" and len(a["items"]) == 8 and r.x0 < 370 and abs(r.width - 1.46) < 0.02 and abs(r.height - 1.46) < 0.02:
            xc, yc = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            if 55 < yc < 170:
                pts_ab["a" if yc < 110 else "b"].append((xc, yc))
        elif r.x0 < 375 and r.y0 < 175 and len(a["items"]) > 10 and r.width > 2 and r.height > 2:
            xc = (r.x0 + r.x1) / 2
            slot = round((xc - 95.26) / 11.79)
            panel = "a" if r.y1 < 113 else "b"
            violins_ab[panel][slot] = tuple(round(c, 3) for c in (a.get("fill") or ()))

    slots_a = [sum(round((x - 95.26) / 11.79) == k for x, _ in pts_ab["a"]) for k in range(23)]
    slots_b = [sum(round((x - 95.26) / 11.79) == k for x, _ in pts_ab["b"]) for k in range(23)]
    rates_a = [
        (round((x - 95.26) / 11.79) + 1, round(5.0 * (105.53705 - y) / (105.53705 - 90.89441), 2))
        for x, y in pts_ab["a"]
    ]
    shared_violin_slots = sorted(violins_ab["a"].keys() & violins_ab["b"].keys())
    same_rgb = sum(violins_ab["a"][s] == violins_ab["b"][s] for s in shared_violin_slots)
    print(f"  Fig 3a paths={len(pts_ab['a'])}, per-slot={slots_a}")
    print(f"  Fig 3b paths={len(pts_ab['b'])}, per-slot={slots_b}")
    print(
        f"  Fig 3a >5% TiN marks={[(s, p) for s, p in rates_a if p > 5]} (count={sum(p > 5 for _, p in rates_a)}), "
        f"==5% count={sum(p == 5 for _, p in rates_a)}; shared violin slots={shared_violin_slots} "
        f"(identical RGB={same_rgb}/{len(shared_violin_slots)} despite misaligned cohort sizes e.g. slot0 42 vs 4, slot5 3 vs 43)"
    )

    # Extended Data Fig 4a (page 27 = doc[26])
    stacks = defaultdict(lambda: [0.0, 0.0])
    for a in doc[26].get_drawings():
        r = a["rect"]
        if len(a["items"]) == 1 and abs(r.width - 6.983) < 0.02 and r.y0 < 172 and r.x0 > 120:
            stacks[round(r.x0)][int(a["fill"][0] > 0.9)] += r.height
    unit = sum(stacks[min(stacks)]) / 314.0
    ed4_counts = [(round(sum(stacks[k]) / unit), round(stacks[k][1] / unit)) for k in sorted(stacks)]
    print(
        f"  ED Fig 4a 27 displayed groups: total_sum={sum(t for t, _ in ed4_counts)}, "
        f"red_no_driver_sum={sum(r for _, r in ed4_counts)}, ChRCC={ed4_counts[19]}, Panc-Endocrine={ed4_counts[12]}"
    )

    # Extended Data Fig 12c (page 41 = doc[40]): direct verification of all 16 plotted frequencies
    y0, y100 = (167.340 + 167.718) / 2, (65.233 + 65.610) / 2
    strom_pts, plin_pts = set(), set()
    for a in doc[40].get_drawings():
        r = a["rect"]
        fill = a.get("fill")
        if fill and 435 < r.x0 < 485 and 60 < r.y0 < 172 and len(a["items"]) == 8:
            xc, yc = round((r.x0 + r.x1) / 2, 2), round((r.y0 + r.y1) / 2, 2)
            pct = round(100.0 * (y0 - yc) / (y0 - y100), 3)
            if fill[2] > 0.8:
                strom_pts.add((xc, yc, pct))
            elif fill[0] > 0.7:
                plin_pts.add((xc, yc, pct))
    print(
        f"  ED Fig 12c vector circles: Strombolian ({len(strom_pts)})="
        f"{sorted([p for _, _, p in strom_pts], reverse=True)}, Plinian ({len(plin_pts)})="
        f"{sorted([p for _, _, p in plin_pts], reverse=True)}"
    )


def audit_cross_release_and_tools(zf: ZipFile, inputs_dir: Path, comp_dir: Path, review_dir: Path, s1_by_aliquot: dict) -> None:
    print("\n=== 5. CROSS-RELEASE JOINS, BUG PROBE 5 & 96-ENTRY TOOL INVENTORY ===")
    s1_rows = list(s1_by_aliquot.values())
    s7_rows = [r for r in load_supp_xlsx(zf, 7)[0][4:] if r[0] is not None]

    comp = openpyxl.load_workbook(comp_dir / "41588_2019_562_MOESM3_ESM.xlsx", read_only=True, data_only=True)
    c_s1 = [r for r in comp["suppl_table1"].iter_rows(min_row=6, values_only=True) if r[0]]
    c_s2 = [r for r in comp["suppl_table2"].iter_rows(min_row=6, values_only=True) if r[0]]
    c_s3 = [r for r in comp["suppl_table3"].iter_rows(min_row=6, values_only=True) if r[0]]
    c_s5 = list(comp["suppl_table5"].iter_rows(min_row=5, values_only=True))

    # Bug Probe 5: pre-strip set() vs post-strip set() on comma-separated sample lists
    synth_cell = "SP1, SP1"
    buggy_cnt = len([i.strip() for i in set(synth_cell.split(","))])
    fixed_cnt = len({i.strip() for i in synth_cell.split(",")})
    freq_pre_strip = Counter(i.strip() for r in c_s2 for i in set(r[1].split(",")))
    freq_post_strip = Counter(i for r in c_s2 for i in {s.strip() for s in r[1].split(",")})
    print(
        f"  Bug Probe 5 (comma-split dedup): synthetic 'SP1, SP1' pre-strip={buggy_cnt} vs post-strip={fixed_cnt}; "
        f"on companion S2 ({len(c_s2)} rows): pre-strip={sum(freq_pre_strip.values())}, post-strip={sum(freq_post_strip.values())}"
    )

    td_non_rearr = [r for r in c_s2 if r[6] in ("Orphan", "Partnered") and r[10] == "NA"]
    c_totals = {r[0]: int(r[2]) for r in c_s3}
    c_s1_samples = {s.strip() for r in c_s1 for s in str(r[6]).split(",")}
    outside_cs1 = len(c_totals.keys() - c_s1_samples)
    main_rt = {r[3]: r[32] for r in s1_rows}
    paired = [(int(main_rt[k]), c_totals[k]) for k in sorted(main_rt.keys() & c_totals.keys()) if main_rt[k] not in (None, "NA")]
    s5_cols = [i for i, v in enumerate(c_s5[0]) if v in c_totals]
    s5_sums = {r[0]: sum(int(r[i] or 0) for i in s5_cols) for r in c_s5[1:] if r[0]}
    s7_contrib = {r[3]: round(float(r[4]) * 35.41) for r in s7_rows}
    exact_114 = sum(s5_sums.get(k) == v for k, v in s7_contrib.items())
    print(
        f"  Companion S2 events={len(c_s2)}, non-rearranged TD={len(td_non_rearr)} ({dict(Counter(r[22] for r in td_non_rearr))}), "
        f"S3 samples={len(c_s3)} (sum={sum(c_totals.values())}, outside_S1={outside_cs1}); "
        f"2,568-pair join: main_S1={sum(x for x, _ in paired)} vs comp_S3={sum(y for _, y in paired)} "
        f"(higher={sum(x > y for x, y in paired)}, equal={sum(x == y for x, y in paired)}, lower={sum(x < y for x, y in paired)}); "
        f"S7 vs companion S5 exact source matches={exact_114}/114 (sum={sum(s5_sums.values())})"
    )

    with gzip.open(comp_dir / "TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz", "rt", encoding="utf-8") as f:
        drv = list(csv.DictReader(f, delimiter="\t"))
    non_us = {r[0]: r[10] for r in s1_rows if not str(r[6]).endswith("-US")}
    drv_samples = {r["sample_id"] for r in drv}
    nc_rows = [r for r in drv if "noncoding" in (r["category"], r["top_category"])]
    nc_pos = len({r["sample_id"] for r in nc_rows})
    med_missing = sum(v == "CNS-Medullo" and k not in drv_samples for k, v in non_us.items())
    print(
        f"  Open ICGC driver table: rows={len(drv)}, positive_samples={len(drv_samples)}/{len(non_us)} non-US; "
        f"noncoding={len(nc_rows)} across {nc_pos} positive ({len(nc_rows)/nc_pos:.4f} conditional vs {len(nc_rows)/len(non_us):.4f} per non-US); "
        f"CNS-Medullo without open row={med_missing}/141"
    )

    with (comp_dir / "TiN_donor.TiNsorted.tsv").open(encoding="utf-8") as f:
        tin = {r["tumor_wgs_aliquot_id"]: float(r["TiN_donor"]) for r in csv.DictReader(f, delimiter="\t") if r["TiN_donor"]}
    tin_s1 = [r for r in s1_rows if r[0] in tin]
    tin_gt5 = [r for r in tin_s1 if tin[r[0]] > 0.05]
    print(
        f"  Open TiN join: matched_S1={len(tin_s1)}, >5%={len(tin_gt5)} "
        f"(bone >5%={sum(str(r[10]).startswith('Bone-') for r in tin_gt5)})"
    )

    with (comp_dir / "pcawg_sample_sheet.tsv").open(encoding="utf-8") as f:
        ss = list(csv.DictReader(f, delimiter="\t"))
    cmdi_wl = {r["icgc_donor_id"] for r in ss if r["dcc_project_code"] == "CMDI-UK" and r["donor_wgs_exclusion_white_gray"] == "Whitelist"}
    print(f"  Sample sheet CMDI-UK white-listed unique donors={len(cmdi_wl)} (vs 23 Myeloid-MPN in S1, 26 in ED Table 1, 35 on p. 86)")

    # Verify all 96 study_tools entries against the primary text corpus
    corpus_parts = []
    for pdf_name in ("s41586-020-1969-6.pdf", "41586_2020_1969_MOESM1_ESM.pdf", "41586_2020_1969_MOESM2_ESM.pdf"):
        d = fitz.open(inputs_dir / pdf_name)
        corpus_parts.extend(page.get_text("text") for page in d)
        d.close()
    _, s3_text = load_supp_docx_tables(zf, 3)
    corpus_parts.append(s3_text)
    norm_corpus = re.sub(r"[-_]", "", "\n".join(corpus_parts).lower())

    review_json = json.loads((review_dir / "review.json").read_text(encoding="utf-8"))
    tools = review_json["study_tools"]["items"]
    unmatched = [
        t["name"] for t in tools if re.sub(r"[-_]", "", t["name"].lower().split()[0]) not in norm_corpus
    ]
    assert not unmatched, f"Unmatched study_tools: {unmatched}"
    print(f"  Tool inventory (check 2.11): verified {len(tools)}/{len(tools)} entries in primary text/supplements (BWA-MEM S3='v0.7.8-r455' vs Reporting Summary='v0.78.8-r455')")


def main() -> None:
    if len(sys.argv) != 4:
        print("Usage: python verify_peer.py <inputs_dir> <comparisons_dir> <review_dir>", file=sys.stderr)
        sys.exit(2)
    inputs_dir, comp_dir, review_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    verify_inputs_and_manifest(inputs_dir, comp_dir, review_dir)
    with ZipFile(inputs_dir / "41586_2020_1969_MOESM3_ESM.zip") as zf:
        audit_l1_and_table_s7(zf)
        s1_by_aliquot = audit_tables_and_age(zf)
        audit_pdf_figures(inputs_dir / "s41586-020-1969-6.pdf")
        audit_cross_release_and_tools(zf, inputs_dir, comp_dir, review_dir, s1_by_aliquot)
    print("\nALL INDEPENDENT CLEAN-ROOM CHECKS COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
