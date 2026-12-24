"""Independent peer-view reconstruction for PMID 32025007 (PCAWG, Nature 2020).

Reads local publisher PDFs/tables and public PCAWG/companion comparison files
read-only and emits aggregate verification metrics only (no patient rows).

Usage:
    python verify_pmid_32025007.py <paper_dir> <comparisons_dir> [report_dir]
"""
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
import math
from pathlib import Path
import re
from statistics import quantiles
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
import openpyxl
from scipy import stats


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text_lf(path: Path) -> str:
    text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    return sha256(text.encode("utf-8")).hexdigest()


def load_xlsx_from_zip(zf: ZipFile, num: int):
    raw = zf.read(f"supplementary Tables/Supplementary Table {num}.xlsx")
    wb = openpyxl.load_workbook(BytesIO(raw), read_only=True, data_only=True)
    rows = list(wb.active.values)
    wb.close()
    return rows


def ols_fe_lr_and_f(rows, grouped: bool = False):
    groups = defaultdict(list)
    for k, x, y in rows:
        groups[k if grouped else "_all"].append((x, y))
    dx, dy = [], []
    for pts in groups.values():
        mx = sum(a for a, _ in pts) / len(pts)
        my = sum(b for _, b in pts) / len(pts)
        for a, b in pts:
            dx.append(a - mx)
            dy.append(b - my)
    dx = np.asarray(dx, dtype=float)
    dy = np.asarray(dy, dtype=float)
    sxx = float(np.dot(dx, dx))
    sxy = float(np.dot(dx, dy))
    syy = float(np.dot(dy, dy))
    slope = sxy / sxx
    rss1 = syy - slope * sxy
    n = len(rows)
    lr = n * math.log(syy / rss1)
    p_lr = float(stats.chi2.sf(lr, 1))
    df2 = n - len(groups) - 1
    f_stat = ((syy - rss1) / 1.0) / (rss1 / df2)
    p_f = float(stats.f.sf(f_stat, 1, df2))
    return slope, p_lr, p_f


def main():
    if len(sys.argv) < 3:
        raise SystemExit(
            "Usage: python verify_pmid_32025007.py <paper_dir> <comparisons_dir> [report_dir]"
        )
    paper_dir = Path(sys.argv[1])
    comp_dir = Path(sys.argv[2])
    report_dir = Path(sys.argv[3]) if len(sys.argv) >= 4 else None

    print("=== 0. INPUT SHA-256 MANIFEST ===")
    for fname in [
        "s41586-020-1969-6.pdf",
        "41586_2020_1969_MOESM1_ESM.pdf",
        "41586_2020_1969_MOESM2_ESM.pdf",
        "41586_2020_1969_MOESM3_ESM.zip",
        "41586_2020_1969_MOESM4_ESM.pdf",
    ]:
        p = paper_dir / fname
        print(f"  {fname}: {sha256_file(p)}")
    for fname in [
        "41588_2019_562_MOESM3_ESM.xlsx",
        "TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz",
        "TiN_donor.TiNsorted.tsv",
        "pcawg_sample_sheet.tsv",
    ]:
        p = comp_dir / fname
        print(f"  {fname}: {sha256_file(p)}")

    if report_dir is not None:
        print("\n=== 0b. FIRST-REVIEW FILE SHA-256 (LF-NORMALIZED) ===")
        for p in sorted(report_dir.iterdir()):
            if p.is_file():
                print(f"  {p.name}: {sha256_text_lf(p)}")

    zf = ZipFile(paper_dir / "41586_2020_1969_MOESM3_ESM.zip")

    # 1. Table S1 pan-cancer counts & cohort structure
    print("\n=== 1. TABLE S1 (WHITE-LISTED COHORT & BURDENS) ===")
    s1_raw = load_xlsx_from_zip(zf, 1)
    s1_head = list(s1_raw[2])
    s1 = s1_raw[3:]
    n_s1 = len(s1)
    assert n_s1 == 2834 - 176 - 75 == 2583
    assert len({r[0] for r in s1}) == len({r[2] for r in s1}) == len({r[3] for r in s1}) == n_s1
    hist_counts = Counter(r[10] for r in s1)
    print(f"  rows={n_s1}, unique_donors={n_s1}, histology_labels={len(hist_counts)}")
    print(
        "  bone_myeloid="
        + str(
            {
                k: v
                for k, v in sorted(hist_counts.items())
                if k.startswith(("Bone-", "Myeloid-"))
            }
        )
    )
    for col_name, paper_total in [
        ("all.SNVs", 43778859),
        ("all.MNVs", 410123),
        ("all.Indels", 2418247),
        ("SV.events", 288416),
        ("Retrotransposon.insertions", 19166),
        ("Mitochondrial.mutations", 8185),
    ]:
        j = s1_head.index(col_name)
        vals = [int(r[j]) for r in s1 if r[j] not in (None, "NA")]
        extra = ""
        if col_name == "Retrotransposon.insertions":
            extra = f", positive={sum(v > 0 for v in vals)}, zeros={vals.count(0)}"
        print(
            f"  {col_name}: n={len(vals)}, missing={n_s1 - len(vals)}, "
            f"sum={sum(vals)}, paper={paper_total}, diff={sum(vals) - paper_total}{extra}"
        )
    for c_col, nc_col, all_col in [
        ("Coding.SNVs", "Non.coding.SNVs", "all.SNVs"),
        ("Coding.MNVs", "Non.coding.MNVs", "all.MNVs"),
        ("Coding.Indels", "Non.coding.Indels", "all.Indels"),
    ]:
        ic, inc, ia = s1_head.index(c_col), s1_head.index(nc_col), s1_head.index(all_col)
        mism = sum(int(r[ic]) + int(r[inc]) != int(r[ia]) for r in s1)
        print(f"  {c_col}+{nc_col}!={all_col}: {mism}")

    # Sample sheet MPN / CMDI-UK audit
    with (comp_dir / "pcawg_sample_sheet.tsv").open(encoding="utf-8") as f:
        ss = list(csv.DictReader(f, delimiter="\t"))
    cmdi = [r for r in ss if r["dcc_project_code"] == "CMDI-UK"]
    cmdi_donors = {r["icgc_donor_id"]: r["donor_wgs_exclusion_white_gray"] for r in cmdi}
    cmdi_tumour_wgs = {
        r["icgc_sample_id"]
        for r in cmdi
        if "tumour" in r["dcc_specimen_type"].lower() and r["library_strategy"] == "WGS"
    }
    print(
        f"  pcawg_sample_sheet: rows={len(ss)}, unique_donors={len({r['icgc_donor_id'] for r in ss})}, "
        f"CMDI-UK_donors={len(cmdi_donors)} ({dict(Counter(cmdi_donors.values()))}), "
        f"CMDI-UK_tumour_WGS_samples={len(cmdi_tumour_wgs)}"
    )

    # 2. Table S7 (Headline: L1 source elements, DBSCAN, MAF vs alleleFreq)
    print("\n=== 2. TABLE S7 (L1 SOURCE ELEMENTS & HEADLINE) ===")
    s7 = load_xlsx_from_zip(zf, 7)[4:]
    print(
        f"  loci={len(s7)}, non_ref={sum(int(r[6]) == 0 for r in s7)}, "
        f"ref={sum(int(r[6]) == 1 for r in s7)}, fixed_100pct={sum(float(r[9]) == 100.0 for r in s7)}"
    )
    coords = [(float(r[10]), float(r[11])) for r in s7]
    for eps in (0.7, 0.8, 0.9):
        nbrs = [{j for j, q in enumerate(coords) if math.dist(p, q) <= eps} for p in coords]
        core = {i for i, nb in enumerate(nbrs) if len(nb) >= 5}
        pred = [
            "no-hot" if (nb & core) else ("plinian" if rate > 5 and pct < 2 else "strombolian")
            for nb, (pct, rate) in zip(nbrs, coords)
        ]
        mism = sum(a != b[12] for a, b in zip(pred, s7))
        print(f"  DBSCAN eps={eps}: {dict(Counter(pred))}, mismatches_vs_S7={mism}")

    strom_rows = [(i, r) for i, r in enumerate(s7, 5) if r[12] == "strombolian"]
    plin_rows = [(i, r) for i, r in enumerate(s7, 5) if r[12] == "plinian"]
    plin_gt2 = [(i, r[3], int(r[8]), float(r[9]), float(r[10]), float(r[11])) for i, r in plin_rows if float(r[9]) > 2.0]
    plin_ac_all = sum(int(r[8]) for _, r in plin_rows)
    plin_ac_other7 = sum(int(r[8]) for _, r in plin_rows if r[3] != "2q24.1")
    print(f"  Plinian >2% alleleFreq: {plin_gt2}")
    print(
        f"  Plinian alleleCount sum={plin_ac_all} (2q24.1={plin_ac_all - plin_ac_other7}, other_7={plin_ac_other7}); "
        f"carrier_rate=1075/2814={1075/2814:.6f}, union_bound_if_all<=2%={8*2*0.02:.2f}"
    )

    strom_af = [float(r[9]) for _, r in strom_rows]
    plin_af = [float(r[9]) for _, r in plin_rows]
    for label, a, b in [
        ("insertion_alleleFreq", strom_af, plin_af),
        ("minor_alleleFreq", [min(v, 100.0 - v) for v in strom_af], [min(v, 100.0 - v) for v in plin_af]),
    ]:
        u_cc = stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=True)
        u_nocc = stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=False)
        ranks = stats.rankdata(a + b)
        dev = abs(float(np.sum(ranks[:8])) - 68.0)
        null_devs = [abs(sum(c) - 68.0) for c in combinations(ranks, 8)]
        extreme = sum(d >= dev - 1e-12 for d in null_devs)
        print(
            f"  MWU {label}: U={u_cc.statistic:.1f}, p_asym_cc={u_cc.pvalue:.6f}, "
            f"p_asym_nocc={u_nocc.pvalue:.6f}, perm={extreme}/{len(null_devs)} ({extreme/len(null_devs):.6f})"
        )

    m_td = next(
        k
        for k in range(1, 3670)
        if all(abs(float(r[4]) * k / 100.0 - round(float(r[4]) * k / 100.0)) < 1e-7 for r in s7)
    )
    a_act = next(
        k
        for k in range(1, 2815)
        if all(abs(float(r[10]) * k / 100.0 - round(float(r[10]) * k / 100.0)) < 1e-7 for r in s7)
    )
    s7_counts = [round(float(r[4]) * m_td / 100.0) for r in s7]
    assert all(
        abs(round(float(r[10]) * a_act / 100.0) * float(r[11]) - v) < 1e-6
        for r, v in zip(s7, s7_counts)
    )
    hot_counts = [v for v, r in zip(s7_counts, s7) if r[12] != "no-hot"]
    print(
        f"  S7 common_denoms: transductions={m_td}, active_samples={a_act}, "
        f"hot16_sum={sum(hot_counts)}, hot16/3541={sum(hot_counts)/m_td:.6f}, "
        f"hot16/3669={sum(hot_counts)/3669:.6f}"
    )

    # 3. Fig 2a arithmetic, PDF vector geometry & open ICGC biallelic driver overlap
    print("\n=== 3. FIG 2a DRIVER DENOMINATORS & PDF VECTOR AUDIT ===")
    bars_lbl = [
        ("All", 91, 4.6),
        ("Coding", 76, 2.6),
        ("Non-coding", 25, 1.2),
        ("Rearrangements", 26, 1.3),
        ("SCNA", 73, 3.4),
        ("Germline", 17, 1.1),
    ]
    marg_sum, marg_lo = 0.0, 0.0
    for idx, (lbl, pct, mu) in enumerate(bars_lbl):
        prod = pct * mu / 100.0
        lo = (pct - 0.5) * (mu - 0.05) / 100.0
        hi = (pct + 0.5) * (mu + 0.05) / 100.0
        print(f"  {lbl:14s}: {pct}% * {mu} = {prod:.4f} (rounding [{lo:.5f}, {hi:.5f}])")
        if idx > 0:
            marg_sum += prod
            marg_lo += lo
    print(
        f"  5-marginal sum={marg_sum:.4f}, rounding_min={marg_lo:.5f} (> All_max 4.25475); "
        f"p85 counts: 785/5913={785/5913:.6f}, 237/785={237/785:.6f}, "
        f"785/2583={785/2583:.6f}, 5128/2583={5128/2583:.6f}"
    )
    zero_range = [2583 - i for i in range(2584) if 90.5 <= 100.0 * i / 2583 < 91.5]
    resid_53 = [i for i in range(2584) if 5.25 <= 100.0 * i / 2583 < 5.35]
    print(
        f"  No-driver counts (n=2583): 91%->[{min(zero_range)}, {max(zero_range)}], "
        f"181={18100/2583:.3f}%, 169={16900/2583:.3f}%, 5.3%->{resid_53}, "
        f"19/43={19/43:.4f}, 18/81={18/81:.4f}"
    )

    doc = fitz.open(paper_dir / "s41586-020-1969-6.pdf")
    p4_paths = doc[3].get_drawings()
    frame = [
        a["rect"]
        for a in p4_paths
        if a["type"] == "s" and 107 < a["rect"].x0 < 109 and 152 < a["rect"].x1 < 154 and a["rect"].height > 40
    ]
    assert len(frame) == 1
    x0_bar, x1_bar = frame[0].x0, frame[0].x1
    scale_bar = x1_bar - x0_bar
    dot_ticks = sorted(
        a["rect"].x0
        for a in p4_paths
        if a["type"] == "s" and 168 < a["rect"].x0 < 207 and 267 < a["rect"].y0 < 268 and a["rect"].width < 0.01
    )
    assert len(dot_ticks) == 4
    t0, t75 = dot_ticks[0], dot_ticks[-1]
    pdf_bars = sorted(
        [a["rect"] for a in p4_paths if a["type"] == "f" and abs(a["rect"].x0 - x0_bar) < 0.1 and 214 < a["rect"].y0 < 265],
        key=lambda r: -r.y0,
    )
    pdf_dots = sorted(
        [a["rect"] for a in p4_paths if a["type"] == "fs" and 168 < a["rect"].x0 < 202 and 214 < a["rect"].y0 < 265],
        key=lambda r: -r.y0,
    )
    assert len(pdf_bars) == len(pdf_dots) == 6
    widths = [r.width for r in pdf_bars]
    dot_means = [((r.x0 + r.x1) / 2.0 - t0) * 7.5 / (t75 - t0) for r in pdf_dots]
    print(f"  PDF Fig 2a frame=({x0_bar:.4f}..{x1_bar:.4f}, w={scale_bar:.4f}), ticks={[round(t,4) for t in dot_ticks]}")
    fits = sorted(
        (
            max(abs(w - scale_bar * round(w * n / scale_bar) / n) for w in widths),
            n,
            [round(w * n / scale_bar) for w in widths],
        )
        for n in range(1, 2584)
    )
    fit_2583 = next(f for f in fits if f[1] == 2583)
    best_err, best_n, best_k = fits[0]
    print(
        f"  PDF Fig 2a best_n={best_n} (err={best_err:.6f} pt, k={best_k}, "
        f"implied_coding={best_k[1]*dot_means[1]:.3f}, implied_noncoding={best_k[2]*dot_means[2]:.3f})"
    )
    print(
        f"  PDF Fig 2a n=2583 err={fit_2583[0]:.6f} pt; admissible(<=.002,.005,.010)="
        f"{[sum(f[0] <= tol for f in fits) for tol in (0.002, 0.005, 0.010)]}; "
        f"indep_n_coding={5128/(widths[1]/scale_bar*dot_means[1]):.3f}, "
        f"indep_n_noncoding={785/(widths[2]/scale_bar*dot_means[2]):.3f}"
    )

    # 4. Fig 3a,b & Extended Data Fig 4a PDF audit + TiN
    print("\n=== 4. FIG 3a,b & EXTENDED DATA FIG 4a AUDIT ===")
    p5_paths = doc[4].get_drawings()
    dots_a, dots_b = [], []
    for a in p5_paths:
        r = a["rect"]
        if a["type"] == "f" and len(a["items"]) == 8 and r.x0 < 370 and abs(r.width - 1.46) < 0.02 and abs(r.height - 1.46) < 0.02:
            x, y = (r.x0 + r.x1) / 2.0, (r.y0 + r.y1) / 2.0
            if 55 < y < 110:
                dots_a.append((x, y))
            elif 110 <= y < 170:
                dots_b.append((x, y))
    slot_a = Counter(round((x - 95.26) / 11.79) for x, _ in dots_a)
    slot_b = Counter(round((x - 95.26) / 11.79) for x, _ in dots_b)
    rates_a = [(round((x - 95.26) / 11.79) + 1, round(5.0 * (105.53705 - y) / (105.53705 - 90.89441), 2)) for x, y in dots_a]
    above5_a = [(s, v) for s, v in rates_a if v > 5.0]
    eq5_a = sum(v == 5.0 for _, v in rates_a)
    print(
        f"  Fig 3a: paths={len(dots_a)}, distinct_0.01pt={len({(round(x,2),round(y,2)) for x,y in dots_a})}, "
        f"slot1_dots={slot_a[0]} (vs Biliary-AdenoCA S1 total={hist_counts['Biliary-AdenoCA']}), "
        f"slot15_AML_dots={slot_a[14]}, slots16-18={[slot_a[15], slot_a[16], slot_a[17]]}"
    )
    print(
        f"  Fig 3a >5%: {above5_a} (n={len(above5_a)}, drop slots 2-4 -> {sum(s not in (2,3,4) for s,_ in above5_a)}), ==5%: {eq5_a}"
    )
    print(
        f"  Fig 3b: paths={len(dots_b)}, distinct_0.01pt={len({(round(x,2),round(y,2)) for x,y in dots_b})}, "
        f"per_slot={[slot_b[k] for k in range(23)]}"
    )

    p27_paths = doc[26].get_drawings()
    ed4_groups = defaultdict(lambda: [0.0, 0.0])
    for a in p27_paths:
        r = a["rect"]
        if len(a["items"]) == 1 and abs(r.width - 6.983) < 0.02 and r.y0 < 172 and r.x0 > 120:
            ed4_groups[round(r.x0)][int(a["fill"][0] > 0.9)] += r.height
    unit_314 = sum(ed4_groups[min(ed4_groups)]) / 314.0
    ed4_pairs = [(round(sum(ed4_groups[k]) / unit_314), round(ed4_groups[k][1] / unit_314)) for k in sorted(ed4_groups)]
    print(
        f"  ED Fig 4a: bars={len(ed4_pairs)}, sum_total={sum(a for a,_ in ed4_pairs)}, "
        f"sum_red={sum(b for _,b in ed4_pairs)}, ChRCC=(43,19) in pairs={(43,19) in ed4_pairs}, "
        f"PancEndo=(81,18) in pairs={(81,18) in ed4_pairs}, Medullo=(141,43) in pairs={(141,43) in ed4_pairs}"
    )

    with (comp_dir / "TiN_donor.TiNsorted.tsv").open(encoding="utf-8") as f:
        tin_map = {r["tumor_wgs_aliquot_id"]: float(r["TiN_donor"]) for r in csv.DictReader(f, delimiter="\t") if r["TiN_donor"]}
    s1_tin = [r for r in s1 if r[0] in tin_map]
    s1_tin_gt5 = [r for r in s1_tin if tin_map[r[0]] > 0.05]
    print(
        f"  TiN matched to S1: n={len(s1_tin)}, >5%={len(s1_tin_gt5)}, bone_>5%={sum(r[10].startswith('Bone-') for r in s1_tin_gt5)}"
    )

    # 5. Age regressions
    print("\n=== 5. AGE REGRESSIONS (OLS LR & EXACT F-TEST) ===")
    for col_name in ("all.SNVs", "all.Indels", "SV.events"):
        j = s1_head.index(col_name)
        pts = [(r[10], float(r[8]), float(r[j])) for r in s1 if r[8] not in (None, "NA") and r[j] not in (None, "NA")]
        b0, plr0, pf0 = ols_fe_lr_and_f(pts, False)
        b1, plr1, pf1 = ols_fe_lr_and_f(pts, True)
        print(
            f"  {col_name} (n={len(pts)}): pooled={b0:.5f} (p_LR={plr0:.6g}, p_F={pf0:.6g}) | "
            f"within={b1:.5f} (p_LR={plr1:.6g}, p_F={pf1:.6g})"
        )
        if col_name == "all.SNVs":
            top5_out = sorted(pts, key=lambda t: -t[2])[5:]
            b_t5, plr_t5, pf_t5 = ols_fe_lr_and_f(top5_out, True)
            b_nc, plr_nc, pf_nc = ols_fe_lr_and_f([t for t in pts if t[0] != "ColoRect-AdenoCA"], True)
            b_lg, plr_lg, pf_lg = ols_fe_lr_and_f([(k, x, math.log1p(y)) for k, x, y in pts], True)
            large = [k for k, c in Counter(t[0] for t in pts).items() if c >= 20]
            n_pos_grp = sum(ols_fe_lr_and_f([t for t in pts if t[0] == k], False)[0] > 0 for k in large)
            print(
                f"    omit_top5={b_t5:.5f} (p_LR={plr_t5:.6g}, p_F={pf_t5:.6g}) | "
                f"omit_ColoRect={b_nc:.5f} (p_LR={plr_nc:.6g}) | "
                f"log1p={b_lg:.5f} (p_LR={plr_lg:.6g}) | groups>=20_pos={n_pos_grp}/{len(large)}"
            )

    # 6. Tables S5, S6, S9, S10, S18, S19 & Methods 8.5
    print("\n=== 6. TABLES S5, S6, S9, S10, S18, S19 & BENCHMARK 8.5 ===")
    s5 = load_xlsx_from_zip(zf, 5)[3:]
    print(f"  S5 AID footprint: {dict(Counter(str(r[3]) for r in s5))}")

    s6_rows = [(i, r) for i, r in enumerate(load_xlsx_from_zip(zf, 6)[3:], 4) if r[2] != "Blacklisted"]
    assert {r[1] for _, r in s6_rows} == {r[0] for r in s1 if r[10] == "Skin-Melanoma"}
    non_empty_s6 = [(i, r) for i, r in s6_rows if str(r[3]) not in ("None", "Impossible to interpret")]
    lit_ct_rows = sum("chromothripsis" in str(r[3]).lower() for _, r in s6_rows)
    ev_by_type = sum(len(str(r[3]).split(";")) for _, r in non_empty_s6)
    ev_by_chr = sum(len(str(r[4]).split("); (")) if "); (" in str(r[4]) else 1 for _, r in non_empty_s6)
    ev_named_gene = sum(
        sum(1 for g in (str(r[5]).split("); (") if "); (" in str(r[5]) else [str(r[5])]) if g and "unknown" not in g.lower() and g != "None")
        for _, r in non_empty_s6
    )
    for lbl, pred in [("gene_listed", lambda r: "CCND1" in str(r[5])), ("amplified", lambda r: str(r[6]).lower() == "true")]:
        c = Counter((r[2], pred(r)) for _, r in s6_rows)
        tab = [[sum(c[k, v] for k in grp) for v in (True, False)] for grp in (("Acral", "Mucosal"), ("Cutaneous",))]
        print(f"  S6 CCND1 {lbl}: {tab}, Fisher_p={stats.fisher_exact(tab).pvalue:.6g}")
    print(
        f"  S6 rows={len(s6_rows)}, classified={len(non_empty_s6)}, literal_ct_rows={lit_ct_rows}, "
        f"events_by_Type={ev_by_type}, events_by_Chrom={ev_by_chr}, events_named_gene={ev_named_gene}, "
        f"CCND1_not_amp_rows={[i for i, r in s6_rows if 'CCND1' in str(r[5]) and str(r[6]).lower() != 'true']}"
    )

    s9 = [r for r in load_xlsx_from_zip(zf, 9)[3:] if r[0]]
    print(f"  S9 pilot: n={len(s9)}, (V?,T?)={dict(Counter((r[5], r[6]) for r in s9))}")

    s10 = load_xlsx_from_zip(zf, 10)[3:21]
    rlens = [int(r[0]) for r in s10 for _ in range(int(r[1]))]
    arr_rl = np.asarray(rlens, dtype=float)
    print(
        f"  S10 read_lengths: n={len(rlens)}, 100={rlens.count(100)}, 101={rlens.count(101)}, "
        f"pct_100_101={100*(rlens.count(100)+rlens.count(101))/len(rlens):.4f}%, "
        f"mean={arr_rl.mean():.3f}, sd={arr_rl.std(ddof=1):.3f}, "
        f"q_excl={quantiles(rlens, n=4, method='exclusive')}, q_incl={quantiles(rlens, n=4, method='inclusive')}"
    )

    s18_19_checked, s18_19_bad = 0, []
    for num in (18, 19):
        xml_root = ET.fromstring(ZipFile(BytesIO(zf.read(f"supplementary Tables/Supplementary Table {num}.docx"))).read("word/document.xml"))
        tbls = [t for t in xml_root.findall(".//{*}tbl") if t.find(".//{*}tbl") is None]
        for pi, tbl in enumerate(tbls, 1):
            rows = [["".join(t.text or "" for t in c.findall(".//{*}t")).strip() for c in r.findall("{*}tc")] for r in tbl.findall("{*}tr")]
            for col in range(1, len(rows[0])):
                tp, fn, fp = int(rows[1][col]), int(rows[2][col]), int(rows[3][col])
                for rrow, val in zip(rows[5:], [tp / (tp + fp), tp / (tp + fn), 2 * tp / (2 * tp + fn + fp)]):
                    s18_19_checked += 1
                    if abs(val - float(rrow[col])) > 0.00500001:
                        s18_19_bad.append((num, pi, rows[0][col], rrow[0], rrow[col], round(val, 6)))
    print(f"  S18-19 metrics checked={s18_19_checked}, outside_0.005={s18_19_bad}")
    print(f"  Methods 8.5 benchmark: 982/1032={982/1032:.6f}, 805/1032={805/1032:.6f}, CP95_12of12={0.025**(1/12):.6f}")

    # 7. Companion study (Rodriguez-Martin et al.) & Open ICGC driver catalog
    print("\n=== 7. COMPANION STUDY & OPEN ICGC DRIVER CATALOG ===")
    comp_wb = openpyxl.load_workbook(comp_dir / "41588_2019_562_MOESM3_ESM.xlsx", read_only=True, data_only=True)
    c_s1 = [r for r in comp_wb["suppl_table1"].iter_rows(min_row=6, values_only=True) if r[0]]
    c_s2 = [r for r in comp_wb["suppl_table2"].iter_rows(min_row=6, values_only=True) if r[0]]
    c_s3 = [r for r in comp_wb["suppl_table3"].iter_rows(min_row=6, values_only=True) if r[0]]
    c_s5 = list(comp_wb["suppl_table5"].iter_rows(min_row=5, values_only=True))
    comp_wb.close()

    c_s2_exp = Counter(i.strip() for r in c_s2 for i in set(r[1].split(",")))
    c_s3_tot = {r[0]: int(r[2]) for r in c_s3}
    c_s1_ids = {i.strip() for r in c_s1 for i in str(r[6]).split(",")}
    td = [r for r in c_s2 if r[6] in ("Orphan", "Partnered")]
    print(
        f"  Comp S1={len(c_s1)}, S2={len(c_s2)} (multiID={sum(',' in r[1] for r in c_s2)}, expanded={sum(c_s2_exp.values())}), "
        f"S3={len(c_s3)} (sum={sum(c_s3_tot.values())}, pos={sum(v>0 for v in c_s3_tot.values())}, "
        f"outside_S1={len(c_s3_tot.keys()-c_s1_ids)}, S2_vs_S3_diffs={sum(v!=c_s2_exp[k] for k,v in c_s3_tot.items())})"
    )
    print(
        f"  Comp S2 td={len(td)}, non_DEL_DUP={sum(r[10]=='NA' for r in td)}, "
        f"sources={dict(Counter(r[22] for r in td if r[10]=='NA'))}"
    )
    main_rt = {r[3]: r[32] for r in s1}
    shared_ids = main_rt.keys() & c_s3_tot.keys()
    paired = [(int(main_rt[k]), c_s3_tot[k]) for k in shared_ids if main_rt[k] not in (None, "NA")]
    prostate = {r[0] for r in c_s3 if r[1] == "Prost-AdenoCA"}
    no_prost = [(int(main_rt[k]), c_s3_tot[k]) for k in shared_ids - prostate if main_rt[k] not in (None, "NA")]
    print(
        f"  Main S1 vs Comp S3: matched={len(shared_ids)}, numeric_pairs={len(paired)}, "
        f"sums=({sum(x for x,_ in paired)}, {sum(y for _,y in paired)}), gap={sum(x-y for x,y in paired)}, "
        f"H/E/L=({sum(x>y for x,y in paired)}, {sum(x==y for x,y in paired)}, {sum(x<y for x,y in paired)}); "
        f"excl_prostate n={len(no_prost)} sums=({sum(x for x,_ in no_prost)}, {sum(y for _,y in no_prost)})"
    )
    s5_cols = [i for i, v in enumerate(c_s5[0]) if v in c_s3_tot]
    s5_src = {r[0]: sum(int(r[i] or 0) for i in s5_cols) for r in c_s5[1:] if r[0]}
    s7_map = {r[3]: round(float(r[4]) * m_td / 100.0) for r in s7}
    print(
        f"  Comp S5 vs S7: S5_rows={len(s5_src)}, S5_sum={sum(s5_src.values())}, "
        f"exact_matches={sum(s5_src.get(k)==v for k,v in s7_map.items())}/{len(s7_map)}, "
        f"S5_only_sum={sum(s5_src[k] for k in s5_src.keys()-s7_map.keys())}"
    )

    with gzip.open(comp_dir / "TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz", "rt", encoding="utf-8") as f:
        drv = list(csv.DictReader(f, delimiter="\t"))
    icgc_s1 = {r[0]: r[10] for r in s1 if not r[6].endswith("-US")}
    drv_hits = {r["sample_id"] for r in drv}
    by_sg = defaultdict(list)
    for r in drv:
        by_sg[(r["sample_id"], r["gene"])].append(r)
    multi_cat_sg = sum(len({r["top_category"] for r in rs}) > 1 for rs in by_sg.values())
    bi_collapsed = sum(1 if any(r["biallelic"] != "no" for r in rs) else len(rs) for rs in by_sg.values())
    print(
        f"  Open ICGC drivers: nonUS_S1={len(icgc_s1)}, positive={len(drv_hits)}, outside={len(drv_hits-icgc_s1.keys())}, "
        f"rows={len(drv)} ({len(drv)/len(drv_hits):.4f}/pos), unique_gene={len(by_sg)} ({len(by_sg)/len(drv_hits):.4f}/pos), "
        f"multi_cat_gene={multi_cat_sg}, biallelic_collapsed={bi_collapsed} ({bi_collapsed/len(drv_hits):.4f}/pos)"
    )
    for cat in ("coding", "noncoding", "CNA", "SV", "germline"):
        sub = [r for r in drv if cat in (r["category"], r["top_category"])]
        k = len({r["sample_id"] for r in sub})
        print(f"    {cat:10s}: rows={len(sub)}, pos={k}, per_pos={len(sub)/k:.5f}, per_cand={len(sub)/len(icgc_s1):.5f}")
    for h in ("Bone-Osteoblast", "Bone-Benign", "CNS-Medullo", "Panc-Endocrine", "Myeloid-MPN", "Lymph-CLL"):
        print(f"    {h:16s}: nonUS={list(icgc_s1.values()).count(h)}, no_open_row={sum(v==h and k not in drv_hits for k,v in icgc_s1.items())}")

    # 8. Tool inventory audit (2.11)
    if report_dir is not None and (report_dir / "review.json").exists():
        print("\n=== 8. STUDY_TOOLS INVENTORY AUDIT (2.11) ===")
        rev = json.loads((report_dir / "review.json").read_text(encoding="utf-8"))
        items = rev["study_tools"]["items"]
        names_lc = {it["name"].lower() for it in items}
        m1_doc = fitz.open(paper_dir / "41586_2020_1969_MOESM1_ESM.pdf")
        m1_txt = "\n".join(p.get_text("text") for p in m1_doc)
        m2_doc = fitz.open(paper_dir / "41586_2020_1969_MOESM2_ESM.pdf")
        m2_txt = "\n".join(p.get_text("text") for p in m2_doc)
        s3_xml = ET.fromstring(ZipFile(BytesIO(zf.read("supplementary Tables/Supplementary Table 3.docx"))).read("word/document.xml"))
        s3_txt = " ".join("".join(t.text or "" for t in p.findall(".//{*}t")) for p in s3_xml.findall(".//{*}p"))
        bwa_m2 = re.findall(r"BWA-MEM\s+v[0-9.r-]+", m2_txt)
        bwa_s3 = re.findall(r"BWA-MEM\s+v[0-9.r-]+", s3_txt)
        print(f"  study_tools_items={len(items)}, BWA_ReportingSummary={bwa_m2}, BWA_TableS3={bwa_s3}")
        check_missing = [
            "MutationTimer",
            "ncdDetect",
            "CADD",
            "dNdScv",
            "LOFTEE",
            "Variant Effect Predictor",
            "CESAM",
            "ContEst",
            "BLAT",
            "poibin",
            "TelomereHunter",
            "ADMIXTOOLS",
            "Alfred",
            "Samtools v1.7",
            "MinION",
            "GridION",
            "Oncotator",
        ]
        omitted = [t for t in check_missing if not any(t.lower() in n for n in names_lc) and t.lower() in m1_txt.lower()]
        print(f"  named_in_MOESM1_but_absent_from_study_tools ({len(omitted)}): {omitted}")


if __name__ == "__main__":
    main()
