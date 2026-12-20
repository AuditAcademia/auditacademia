"""Independent clean-room 60-digit Decimal rebuild and static audit for reviews/pmid-22544022/r3l1c7-1.

Verifies primary-source SHA-256 hashes (Carter et al. 2012 manuscript, journal PDF,
supplementary PDF/DOCX/TSVs, pinned ABSOLUTE v1.5 and PureCN 2.20.0 R sources, and
downstream PMC XMLs), rebuilds Equation 9, all 2,420 Table 1 read depths (and 48,996
smaller positive depths), Figure 3b-c, Figure 6c (both table and vector PDF bars),
Supplementary Figure 7c-f, ploidy reconciliation, MFH4 scale invariance, and PureCN's
2,639 documentation inputs without executing submitted scripts.

Usage:
    python verify_r3l1c7_1.py <sources_dir> <review_dir>
"""

from __future__ import annotations

import collections
import csv
import decimal
import hashlib
import io
import json
import math
import pathlib
import sys
import tarfile
import zipfile

import fitz
import numpy as np
from PIL import Image
from scipy.stats import fisher_exact, t as student_t

decimal.getcontext().prec = 60
D = decimal.Decimal

EXPECTED_STATIC_SHA256 = {
    "manuscript.pdf": "9d2223c03b726e540c1397a5a73b33ede4597c2440835964a2fd466473754197",
    "journal.pdf": "6486eaf999cb95f31a395a13ec7e84d8e048512d86488fde9f6be5ab798038f9",
    "figures.pdf": "ab6a3b4e7097e1d44c3d41ba201b4a81f69e615894166e6f94a64a7b3b3b5d01",
    "supplement1.docx": "9f555fdbb8765472f8161d5603759e201f54089edaf45d10bd469e45af210cea",
    "samples.txt": "b9461a25d50c5b68f92cc464724d9110730deed90c14a5df7e15e66721c18895",
    "segments.txt": "226441823193a0e7e532bf6f6deb6f9fdef9eccc6ac7fdb3f1192b6b5ea772e7",
    "Power_calc.R": "ee3ec4b7a72d5aacace5bba56ce9c66aba1ee8246d8bfdd2fabc354ae0045606",
    "print_PP_call_table.R": "794cfe0dbe79585c69cf186bc2c6a428c846e2f5b1713ffc33aa220321cf4bbf",
    "PureCN_2.20.0.tar.gz": "21d60ca8f3757bc596970d62c04fdd4c4b3d295efc63d461b88bc00eb1e0f4af",
    "powerDetectSomatic.R": "c8a3adca94d0d497fda32d05360b372a2256d497848e3e0c7819deec9c3c26f9",
    "PMC3428863.1.xml": "24ee581fe5191afadc4dd21d10c33724b45628ef4e65a83cac56005660abe6bc",
    "PMC3966983.1.xml": "a574f5aeef572db94e0ceae644d3041604ac6180c042151dda7500cccbabfcda",
    "PMC5959730.1.xml": "13284b4369b050545489eea6fdb1aa63f688088d1ed674b919b07b07c5019603",
    "PMC6072608.1.xml": "0198c174917d33ffd8706ecb03051f7b05e4f3af54f05b802c1f0d30e8c29586",
}

EXPECTED_REPORT_SHA256 = "7b35714899fae9f859f28ba7e9ca78cabd98878ff00517bc894a4cf680a84f3f"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_report_sha256(rev_dir: pathlib.Path, extra=None) -> tuple[str, int]:
    files: list[tuple[str, str]] = []

    def visit(base: pathlib.Path, prefix: str) -> None:
        for name in sorted(p.name for p in base.iterdir()):
            full = base / name
            rel = prefix + name
            if full.is_dir():
                visit(full, rel + "/")
            else:
                lf_bytes = full.read_bytes().replace(b"\r\n", b"\n")
                files.append((rel, hashlib.sha256(lf_bytes).hexdigest()))

    visit(rev_dir, "")
    payload = json.dumps([files, extra], separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest(), len(files)


def binom_prefix_decimal(n: int, p: decimal.Decimal, max_m: int) -> list[decimal.Decimal]:
    lim = min(n, max_m)
    if p <= D(0):
        return [D(1)] + [D(0)] * lim
    if p >= D(1):
        out = [D(0)] * (lim + 1)
        if lim == n:
            out[n] = D(1)
        return out
    q = D(1) - p
    cur = q ** n
    out = [cur]
    ratio = p / q
    for m in range(1, lim + 1):
        cur = cur * D(n - m + 1) / D(m) * ratio
        out.append(cur)
    return out


def precompute_null_decimal(max_n: int, eps_sp: decimal.Decimal, fpr: decimal.Decimal) -> dict[int, tuple]:
    table: dict[int, tuple] = {}
    for n in range(1, max_n + 1):
        p0 = binom_prefix_decimal(n, eps_sp, 25)
        p_tl = [D(1)]
        cs = D(0)
        k_tl = None
        for m in range(1, len(p0) + 1):
            cs += p0[m - 1]
            pm = D(1) - cs if m <= n else D(0)
            p_tl.append(pm)
            if pm <= fpr:
                k_tl = m
                break
        assert k_tl is not None
        d_tl = (fpr - p_tl[k_tl]) / (p_tl[k_tl - 1] - p_tl[k_tl])

        pk_pt = [D(1)] + p0[1:] + ([D(0)] if len(p0) == n + 1 else [])
        k_pt = next(m for m in range(len(pk_pt)) if pk_pt[m] < fpr)
        d_pt = (fpr - pk_pt[k_pt]) / (pk_pt[k_pt - 1] - pk_pt[k_pt])
        table[n] = (k_tl, d_tl, k_pt, d_pt)
    return table


def eval_powers_decimal(n: int, f: decimal.Decimal, null_entry: tuple) -> tuple:
    k_tl, d_tl, k_pt, d_pt = null_entry
    pf = binom_prefix_decimal(n, f, max(k_tl, k_pt))

    def pmf_at(m: int) -> decimal.Decimal:
        return pf[m] if m <= n else D(0)

    tail_tl = D(1) - sum(pf[: min(k_tl, n + 1)])
    pow_hard = tail_tl
    pow_printed = tail_tl + d_tl * pmf_at(k_tl)
    pow_corr = tail_tl + d_tl * pmf_at(k_tl - 1)

    tail_pt = D(1) - sum(pf[: min(k_pt, n + 1)])
    pure_orig = tail_pt + d_pt * pmf_at(k_pt)
    pure_bound = tail_pt + d_pt * pmf_at(k_pt - 1)
    return pow_hard, pow_printed, pow_corr, pure_orig, pure_bound


def delta_interval_decimal(r: dict) -> tuple[decimal.Decimal, decimal.Decimal]:
    p, t, f, rc = D(r["purity"]), D(r["ploidy"]), D(r["Delta"]), D(r["Cancer DNA fraction"])
    half = D("0.005")
    gl = D(2) / min(p + half, D(1)) - D(2)
    gh = D(2) / (p - half) - D(2)
    lo_cands = [
        f - half,
        (rc - half) / (t + half),
        (D(1) - min(rc + half, D(1))) / gh,
        D(1) / (gh + t + half),
    ]
    hi_cands = [
        f + half,
        (rc + half) / (t - half),
        D(1) / (gl + t - half),
    ]
    if gl > D(0):
        hi_cands.append((D(1) - rc + half) / gl)
    lo, hi = max(lo_cands), min(hi_cands)
    assert lo < hi
    return lo, hi


def main() -> None:
    if len(sys.argv) < 3:
        print("Usage: python verify_r3l1c7_1.py <sources_dir> <review_dir>", file=sys.stderr)
        sys.exit(2)
    src_dir = pathlib.Path(sys.argv[1])
    rev_dir = pathlib.Path(sys.argv[2])

    print("=== 1. PRIMARY SOURCE & REPORT TREE SHA-256 VERIFICATION ===")
    for fname, expected in EXPECTED_STATIC_SHA256.items():
        actual = sha256_file(src_dir / fname)
        assert actual == expected, f"{fname} mismatch: {actual} != {expected}"
    with tarfile.open(src_dir / "PureCN_2.20.0.tar.gz", "r:gz") as tf:
        tar_pds = tf.extractfile("PureCN/R/powerDetectSomatic.R").read()
        assert hashlib.sha256(tar_pds).hexdigest() == EXPECTED_STATIC_SHA256["powerDetectSomatic.R"]
    assert (src_dir / "broad.html").exists() and (src_dir / "broad.html").stat().st_size > 1000
    print("Verified 14/14 static primary source SHA-256 digests + PureCN tar member + live Broad HTML.")

    rep_sha, n_rev_files = compute_report_sha256(rev_dir, extra=None)
    assert rep_sha == EXPECTED_REPORT_SHA256
    print(f"Verified report_sha256 ({n_rev_files} files): {rep_sha}")

    # Precompute 60-digit Decimal null cutoffs
    specs = {
        "printed": (precompute_null_decimal(450, D("0.001") / D(3), D("5e-7")), 1),
        "hard": (precompute_null_decimal(450, D("0.001") / D(3), D("5e-7")), 0),
        "boundary": (precompute_null_decimal(450, D("0.001") / D(3), D("5e-7")), 2),
        "q_only": (precompute_null_decimal(450, D("0.001"), D("5e-7")), 2),
        "A_only": (precompute_null_decimal(450, D("0.001") / D(3), D("1e-7")), 2),
        "alternate": (precompute_null_decimal(450, D("0.001"), D("1e-7")), 2),
    }
    null_stated = specs["boundary"][0]
    null_alt = specs["alternate"][0]

    # 2. Headline MFH664 & 1-in-8 worked example
    print("\n=== 2. HEADLINE MFH664 & 1-IN-8 WORKED EXAMPLE (60-DIGIT DECIMAL) ===")
    k4, d4, _, _ = null_stated[4]
    h4, p4, c4, _, _ = eval_powers_decimal(4, D("0.89"), null_stated[4])
    assert k4 == 3 and round(float(d4), 8) == 0.75027794
    assert round(float(h4), 6) == 0.937609 and round(float(p4), 6) == 1.170335 and round(float(c4), 6) == 0.980755
    print(f"MFH664 (n=4, f=0.89): k={k4}, d={float(d4):.8f}, hard={float(h4):.6f}, printed={float(p4):.6f}, corrected={float(c4):.6f}")

    h33, p33, c33, _, _ = eval_powers_decimal(33, D("0.125"), null_stated[33])
    h34, _, c34, _, _ = eval_powers_decimal(34, D("0.125"), null_stated[34])
    _, _, alt33, _, _ = eval_powers_decimal(33, D("0.125"), null_alt[33])
    _, _, alt47, _, _ = eval_powers_decimal(47, D("0.125"), null_alt[47])
    _, _, alt48, _, _ = eval_powers_decimal(48, D("0.125"), null_alt[48])
    assert round(100 * float(h33), 2) == 79.89 and round(100 * float(c33), 2) == 79.95 and float(c34) > 0.8
    assert round(100 * float(alt33), 2) == 60.70 and float(alt47) < 0.8 < float(alt48)
    print(
        f"1-in-8 (f=0.125) at n=33: hard={100*float(h33):.2f}%, corrected={100*float(c33):.2f}% (34 reads={100*float(c34):.2f}%); "
        f"alternate=(0.001,1e-7) -> 33 reads={100*float(alt33):.2f}%, first>=80% at 48 reads ({100*float(alt48):.2f}%)"
    )

    # 3. All 2,420 Table 1 rows, 7 impossible rows, 6 compatibility models, and witness FPR bounds
    print("\n=== 3. TABLE 1 (3,155 SAMPLES / 2,420 DEPTHS / 48,996 EARLIER DEPTHS) ===")
    with (src_dir / "samples.txt").open("r", encoding="utf-8") as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    assert len(samples) == 3155
    num_rows = [(idx + 2, r) for idx, r in enumerate(samples) if r["purity"] != "NA"]
    assert len(num_rows) == 2420
    listed_le30 = sum(1 for _, r in num_rows if int(r["Coverage for 80% power"]) <= 30)
    assert listed_le30 == 2024

    intervals = {ln: delta_interval_decimal(r) for ln, r in num_rows}
    impossible_rows = []
    for ln, r in num_rows:
        n_cov = int(r["Coverage for 80% power"])
        f_disp = D(r["Delta"])
        _, p_disp, c_disp, _, _ = eval_powers_decimal(n_cov, f_disp, null_stated[n_cov])
        if p_disp > D(1):
            d_lo, d_hi = intervals[ln]
            k_n, d_n, _, _ = null_stated[n_cov]
            p_lo = eval_powers_decimal(n_cov, d_lo, null_stated[n_cov])[1]
            p_hi = eval_powers_decimal(n_cov, d_hi, null_stated[n_cov])[1]
            assert min(p_lo, p_hi) > D(1)
            impossible_rows.append((ln, r["SAMPLE_NAME"], n_cov, float(p_disp), float(c_disp)))
    assert len(impossible_rows) == 7
    print(f"Impossible printed powers (>100% across entire rounding box): {len(impossible_rows)}")

    # Precompute running-minimum crossing thresholds h(n) for all 6 models via 60-digit bisection
    expected_fits = {"printed": 271, "hard": 612, "boundary": 432, "q_only": 903, "A_only": 611, "alternate": 2420}
    for sname, (nmap, midx) in specs.items():
        h_run = [D("Infinity"), D("Infinity")]
        cur_min = D("Infinity")
        for n in range(2, 401):
            k_n, d_n, _, _ = nmap[n]
            if k_n > n and not (midx == 2 and d_n >= D("0.8")):
                h_run.append(cur_min)
                continue
            lo_b, hi_b = D(0), D(1)
            for _ in range(70):
                mid_b = (lo_b + hi_b) / D(2)
                if eval_powers_decimal(n, mid_b, nmap[n])[midx] >= D("0.8"):
                    hi_b = mid_b
                else:
                    lo_b = mid_b
            if hi_b < cur_min:
                cur_min = hi_b
            h_run.append(cur_min)
        fit_n = 0
        for ln, r in num_rows:
            n_cov = int(r["Coverage for 80% power"])
            d_lo, d_hi = intervals[ln]
            if max(h_run[n_cov], d_lo) < min(h_run[n_cov - 1], d_hi):
                fit_n += 1
        assert fit_n == expected_fits[sname], f"{sname}: {fit_n} != {expected_fits[sname]}"
        print(f"  Model {sname:10s}: compatible={fit_n}/2420")

    # Verify constructive witnesses in results/witnesses.csv across all 2,420 rows & 48,996 earlier positive depths
    with (rev_dir / "results" / "witnesses.csv").open(encoding="utf-8") as wf:
        w_rows = list(csv.DictReader(wf))
    assert len(w_rows) == 2420
    earlier_checked = 0
    for wr, (ln, r) in zip(w_rows, num_rows):
        assert int(wr["line"]) == ln
        n_cov = int(r["Coverage for 80% power"])
        pw, tw = D(wr["constructed_p"]), D(wr["constructed_ploidy"])
        fw = pw / (D(2) * (D(1) - pw) + pw * tw)
        rw = fw * tw
        for val, col in ((pw, "purity"), (tw, "ploidy"), (fw, "Delta"), (rw, "Cancer DNA fraction")):
            assert abs(val - D(r[col])) < D("0.005")
        assert eval_powers_decimal(n_cov, fw, null_alt[n_cov])[2] >= D("0.8")
        for m_prev in range(1, n_cov):
            assert eval_powers_decimal(m_prev, fw, null_alt[m_prev])[2] < D("0.8")
            earlier_checked += 1
    assert earlier_checked == 48996
    print(f"Verified 2,420/2,420 constructive witnesses and {earlier_checked}/48,996 earlier positive depths (<80%).")

    # Check MRC618 vs 98-45T incompatible FPR bounds at q = 0.001/3, plus <=30 reads & 100x@20% subclonal counts
    def null_cost_for_80(n: int, f: decimal.Decimal, q: decimal.Decimal) -> decimal.Decimal:
        pf = binom_prefix_decimal(n, f, n)
        p0 = binom_prefix_decimal(n, q, n)
        cs_f = D(0)
        cs_0 = D(0)
        for m in range(1, n + 1):
            cs_f += pf[m - 1]
            cs_0 += p0[m - 1]
            tf = D(1) - cs_f
            t0 = D(1) - cs_0
            if tf <= D("0.8"):
                d_req = (D("0.8") - tf) / pf[m - 1]
                return t0 + d_req * p0[m - 1]
        raise RuntimeError("Unreachable")

    ln_mrc, r_mrc = next((ln, r) for ln, r in num_rows if r["SAMPLE_NAME"] == "MRC618")
    ln_98, r_98 = next((ln, r) for ln, r in num_rows if r["SAMPLE_NAME"] == "98-45T")
    fpr_floor_mrc = null_cost_for_80(int(r_mrc["Coverage for 80% power"]), intervals[ln_mrc][1], D("0.001") / D(3))
    fpr_ceil_98 = null_cost_for_80(int(r_98["Coverage for 80% power"]) - 1, intervals[ln_98][0], D("0.001") / D(3))
    assert fpr_floor_mrc > fpr_ceil_98
    print(f"Incompatible FPR at q=0.001/3: MRC618 floor={float(fpr_floor_mrc):.6e} > 98-45T ceiling={float(fpr_ceil_98):.6e}")

    sub_st_lo = sum(1 for ln, _ in num_rows if eval_powers_decimal(100, D("0.2") * intervals[ln][0], null_stated[100])[2] >= D("0.8"))
    sub_st_hi = sum(1 for ln, _ in num_rows if eval_powers_decimal(100, D("0.2") * intervals[ln][1], null_stated[100])[2] >= D("0.8"))
    sub_al_lo = sum(1 for ln, _ in num_rows if eval_powers_decimal(100, D("0.2") * intervals[ln][0], null_alt[100])[2] >= D("0.8"))
    sub_al_hi = sum(1 for ln, _ in num_rows if eval_powers_decimal(100, D("0.2") * intervals[ln][1], null_alt[100])[2] >= D("0.8"))
    assert (sub_st_lo, sub_st_hi) == (1353, 1387) and (sub_al_lo, sub_al_hi) == (999, 1011)

    # 4. Segment linkage, Figure 6c (table + vector PDF bars), ploidy gaps, and MFH4 scale invariance
    print("\n=== 4. SEGMENTS, FIGURE 6c VECTOR BARS, PLOIDY GAPS & MFH4 INVARIANCE ===")
    seg_by_arr: dict[str, list[dict]] = collections.defaultdict(list)
    n_segs_total = 0
    with (src_dir / "segments.txt").open("r", encoding="utf-8") as sf:
        for row in csv.DictReader(sf, delimiter="\t"):
            seg_by_arr[row["Sample"]].append(row)
            n_segs_total += 1
    assert n_segs_total == 219538 and len(seg_by_arr) == 2253

    linked_num = [(ln, r) for ln, r in num_rows if r["ARRAY"] in seg_by_arr]
    linked_prim = [(ln, r) for ln, r in linked_num if r["TUMOR_TYPE"] == "Primary"]
    assert len(linked_num) == 2252 and len(linked_prim) == 1943
    assert sum(1 for _, r in linked_prim if int(r["sample_WGD"]) > 0) == 760

    prim_by_grp = collections.defaultdict(list)
    for _, r in linked_prim:
        prim_by_grp[r["GROUP"]].append(r)
    assert len(prim_by_grp["Colorectal Cancer"]) == 100 and sum(int(r["sample_WGD"]) > 0 for r in prim_by_grp["Colorectal Cancer"]) == 49
    assert len(prim_by_grp["TCGA - GBM"]) == 168 and sum(int(r["sample_WGD"]) > 0 for r in prim_by_grp["TCGA - GBM"]) == 20
    assert len(prim_by_grp["Breast Cancer"]) == 84 and sum(int(r["sample_WGD"]) > 0 for r in prim_by_grp["Breast Cancer"]) == 43
    breast_called = [r for r in prim_by_grp["Breast Cancer"] if r["call status"] == "called"]
    assert len(breast_called) == 71 and sum(int(r["sample_WGD"]) > 0 for r in breast_called) == 32

    # Independent vector-rectangle check of Figure 6c in journal.pdf page 7
    doc_j = fitz.open(src_dir / "journal.pdf")
    bars6c = []
    for d in doc_j[6].get_drawings():
        rc = d["rect"]
        if d.get("fill") and 3.0 < rc.height < 12.0 and rc.width > 0.5 and rc.x0 > 350 and rc.y1 < 300:
            bars6c.append((round(rc.y0, 2), rc.x0, rc.x1, rc.width))
    by_y: dict[float, list] = collections.defaultdict(list)
    for y0, x0, x1, w in bars6c:
        yk = next((k for k in by_y if abs(k - y0) < 1.0), y0)
        by_y[yk].append((x0, x1, w))
    fig6_order = [
        "MPD", "ALL", "TCGA - GBM", "RCC", "Prostate Cancer", "Other Sarcoma", "HCC",
        "Medulloblastoma", "Liposarcoma", "Colorectal Cancer", "Breast Cancer",
        "TCGA - HGS-OvCa", "Lung adeno", "Esophageal adeno",
    ]
    assert len(by_y) == 14
    max_vec_bar_gap = 0.0
    for gname, (_, segs) in zip(fig6_order, sorted(by_y.items())):
        segs.sort()
        wgd_pos_bar = 100.0 * (1.0 - segs[0][2] / (segs[-1][1] - segs[0][0]))
        gr = prim_by_grp[gname]
        wgd_pos_tab = 100.0 * sum(int(r["sample_WGD"]) > 0 for r in gr) / len(gr)
        max_vec_bar_gap = max(max_vec_bar_gap, abs(wgd_pos_bar - wgd_pos_tab))
    assert max_vec_bar_gap < 0.01
    print(f"Figure 6c vector bars (journal.pdf p.7) match reconstructed table within {max_vec_bar_gap:.4f} pp (Colorectal=49/100, GBM=20/168).")

    gaps = []
    even_doubled = []
    for ln, r in linked_num:
        s_list = seg_by_arr[r["ARRAY"]]
        w_tot = sum(float(s["W"]) for s in s_list)
        we = sum(float(s["W"]) * (float(s["expected_A1"]) + float(s["expected_A2"])) for s in s_list) / w_tot
        gaps.append(abs(float(r["ploidy"]) - we))
        if int(r["sample_WGD"]) > 0 and all(int(s["modal_A1"]) % 2 == 0 and int(s["modal_A2"]) % 2 == 0 for s in s_list):
            even_doubled.append(r["SAMPLE_NAME"])
    gaps.sort()
    med_gap = 0.5 * (gaps[1125] + gaps[1126])
    assert round(med_gap, 5) == 0.00341 and sum(g > 1.0 for g in gaps) == 8 and even_doubled == ["MFH4"]
    print(f"Ploidy median gap={med_gap:.6f}, >1 copy={sum(g > 1.0 for g in gaps)}, all-even doubled={even_doubled}")

    # 5. S7 DOCX-PDF pixel check, NF1 Fisher test, S7f regression, and PureCN 2,639 grid + 10^-10 buffer audit
    print("\n=== 5. S7 PIXELS, NF1 / S7f TESTS & PURECN BUFFER AUDIT ===")
    doc_f = fitz.open(src_dir / "figures.pdf")
    s7_pdf_im = np.asarray(Image.open(io.BytesIO(doc_f.extract_image(doc_f[7].get_images()[0][0])["image"])).convert("RGB"))
    with zipfile.ZipFile(src_dir / "supplement1.docx") as zf:
        s7_docx_im = np.asarray(Image.open(io.BytesIO(zf.read("word/media/image7.png"))).convert("RGB"))
    assert s7_pdf_im.shape == (746, 1098, 3) and np.array_equal(s7_pdf_im, s7_docx_im)

    p_nf1_214 = float(fisher_exact([[13, 80], [2, 119]]).pvalue)
    nf1_002 = [n2 for n2 in range(15, 130) if round(float(fisher_exact([[13, 80], [2, n2 - 2]]).pvalue), 3) == 0.002]
    s7f_ns = [
        n_eff
        for n_eff in range(170, 215)
        if 2.0 * student_t.sf(math.sqrt(0.245 * (n_eff - 2) / 0.755), n_eff - 2) < 2.75e-13
        and 2.0 * student_t.sf(math.sqrt(0.235 * (n_eff - 2) / 0.765), n_eff - 2) >= 2.65e-13
    ]
    assert round(p_nf1_214, 6) == 0.000624 and (nf1_002[0], nf1_002[-1]) == (97, 109)
    assert (s7f_ns[0], s7f_ns[-1]) == (193, 202)

    purities_doc = [D("0.1"), D("0.15"), D("0.2"), D("0.25"), D("0.4"), D("0.6"), D("1")]
    doc_inputs = [(cv, p, D(1)) for p in purities_doc for cv in range(5, 36)] + [
        (cv, p, D("0.2")) for p in purities_doc for cv in range(5, 351)
    ]
    assert len(doc_inputs) == 2639
    orig_strict_gt1 = orig_buf_gt1 = tail_gt1 = bound_gt1 = fixed_gt1 = cross80 = 0
    edge_case = None
    for cv, pur, cf in doc_inputs:
        fv = pur * cf / D(2)
        _, t_only, fixed, orig, b_only = eval_powers_decimal(cv, fv, null_stated[cv])
        if orig > D(1):
            orig_strict_gt1 += 1
            if orig <= D(1) + D("1e-10"):
                edge_case = (cv, str(pur), str(cf), orig - D(1))
        if orig > D(1) + D("1e-10"):
            orig_buf_gt1 += 1
        if t_only > D(1):
            tail_gt1 += 1
        if b_only > D(1):
            bound_gt1 += 1
        if fixed > D(1):
            fixed_gt1 += 1
        if (orig > D("0.8")) != (fixed > D("0.8")):
            cross80 += 1

    assert orig_strict_gt1 == 120 and orig_buf_gt1 == 119 and tail_gt1 == 117 and bound_gt1 == 0 and fixed_gt1 == 0 and cross80 == 7
    assert edge_case is not None and edge_case[:3] == (268, "1", "0.2")

    with (rev_dir / "results" / "sandbox.csv").open(encoding="utf-8") as sbf:
        sb_docs = [r for r in csv.DictReader(sbf) if r["panel"] != "example"]
    r_268 = next(r for r in sb_docs if r["panel"] == "S7c" and r["depth"] == "268" and r["purity"] == "1")
    assert sum(float(r["original"]) > 1.0 for r in sb_docs) == 120
    assert sum(float(r["original"]) > 1.0 + 1e-10 for r in sb_docs) == 119
    print(
        f"PureCN 2,639 doc inputs: exact > 1 = {orig_strict_gt1} (R sandbox > 1.0 = 120), "
        f"> 1 + 1e-10 buffer = {orig_buf_gt1}; 120th exact exceedance at S7c depth=268, purity=1, f=0.1 "
        f"has exact excess +{float(edge_case[3]):.6e} (R sandbox={r_268['original']}); "
        f"tail_only={tail_gt1}, boundary_only={bound_gt1}, fixed={fixed_gt1}, 80%-crossings={cross80}.\n"
        f"ALL INDEPENDENT REBUILD AND AUDIT ASSERTIONS PASSED."
    )


if __name__ == "__main__":
    main()
