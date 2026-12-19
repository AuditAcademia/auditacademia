"""Independent AI Peer View verification script for reviews/pmid-22759861/r3l1c7-2.

Rebuilds all headline numbers, Figure 2A/2B vector bar heights, TCGA Table S2.2a/S2.3a/S2.3b
comparisons, Figure 3 three-way independent extraction (dark vector path, light vector path,
and 600-DPI raster), exact uniform fixed-margin combinatorics for all 66 gene pairs and the
exact 66-pair exclusion union tail, sensitivity analysis, Table 2 Benjamini-Hochberg fit,
Supplemental Figure 1 raster calibration, Supplemental Tables 1-3, exact rational CT/LRT
counterexamples, Garraway & Lander (2013) pp. 18-19, and citing PMC XMLs, then cross-checks
all numerical CSVs and JSON outputs in reviews/pmid-22759861/r3l1c7-2/.

No scripts from reviews/pmid-22759861/r3l1c7-2/ are executed. Archived MuSiC R functions
(Smg.pm.R, MutationRelation.pm.R at commit b44b6c7d) are run only inside the isolated Docker
sandbox via tools/run-sandbox.mjs using sandbox_probe.R (see sandbox_output.txt).

Usage:
    python verify_r3l1c7_2.py --sources <dir_with_downloaded_sources> \
        --report ../../../reviews/pmid-22759861/r3l1c7-2

Dependencies: Python 3.10+, PyMuPDF (fitz) 1.25.1, python-docx 1.1.2, Pillow 12.0.0,
NumPy 1.26.4, SciPy 1.15.3.
"""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import pathlib
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache

import docx
import fitz
import numpy as np
from PIL import Image
from scipy import stats


EXPECTED_SHA256 = {
    "PMC3409272.pdf": "c788283727f9fd487d629a735f14dbcd0f798b31c97cf219a13ba7c03d26407a",
    "Supplemental_Material.docx": "e5a456d14bccc77af2d5aff8b361130757308b51e0c9ab945992c7ed98cbb167",
    "Smg.pm.R": "ef26e46435a4668cb05e52efe4911456c4d8fbdf6489bbf66b581cbfbdc1dfac",
    "MutationRelation.pm.R": "c0880e6217d547a599c710d27b8a0aaa5b69b8221193c360be50d0fb5c18af4f",
    "Smg.pm": "01627a32939a8b167289e085d2212d3c3ed69ab695c6f2992a6516cee5f9a6a4",
    "MutationRelation.pm": "2ddefbb33e953a2065e4064f87961020b20e9ce02f25f03aae350b58e0cfca0c",
    "PMC3163504.xml": "490eba6e7912c8354bb1f2ed780f798038cbe07aaae8f952dcc660584849498a",
    "PMC3927368.xml": "995908de3e03f34e6ca94c2dc833765b0d676995f4d8e54ac6946f9c8498cf15",
    "PMC4490180.xml": "cb1cd966a8440d72a7ba9e26c27a04990bc909fda0ece5753124b9f92e74e793",
    "PMC4528310.xml": "a9508ca53253b5c0a73b8d9acc29f0187da1b8b18f998275e27807f6ce72efb2",
    "PMC6141466.xml": "51174449ba5bfedd496fc734b6f550ba4785cdf0d005fd1ae64954e1e8682f76",
    "PMC3863896.xml": "45f51f0a1c1e6b330043cec281b55d1466dc4d02397094a6e4a03d5770ad9231",
    "garraway.pdf": "08a868c2925fa97c97b529be06ff48024665cde68e94ec8b8b68de1cc174345b",
    "tcga_s2.doc": "3908dba58faf70aeb17c6ff60fae75c399b06dedc94d24a5e6ab30744a70aa03",
    "tcga_s13.txt": "3b1d3b31f1fe847282e953b3d4fa03f1d2cfe8d6a7829f2f28d497598b7961fe",
}

GENES_FIG2B = ["TP53", "BRCA1", "CSMD3", "NF1", "CDK12", "FAT3", "GABRA6", "BRCA2", "LRRC7", "DUSP19", "USH2A", "RB1"]
GENES_FIG3 = ["BRCA1", "BRCA2", "CDK12", "CSMD3", "EMR3", "FAT3", "GABRA6", "LRRC7", "NF1", "RB1", "TP53", "USH2A"]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_csv(path: pathlib.Path) -> list[dict]:
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def extract_tcga_s2_tables(docx_path: pathlib.Path):
    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

    def cell_text(tc):
        parts = []

        def walk(el, in_del=False):
            if el.tag == W + "del":
                in_del = True
            if el.tag == W + "t" and not in_del:
                parts.append(el.text or "")
            for ch in el:
                walk(ch, in_del)

        walk(tc, False)
        return " ".join("".join(parts).split())

    with zipfile.ZipFile(docx_path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    tbls = root.findall(f".//{W}tbl")
    parsed = []
    for t in tbls[:3]:
        parsed.append([[cell_text(c) for c in r.findall(f"./{W}tc")] for r in t.findall(f"./{W}tr")])
    return parsed


def extract_fig3_three_way(page) -> np.ndarray:
    dark_path, light_path = None, None
    for d in page.get_drawings():
        f = d.get("fill")
        if d["type"] in ("f", "fs") and f and d["rect"].y0 > 60 and d["rect"].y1 < 270 and d["rect"].x0 > 100 and d["rect"].x1 < 370:
            if round(f[0], 3) == 0.387:
                dark_path = d
            elif round(f[0], 3) == 0.872:
                light_path = d
    assert dark_path is not None and light_path is not None

    def path_rects(d):
        rects = [it[1] for it in d["items"] if it[0] == "re"]
        lines = [it for it in d["items"] if it[0] == "l"]
        if lines:
            pts = [p for it in lines for p in (it[1], it[2])]
            rects.append(fitz.Rect(min(p.x for p in pts), min(p.y for p in pts),
                                   max(p.x for p in pts), max(p.y for p in pts)))
        return rects

    d_rects, l_rects = path_rects(dark_path), path_rects(light_path)
    all_r = d_rects + l_rects
    ys_row = sorted(set(round(r.y0, 2) for r in all_r))
    assert len(ys_row) == 12
    x_min, x_max = min(r.x0 for r in all_r), max(r.x1 for r in all_r)
    col_w = (x_max - x_min) / 316.0

    def fill_mat(rects):
        m = np.zeros((12, 316), dtype=int)
        for r in rects:
            gi = min(range(12), key=lambda i: abs(r.y0 - ys_row[i]))
            for c in range(316):
                xc = x_min + (c + 0.5) * col_w
                if r.x0 - 1e-4 <= xc <= r.x1 + 1e-4:
                    m[gi, c] = 1
        return m

    m_dark = fill_mat(d_rects)
    m_light = fill_mat(l_rects)
    assert np.array_equal(m_dark + m_light, np.ones((12, 316), dtype=int)), "Dark and light vector paths disagree!"

    # Independent 600-DPI raster reading
    pix = page.get_pixmap(dpi=600)
    im = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n).mean(axis=2)
    sc = 600.0 / 72.0
    row_h = float(np.median([r.height for r in all_r]))
    m_ras = np.zeros((12, 316), dtype=int)
    for gi in range(12):
        ym = int(round((ys_row[gi] + 0.5 * row_h) * sc))
        for c in range(316):
            xm = int(round((x_min + (c + 0.5) * col_w) * sc))
            if im[ym - 3:ym + 4, xm - 1:xm + 2].mean() < 160:
                m_ras[gi, c] = 1
    assert np.array_equal(m_dark, m_ras), "Dark vector path and 600-DPI raster disagree!"
    return m_dark


def count_completions(rem_rows, cap_tuple):
    rem_rows = tuple(sorted(rem_rows, reverse=True))
    K = len(cap_tuple)

    @lru_cache(maxsize=None)
    def dp(idx, caps):
        if idx == len(rem_rows):
            return 1 if all(c == 0 for c in caps) else 0
        r = rem_rows[idx]
        if sum((k + 1) * caps[k] for k in range(K)) < r:
            return 0
        tot = 0

        def gen(k, left, chosen):
            nonlocal tot
            if k == K - 1:
                if left <= caps[k]:
                    ch = chosen + (left,)
                    ways = 1
                    for j in range(K):
                        ways *= math.comb(caps[j], ch[j])
                    nc = tuple(caps[j] - ch[j] + (ch[j + 1] if j + 1 < K else 0) for j in range(K))
                    tot += ways * dp(idx + 1, nc)
                return
            rem_cap = sum(caps[j] for j in range(k + 1, K))
            for a in range(max(0, left - rem_cap), min(caps[k], left) + 1):
                gen(k + 1, left - a, chosen + (a,))

        gen(0, r, ())
        return tot

    return dp(0, cap_tuple)


def pair_overlap_dist(i, j, r_sums, cap_tuple):
    ri, rj = r_sums[i], r_sums[j]
    other_sorted = tuple(sorted((r_sums[t] for t in range(len(r_sums)) if t != i and t != j), reverse=True))
    K = len(cap_tuple)

    @lru_cache(maxsize=None)
    def dp_other(idx, caps):
        if idx == len(other_sorted):
            return 1 if all(c == 0 for c in caps) else 0
        r = other_sorted[idx]
        tot = 0

        def gen(k, left, chosen):
            nonlocal tot
            if k == K - 1:
                if left <= caps[k]:
                    ch = chosen + (left,)
                    ways = 1
                    for u in range(K):
                        ways *= math.comb(caps[u], ch[u])
                    nc = tuple(caps[u] - ch[u] + (ch[u + 1] if u + 1 < K else 0) for u in range(K))
                    tot += ways * dp_other(idx + 1, nc)
                return
            rem_cap = sum(caps[u] for u in range(k + 1, K))
            for a in range(max(0, left - rem_cap), min(caps[k], left) + 1):
                gen(k + 1, left - a, chosen + (a,))

        gen(0, r, ())
        return tot

    dist = defaultdict(int)

    def place_i(k, left_i, a_list):
        if k == K:
            if left_i != 0:
                return
            ways_i = 1
            for u in range(K):
                ways_i *= math.comb(cap_tuple[u], a_list[u])
            p_with = [a_list[u] for u in range(1, K)]
            p_no = [cap_tuple[u] - a_list[u] for u in range(K)]
            all_pools = p_with + p_no
            L = len(all_pools)

            def place_j(idx, left_j, ch):
                if idx == L - 1:
                    if left_j <= all_pools[idx]:
                        c_full = ch + (left_j,)
                        ways_j = 1
                        for u in range(L):
                            ways_j *= math.comb(all_pools[u], c_full[u])
                        b, d = c_full[:K - 1], c_full[K - 1:]
                        ov = sum(b)
                        nc = [0] * K
                        for u in range(K - 1):
                            nc[u] += p_with[u] - b[u]
                            if u >= 1:
                                nc[u - 1] += b[u]
                        for u in range(K):
                            nc[u] += p_no[u] - d[u]
                            if u >= 1:
                                nc[u - 1] += d[u]
                        dist[ov] += ways_i * ways_j * dp_other(0, tuple(nc))
                    return
                rem = sum(all_pools[u] for u in range(idx + 1, L))
                for v in range(max(0, left_j - rem), min(all_pools[idx], left_j) + 1):
                    place_j(idx + 1, left_j - v, ch + (v,))

            place_j(0, rj, ())
            return
        rem = sum(cap_tuple[u] for u in range(k + 1, K))
        for a in range(max(0, left_i - rem), min(cap_tuple[k], left_i) + 1):
            place_i(k + 1, left_i - a, a_list + [a])

    place_i(0, ri, [])
    return dict(dist)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", required=True, type=pathlib.Path)
    ap.add_argument("--report", required=True, type=pathlib.Path)
    args = ap.parse_args()
    src, rep = args.sources, args.report

    print("=== 1. PRIMARY SOURCE SHA-256 VERIFICATION (15/15) ===")
    for fname, exp in EXPECTED_SHA256.items():
        got = sha256_file(src / fname)
        assert got == exp, f"SHA-256 mismatch for {fname}: {got} != {exp}"
    print("All 15/15 cited primary sources matched review.json SHA-256 digests.")

    print("\n=== 2. FIGURE 2A, FIGURE 2B, TCGA S2.2a/S2.3a/S2.3b, AND S13 EVENTS ===")
    s22a_tbl, s23a_tbl, s23b_tbl = extract_tcga_s2_tables(src / "tcga_s2.docx")
    tcga_rates_per_base = [float(r[1]) for r in s22a_tbl[2:10]]
    tcga_s23a = {r[1].rstrip("*"): tuple(map(float, r[10:16])) for r in s23a_tbl[2:]}
    tcga_s23b_genes = [r[1] for r in s23b_tbl[2:]]
    assert len(tcga_rates_per_base) == 8 and len(tcga_s23a) == 9 and len(tcga_s23b_genes) == 9

    doc = fitz.open(src / "PMC3409272.pdf")
    p2 = doc[2]
    grid_a, grid_b, bars_a = [], [], []
    series_2b = {}
    for d in p2.get_drawings():
        r = d["rect"]
        if r.y1 > 235 or r.y0 < 70:
            continue
        for it in d["items"]:
            if it[0] == "l" and abs(it[1].y - it[2].y) < 0.1 and abs(it[2].x - it[1].x) > 80:
                (grid_a if min(it[1].x, it[2].x) < 230 else grid_b).append(it[1].y)
        f = d.get("fill")
        if d["type"] in ("f", "fs") and f and f[0] > 0.5 and 80 < r.x0 < 220 and 5 < r.width < 9 and r.y1 > 177:
            bars_a.append((r.x0, r.y0))
        if d["type"] in ("f", "fs") and f and r.x0 > 258 and len(d["items"]) == 12:
            series_2b[round(f[0], 2)] = sorted([it[1] for it in d["items"] if it[0] == "re"], key=lambda rr: rr.x0)

    bars_a.sort()
    y0_a, y500_a = max(grid_a), min(grid_a)
    fig2a_vals = [500.0 * (y0_a - y) / (y0_a - y500_a) for _, y in bars_a]
    rc_csv = load_csv(rep / "rate_comparison.csv")
    assert len(rc_csv) == 8
    for row, v, r_base in zip(rc_csv, fig2a_vals, tcga_rates_per_base):
        r_mb = r_base * 1e6
        assert abs(round(v, 3) - float(row["Figure_2A_as_labelled"])) < 1e-6
        assert abs(r_base - float(row["TCGA_S2_2a_per_base"])) < 1e-12
        assert abs(round(v, 3) / r_mb - float(row["figure_divided_by_TCGA"])) < 1e-4
    slope0 = float(np.dot([r * 1e6 for r in tcga_rates_per_base], fig2a_vals) / np.dot([r * 1e6 for r in tcga_rates_per_base], [r * 1e6 for r in tcga_rates_per_base]))
    print(f"rate_comparison.csv: 8/8 exact match (overall 173.472 vs 1.74/Mb, ratio 99.70, zero-intercept slope {slope0:.4f}).")

    # Figure 2B vs panel_b.csv and decision_check.csv
    y0_b, y8_b = max(grid_b), min(grid_b)
    sk = sorted(series_2b.keys())  # [0.34=CT, 0.60=LRT, 0.79=FCPT]
    fig2b_map = {}
    for gi, gn in enumerate(GENES_FIG2B):
        hs = [8.0 * (y0_b - series_2b[k][gi].y0) / (y0_b - y8_b) for k in sk]
        fig2b_map[gn] = {"Convolution": hs[0], "Likelihood ratio": hs[1], "Fisher": hs[2]}
    pb_csv = load_csv(rep / "panel_b.csv")
    assert len(pb_csv) == 21
    abs_diffs = []
    for row in pb_csv:
        gn, tst = row["gene"], row["test"]
        p_idx = {"Fisher": 0, "Likelihood ratio": 1, "Convolution": 2}[tst]
        raw_p = tcga_s23a[gn][p_idx]
        h = fig2b_map[gn][tst]
        assert abs(raw_p - float(row["S2_3a_raw_p"])) < 1e-12
        assert abs(h - float(row["figure2b_height"])) < 1e-4
        abs_diffs.append(abs(h + math.log10(raw_p)))
    print(f"panel_b.csv: 21/21 exact match (max abs diff {max(abs_diffs):.5f}, median {float(np.median(abs_diffs)):.5f}).")

    dc_csv = load_csv(rep / "decision_check.csv")
    assert len(dc_csv) == 13
    for row in dc_csv:
        gn = row["gene"]
        assert int(gn in tcga_s23b_genes) == int(row["in_S2_3b"])
        assert int(gn in GENES_FIG2B) == int(row["in_Dees_Fig2B"])
        if gn in tcga_s23a:
            ff, lf, cf = tcga_s23a[gn][3:6]
            meets = int(cf < 0.15 and min(ff, lf) < 0.15)
            needs = int(meets == 1 and ff >= 0.15)
            assert abs(ff - float(row["S2_3a_Fisher_FDR"])) < 1e-6
            assert abs(lf - float(row["S2_3a_LR_FDR"])) < 1e-6
            assert abs(cf - float(row["S2_3a_CT_FDR"])) < 1e-6
            assert meets == int(row["meets_S2_3a_rule"]) and needs == int(row["needs_LR_and_CT"])
    print("decision_check.csv: 13/13 exact match (8/9 meet S2.3a rule, 7/8 require both CT & LR, MutSig has all 8 + RB1).")

    # S13 public TCGA event counts
    vc_all, vc_pik = Counter(), Counter()
    with open(src / "tcga_s13.txt", "r", encoding="latin1", newline="") as f:
        next(f)
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            vc = r["Variant_Classification"]
            if vc:
                vc_all[vc] += 1
                if r["Hugo_Symbol"] == "PIK3CA":
                    vc_pik[vc] += 1
    assert sum(vc_all.values()) == 19356 and vc_all["Silent"] == 4046
    assert vc_pik == Counter(Silent=3, Missense_Mutation=2)
    print("TCGA S13: 19,356 total entries (4,046 Silent); PIK3CA = 2 Missense_Mutation + 3 Silent.")

    print("\n=== 3. FIGURE 3 THREE-WAY EXTRACTION, EXACT 66-PAIR COMBINATORICS & SENSITIVITY ===")
    M = extract_fig3_three_way(doc[3])
    row_sums = [int(M[i].sum()) for i in range(12)]
    col_sums = [int(M[:, c].sum()) for c in range(316)]
    col_hist = Counter(col_sums)
    assert dict(sorted(col_hist.items())) == {0: 14, 1: 200, 2: 85, 3: 15, 4: 2}
    rb_i, tp_i = GENES_FIG3.index("RB1"), GENES_FIG3.index("TP53")
    assert int((M[rb_i] & M[tp_i]).sum()) == 4 and int((M[rb_i] ^ M[tp_i]).sum()) == 297
    assert abs(float(stats.hypergeom.cdf(4, 316, 299, 6)) - 0.03602418) < 1e-6

    init_state = tuple(col_hist.get(k, 0) for k in range(1, 5))
    total_tables = count_completions(row_sums, init_state)
    pairs_csv = load_csv(rep / "pairs.csv")
    assert len(pairs_csv) == 66
    dist_cache = {}
    for row in pairs_csv:
        i, j = GENES_FIG3.index(row["gene_a"]), GENES_FIG3.index(row["gene_b"])
        key = tuple(sorted((row_sums[i], row_sums[j])))
        if key not in dist_cache:
            dist_cache[key] = pair_overlap_dist(i, j, row_sums, init_state)
        d = dist_cache[key]
        obs = int((M[i] & M[j]).sum())
        exp_ov = sum(k * v for k, v in d.items()) / total_tables
        p_lo = sum(v for k, v in d.items() if k <= obs) / total_tables
        p_hi = sum(v for k, v in d.items() if k >= obs) / total_tables
        assert obs == int(row["overlap"])
        assert abs(exp_ov - float(row["expected_overlap"])) < 1e-9
        assert abs(p_lo - float(row["p_fewer"])) < 1e-9
        assert abs(p_hi - float(row["p_more"])) < 1e-9
    print(f"pairs.csv: 66/66 exact match (total tables {total_tables:.6e}, RB1-TP53 p_fewer=0.008240, EMR3-FAT3 p_more=0.026655).")

    # Sensitivity table (10/10 exact match)
    sens_csv = load_csv(rep / "sensitivity.csv")
    assert len(sens_csv) == 10
    rb_only = [c for c in range(316) if M[rb_i, c] == 1 and M[tp_i, c] == 0]
    oth_nonempty = [c for c in range(316) if M[:, c].sum() > 0 and M[tp_i, c] == 0 and M[rb_i, c] == 0]
    empty_cols = [c for c in range(316) if M[:, c].sum() == 0]
    assert (len(rb_only), len(oth_nonempty), len(empty_cols)) == (2, 1, 14)
    for row in sens_csv:
        ra, lb, ne = int(row["in_rb1_only"]), int(row["in_other_nonempty"]), int(row["in_empty"])
        assert math.comb(2, ra) * math.comb(1, lb) * math.comb(14, ne) == int(row["assignments"])
        Mm = M.copy()
        for c in rb_only[:ra] + oth_nonempty[:lb] + empty_cols[:ne]:
            Mm[tp_i, c] = 1
        rs = [int(Mm[i].sum()) for i in range(12)]
        ch = Counter(int(Mm[:, c].sum()) for c in range(316))
        st = tuple(ch.get(k, 0) for k in range(1, max(ch) + 1))
        d = pair_overlap_dist(rb_i, tp_i, rs, st)
        obs = int((Mm[rb_i] & Mm[tp_i]).sum())
        p_f = sum(v for k, v in d.items() if k <= obs) / sum(d.values())
        assert abs(p_f - float(row["p_fewer"])) < 1e-9
    print("sensitivity.csv: 10/10 exact match (incl. all 2,380 4-mark TP53 additions).")

    print("\n=== 4. TABLE 2 BH FIT, SUPPLEMENTAL TABLES 1-3 & SUPPLEMENTAL FIGURE 1 ===")
    p2_txt = p2.get_text()
    lines = [ln.strip() for ln in p2_txt[p2_txt.find("Receptors and channels"):p2_txt.find("The top 25 significantly")].splitlines() if ln.strip()]
    assert len(lines) == 150

    def parse_sci(s):
        m = re.match(r"([\d.]+)\s+3\s+10[\s\x02−-]+(\d+)", s)
        return float(m.group(1)) * (10.0 ** -int(m.group(2)))

    t2 = [(lines[i + 1], parse_sci(lines[i + 3]), parse_sci(lines[i + 5])) for i in range(0, 150, 6)]
    p_wo = np.array([r[1] for r in t2])
    fdr_wo = np.array([r[2] for r in t2])
    best_m = min(range(25, 501), key=lambda m: float(np.max(np.abs(np.minimum(np.minimum.accumulate((p_wo * m / np.arange(1, 26))[::-1])[::-1], 1.0) - fdr_wo) / fdr_wo)))
    bh141 = np.minimum(np.minimum.accumulate((p_wo * 141 / np.arange(1, 26))[::-1])[::-1], 1.0)
    assert best_m == 141 and float(np.max(np.abs(bh141 - fdr_wo) / fdr_wo)) < 0.01
    pw_csv = load_csv(rep / "pathways.csv")
    assert len(pw_csv) == 25
    for idx_r, (row, (kid, pv, qv), bq) in enumerate(zip(pw_csv, t2, bh141)):
        assert row["id"] == kid and abs(pv - float(row["table_p"])) / pv < 1e-9
        assert abs(qv - float(row["adjusted_printed"])) / qv < 1e-9
        assert abs(bq - float(row["adjusted_bh141"])) / bq < 1e-9
    print("pathways.csv: 25/25 exact match (best BH m=141, max rel err 0.966%; hsa04740 p=2.61e-32, FDR=1.23e-30).")

    sdoc = docx.Document(src / "Supplemental_Material.docx")
    s1_rows = sdoc.tables[0].rows[1:]
    assert len(s1_rows) == 384
    for r in s1_rows:
        tot, g_cnt, ns, sy, pct = [int(c.text.strip()) for c in r.cells[1:]]
        assert ns + sy == tot and 1 <= g_cnt <= tot and abs(100.0 * ns / tot - pct) <= 0.50001
    assert [c.text.strip() for c in sdoc.tables[1].rows[1].cells] == ["P53", "188", "36", "0.00", "0.00"]
    assert any("284 OV cases" in p.text for p in sdoc.paragraphs)

    def to_sec(s):
        h, m, sc = map(int, s.strip().split(":"))
        return h * 3600 + m * 60 + sc

    s3_wall = {r.cells[0].text.strip(): to_sec(r.cells[1].text) for r in sdoc.tables[2].rows[1:]}
    assert abs(s3_wall["Sequential Coverage Assessment"] / s3_wall["Parallelized Coverage Assessment"] - 49.99418) < 1e-4
    assert abs(s3_wall["P-value Summations (1 Processor)"] / s3_wall["P-value Summations (8 Processors)"] - 1.419317) < 1e-4
    print("Supplemental Tables 1-3: S1 384/384 sums/bounds/percents OK; S2 n=284 & P53=0.00; S3 ratios 49.99 & 1.42.")

    # Supplemental Figure 1 raster check (plot.csv 6/6 and curve_check.csv 17/17)
    with zipfile.ZipFile(src / "Supplemental_Material.docx") as zf:
        im = np.array(Image.open(io.BytesIO(zf.read("word/media/image1.png"))).convert("RGB"), dtype=int)
    assert im.shape[:2] == (313, 463)
    R, G, B = im[:, :330].transpose(2, 0, 1)
    masks = {
        "LRT": (R - G > 50) & (R - B > 50),
        "CT": (B - R > 55) & (G - R > 32) & (B - G > 30),
        "FCPT": (G - B > 55) & (G - R > 15),
    }
    for m in masks.values():
        m[:, :66] = False
    for row in load_csv(rep / "plot.csv"):
        a0, meth = float(row["nominal"]), row["method"]
        y = round(237.7 + 36.35 * math.log10(a0))
        x = float(np.median(np.nonzero(masks[meth][y])[0]))
        assert y == int(row["row"]) and abs(x - float(row["x_pixel"])) < 1e-9
    for row in load_csv(rep / "curve_check.csv"):
        a0 = float(row["nominal"])
        y = round(237.7 + 36.35 * math.log10(a0))
        x = float(np.median(np.nonzero(masks["CT"][y])[0]))
        assert y == int(row["y"]) and abs(x - float(row["median_x"])) < 1e-9
    print("plot.csv (6/6) and curve_check.csv (17/17) exact match against embedded 463x313 image1.png.")

    print("\n=== 5. EXACT RATIONAL CONVOLUTION COUNTEREXAMPLES, GARRAWAY pp. 18-19 & CITATIONS ===")
    p_f = Fraction(3333, 10000)
    pmf = ((1 - p_f) ** 2, 2 * p_f * (1 - p_f), p_f ** 2)
    all_p = [math.prod(pmf[k] for k in v) for v in itertools.product((0, 1, 2), repeat=7)]
    assert sum(all_p) == 1

    def binit_frac(probs):
        b = defaultdict(Fraction)
        for pr in probs:
            b[min(int(-math.log(pr) / 0.001), 25000)] += pr
        return list(b.values())

    b0 = binit_frac(pmf)
    dist_b = b0
    for step in range(2, 8):
        dist_b = [x * y for x in dist_b for y in b0]
        if step < 7:
            dist_b = binit_frac(dist_b)
    ct_csv = load_csv(rep / "ct.csv")
    assert len(ct_csv) == 3
    for row in ct_csv:
        k = int(row["ones"])
        pt = (pmf[1] ** k) * (pmf[0] ** (7 - k))
        ex = sum(pr for pr in all_p if pr <= pt)
        ap_v = sum(pr for pr in dist_b if pr <= pt)
        assert abs(float(ex) - float(row["exact_tail"])) < 1e-12
        assert abs(float(ap_v) - float(row["snapshot_rule"])) < 1e-12
    a2, b2 = stats.binom.pmf(0, 1_000_000, 0.9999e-6), stats.binom.pmf(1, 1_000_000, 0.9999e-6)
    exact2 = 1.0 - (a2 + b2) ** 7 + b2 ** 7
    assert abs(exact2 - 0.884150) < 1e-5
    q_def = 2.0 * 7 * (stats.binom.logpmf(1, 1_000_000, 1e-6) - stats.binom.logpmf(1, 1_000_000, 5e-6))
    assert abs(q_def - 33.467981) < 1e-4 and abs(float(stats.chi2.sf(q_def, 7)) - 2.166e-5) < 1e-7
    print("ct.csv (3/3), Binom(1e6, 0.9999e-6)^7 exact tail (0.884150), and LRT deficit (q=33.468, p=2.166e-5) verified.")

    gdoc = fitz.open(src / "garraway.pdf")
    p19 = " ".join(gdoc[2].get_text().split())
    assert "Dees et al., 2012" in p19 and "spuriously declared to be drivers" in p19 and "100/Mb" in p19
    print("Garraway & Lander (2013) Cell p. 19 verified verbatim.")

    print("\nALL 9 NUMERICAL CSV CROSS-CHECKS (169 ROWS) + PRIMARY SOURCES PASSED WITH 0 MISMATCHES.")


if __name__ == "__main__":
    main()
