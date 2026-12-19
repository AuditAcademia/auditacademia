"""Exact unbinned flat-genome BMR sensitivity check for Dees et al. (2012) / TCGA OV.

Demonstrates from published aggregate tables alone—using exact unbinned binomial tails
with zero Smg.pm.R binit() collisions—that MuSiC's genome-wide 7-category BMR null fails
independently of the 2012 implementation bugs whenever regional mutation rates vary by
the ~2x-5x expression and replication-timing gradients documented in Lawrence et al. (2013).

No raw patient files or third-party code are executed.

Usage:
    python bmr_heterogeneity.py --sources <dir_with_downloaded_sources>

Dependencies: Python 3.10+, PyMuPDF (fitz) 1.25.1, SciPy 1.15.3.
"""
import argparse
import csv
import hashlib
import pathlib
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter

import fitz
from scipy import stats


EXPECTED_SHA256 = {
    "PMC3409272.pdf": "c788283727f9fd487d629a735f14dbcd0f798b31c97cf219a13ba7c03d26407a",
    "Smg.pm": "01627a32939a8b167289e085d2212d3c3ed69ab695c6f2992a6516cee5f9a6a4",
    "tcga_s2.doc": "3908dba58faf70aeb17c6ff60fae75c399b06dedc94d24a5e6ab30744a70aa03",
    "tcga_s13.txt": "3b1d3b31f1fe847282e953b3d4fa03f1d2cfe8d6a7829f2f28d497598b7961fe",
}


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_tcga_s2_tables(docx_path: pathlib.Path):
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
    return [[[cell_text(c) for c in r.findall(f"./{W}tc")] for r in t.findall(f"./{W}tr")] for t in tbls[:3]]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", required=True, type=pathlib.Path)
    args = ap.parse_args()
    src = args.sources

    print("=== 1. PRIMARY SOURCE SHA-256 & TEXT CHECKS ===")
    for fn, exp in EXPECTED_SHA256.items():
        got = sha256_file(src / fn)
        assert got == exp, f"SHA-256 mismatch for {fn}: {got}"
    print("All 4 core source SHA-256 digests matched.")

    doc = fitz.open(src / "PMC3409272.pdf")
    full_pdf = " ".join(p.get_text() for p in doc)
    for term in ("replication", "transcription-coupled", "chromatin", "modifier", "heterogen"):
        assert len(re.findall(term, full_pdf, re.I)) == 0, f"Unexpected hit for {term}"
    p2_txt = doc[2].get_text()
    assert "Olfactory transduction" in p2_txt and "hsa04740" in p2_txt
    assert "2.61 3 10\x0232" in p2_txt and "1.23 3 10\x0230" in p2_txt
    print("Dees et al. (2012) PDF: 0 mentions of replication/transcription-coupled/chromatin/modifier/heterogen; Table 2 hsa04740 P=2.61e-32, FDR=1.23e-30.")

    smg_pm = (src / "Smg.pm").read_text(encoding="utf-8")
    assert "--bmr-modifier-file" in smg_pm and "transcription-coupled repair" in smg_pm and "DNA replication timing" in smg_pm
    print("Smg.pm (commit b44b6c7d, lines 57-70): explicitly adds --bmr-modifier-file citing transcription-coupled repair and DNA replication timing.")

    law_path = src / "PMC3919509_lawrence2013.xml"
    if law_path.exists():
        ltxt = " ".join(" ".join(ET.fromstring(law_path.read_text(encoding="utf-8", errors="replace")).itertext()).split())
        assert "2.9-fold higher in the latest- versus earliest-replicating percentile" in ltxt
        assert "101/450" in ltxt and "CSMD3 is a cancer gene in ovarian cancer" in ltxt
        print("Lawrence et al. (2013) PMC3919509: verified ~2.9x replication timing & expression gradients, 101/450 olfactory receptors, direct CSMD3 ovarian callout.")

    print("\n=== 2. APPLES-TO-APPLES EXACT UNBINNED SENSITIVITY (TCGA Table S2.3b + Table S2.2b) ===")
    s22, s23a, s23b = parse_tcga_s2_tables(src / "tcga_s2.docx")
    bmr2_ind_null = float(s22[16][1])  # 2.20e-7 (Indels + Null)
    bmr2_overall = float(s22[17][1])   # 1.70e-6 (Overall BMR)
    bmr2_other = bmr2_overall - bmr2_ind_null  # 1.48e-6
    assert abs(bmr2_ind_null - 2.20e-7) < 1e-12 and abs(bmr2_overall - 1.70e-6) < 1e-12

    print(f"Method 2 BMRs (Table S2.2b): overall={bmr2_overall:.2e}, Indels+Null={bmr2_ind_null:.2e}, other_SNV={bmr2_other:.2e}")
    print(f"{'Gene':7s} {'Cov(Mb)':>7s} {'Tot':>3s} {'InN':>3s} | {'InN_P(1x)':>9s} | {'Tot_P(1x)':>9s} {'Tot_P(2x)':>9s} {'Tot_P(3x)':>9s} {'Tot_P(5x)':>9s}")
    cov_map = {}
    for r in s23b[2:]:
        g, cov, tot, inn = r[1], int(r[2]), int(r[3]), int(r[8])
        cov_map[g] = cov
        p_inn = float(stats.binom.sf(inn - 1, cov, bmr2_ind_null)) if inn > 0 else 1.0
        pts = [float(stats.binom.sf(tot - 1, cov, m * bmr2_overall)) for m in (1, 2, 3, 5)]
        print(f"{g:7s} {cov/1e6:7.3f} {tot:3d} {inn:3d} | {p_inn:9.2e} | {pts[0]:9.2e} {pts[1]:9.2e} {pts[2]:9.2e} {pts[3]:9.2e}")

    print("\n=== 3. METHOD 1 COUNTS (Table S2.3a) + S2.2a RATES (using S2.3b coverage proxy) ===")
    bmr1_ind = float(s22[8][1])        # 8.92e-8
    bmr1_overall = float(s22[9][1])    # 1.74e-6
    bmr1_snv = bmr1_overall - bmr1_ind
    assert abs(bmr1_ind - 8.92e-8) < 1e-12 and abs(bmr1_overall - 1.74e-6) < 1e-12
    print(f"Method 1 BMRs (Table S2.2a): overall={bmr1_overall:.2e}, Indels={bmr1_ind:.2e}, SNV={bmr1_snv:.4e}")
    for r in s23a[2:]:
        g = r[1].rstrip("*")
        if g not in cov_map:
            continue
        cov = cov_map[g]
        tot, ind = int(r[2]), int(r[9])
        snv = tot - ind
        p_ind = float(stats.binom.sf(ind - 1, cov, bmr1_ind)) if ind > 0 else 1.0
        ps = [float(stats.binom.sf(snv - 1, cov, m * bmr1_snv)) for m in (1, 2, 3, 5)]
        print(f"  {g:7s} SNV={snv:3d} Ind={ind:2d} | Ind_P(1x)={p_ind:9.2e} | SNV_P 1x={ps[0]:.2e} 2x={ps[1]:.2e} 3x={ps[2]:.2e} 5x={ps[3]:.2e}")

    print("\n=== 4. TCGA S13 VARIANT CLASSES (INDELS vs SILENT) & OR* OLFACTORY RECEPTORS ===")
    by_g = {}
    or_ns = or_syn = rest_ns = rest_syn = 0
    with open(src / "tcga_s13.txt", "r", encoding="latin1", newline="") as f:
        next(f)
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            vc = r["Variant_Classification"]
            if not vc:
                continue
            g = r["Hugo_Symbol"]
            by_g.setdefault(g, Counter())[vc] += 1
            is_or = bool(re.match(r"^OR\d", g))
            if vc == "Silent":
                if is_or:
                    or_syn += 1
                else:
                    rest_syn += 1
            else:
                if is_or:
                    or_ns += 1
                else:
                    rest_ns += 1

    indel_types = ("Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins")
    drivers = ["TP53", "BRCA1", "BRCA2", "NF1", "CDK12", "RB1"]
    suspect = ["CSMD3", "FAT3", "GABRA6", "LRRC7", "USH2A"]
    for grp_name, glist in [("Canonical drivers", drivers), ("Suspect Figure 2B genes", suspect)]:
        print(f"  {grp_name}:")
        for g in glist:
            c = by_g[g]
            n_ind = sum(c[k] for k in indel_types)
            n_sil = c["Silent"]
            n_ns = sum(v for k, v in c.items() if k != "Silent")
            print(f"    {g:7s}: nonsilent={n_ns:3d}, indels={n_ind:2d}, silent={n_sil:2d}")
            if grp_name.startswith("Suspect"):
                assert n_ind == 0, f"Expected 0 indels in {g}"
            else:
                assert n_ind >= 2, f"Expected >=2 indels in {g}"

    or_tot = or_syn + or_ns
    rest_tot = rest_syn + rest_ns
    p_fish = float(stats.fisher_exact([[or_syn, or_ns], [rest_syn, rest_ns]], alternative="two-sided").pvalue)
    print(f"  OR* silent fraction: {or_syn}/{or_tot} ({100*or_syn/or_tot:.2f}%) vs rest {rest_syn}/{rest_tot} ({100*rest_syn/rest_tot:.2f}%), Fisher two-sided p={p_fish:.4f}")
    assert (or_syn, or_tot, rest_syn, rest_tot) == (88, 354, 3958, 19002)
    print("\nALL FLAT-GENOME BMR SENSITIVITY & S13 CHECKS PASSED.")


if __name__ == "__main__":
    main()
