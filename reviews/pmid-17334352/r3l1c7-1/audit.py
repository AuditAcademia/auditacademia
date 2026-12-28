"""Independent quantitative and sequence audit of Sakuma et al., Modern Pathology 2007;20:460-466 (PMID 17334352).

Reads Table 1 counts transcribed from p. 463 and, when given the local path to the official
publisher supplemental Excel file (1-s2.0-S0893395222016313-mmc1.xls), parses all 45 cases and
all sequenced clones directly from the workbook via xlrd. Makes no network requests.
"""

from __future__ import annotations

import hashlib
import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import stats

EXPECTED_MMC1_SHA256 = "b20a44d2e817e9e54525a082233cbed35b4001b12d0687ac6a63da31f45972a5"

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Table 1 (Modern Pathology 2007;20:463) transcribed directly from the printed table:
# (case, age, sex, hp, eradication, fusion_printed, group, vh, hom_printed, som_mut, conf, unconf, no_mut, d_gene, jh)
TABLE1 = [
    (1, 44, "M", "+", "Responsive", "-", "A", "VH3-11", 97.9, "+", False, True, False, "D2-15", "JH5"),
    (2, 61, "M", "+", "Responsive", "-", "A", "VH3-23", 97.3, "+", False, True, False, "D5-12", "JH3"),
    (3, 45, "F", "+", "Responsive", "-", "A", "VH3-23", 100.0, "-", False, False, True, "ND", "JH4"),
    (4, 71, "F", "+", "Responsive", "-", "A", "VH3-23", 96.6, "+", False, True, False, "D3-9", "JH4"),
    (5, 75, "M", "+", "Responsive", "-", "A", "VH3-23", 96.6, "+", False, True, False, "D6-19", "JH3"),
    (6, 57, "F", "+", "Responsive", "-", "A", "VH3-23", 95.9, "+", False, False, True, "D3-10", "JH5"),
    (7, 64, "F", "+", "Responsive", "-", "A", "VH3-23", 93.9, "+", False, True, False, "ND", "JH6"),
    (8, 51, "M", "+", "Responsive", "-", "A", "VH3-23", 93.2, "+", False, True, False, "D2-15", "JH4"),
    (9, 66, "M", "+", "Responsive", "-", "A", "VH3-23", 89.8, "+", False, False, True, "ND", "JH5"),
    (10, 63, "M", "+", "Responsive", "-", "A", "VH3-23", 85.0, "+", False, True, False, "D6-13", "JH5"),
    (11, 65, "F", "+", "Responsive", "-", "A", "VH3-30", 99.3, "-", False, False, True, "D6-19", "JH4"),
    (12, 53, "M", "+", "Responsive", "-", "A", "VH3-30", 99.3, "-", False, True, False, "D2-2", "JH6"),
    (13, 62, "F", "+", "Responsive", "-", "A", "VH3-30", 97.9, "+", False, True, False, "D2-15", "JH4"),
    (14, 52, "F", "+", "Responsive", "-", "A", "VH3-30", 97.3, "+", False, True, False, "D4-17", "JH3"),
    (15, 70, "M", "+", "Responsive", "-", "A", "VH3-30", 81.6, "+", False, True, False, "ND", "JH5"),
    (16, 54, "F", "+", "Responsive", "-", "A", "VH3-35", 94.6, "+", False, True, False, "D5-18", "JH6"),
    (17, 59, "M", "+", "Responsive", "-", "A", "VH3-7", 95.2, "+", False, True, False, "ND", "JH4"),
    (18, 58, "M", "+", "Responsive", "-", "A", "VH3-7", 94.6, "+", True, True, False, "D3-22", "JH3"),
    (19, 52, "M", "+", "Responsive", "-", "A", "VH4-34", 97.2, "+", False, True, False, "D6-13", "JH4"),
    (20, 75, "M", "+", "Responsive", "-", "A", "VH4-34", 83.3, "+", False, False, True, "D1-26", "JH4"),
    (21, 60, "F", "+", "Responsive", "-", "A", "VH4-61", 96.5, "+", False, True, False, "D3-10", "JH5"),
    (22, 70, "M", "+", "Responsive", "-", "A", "VH4-61", 94.4, "+", True, True, False, "D6-13", "JH5"),
    (23, 53, "F", "+", "Responsive", "-", "A", "VH4-61", 86.8, "+", False, False, True, "D6-13", "JH4"),
    (24, 37, "F", "+", "Resistant", "-", "B", "VH1-69", 85.7, "+", False, True, False, "ND", "JH4"),
    (25, 62, "M", "+", "Resistant", "-", "B", "VH3-11", 95.2, "+", False, True, False, "D5-24", "JH6"),
    (26, 41, "F", "-", "Resistant", "+", "B", "VH3-21", 97.3, "+", False, True, True, "D3-10", "JH6"),
    (27, 60, "M", "+", "Resistant", "-", "B", "VH3-30", 98.6, "-", False, True, False, "D2-2", "JH6"),
    (28, 73, "F", "+", "Resistant", "-", "B", "VH3-33", 87.8, "+", False, True, False, "D3-16", "JH4"),
    (29, 70, "F", "+", "Resistant", "-", "B", "VH3-7", 97.3, "+", True, True, False, "D6-19", "JH4"),
    (30, 62, "F", "+", "Resistant", "-", "B", "VH3-7", 86.4, "+", False, True, False, "ND", "JH3"),
    (31, 82, "M", "+", "Resistant", "-", "B", "VH4-34", 97.2, "+", False, True, False, "D3-10", "JH5"),
    (32, 72, "M", "+", "Resistant", "-", "B", "VH4-61", 97.9, "+", False, False, True, "ND", "JH5"),
    (33, 16, "M", "-", "Resistant", "-", "B", "VH4-61", 95.8, "+", False, False, True, "D6-13", "JH4"),
    (34, 43, "M", "-", "Resistant", "+", "C", "VH3-11", 83.0, "+", False, True, False, "ND", "JH4"),
    (35, 50, "M", "-", "Resistant", "+", "C", "VH3-13", 97.9, "+", False, False, True, "D3-22", "JH4"),
    (36, 53, "M", "+", "Resistant", "+", "C", "VH3-21", 95.2, "+", False, False, True, "D4-23", "JH4"),
    (37, 81, "M", "-", "Resistant", "+", "C", "VH3-21", 89.1, "+", False, True, False, "ND", "JH4"),
    (38, 63, "F", "-", "Resistant", "+", "C", "VH3-23", 97.9, "+", False, True, False, "ND", "JH5"),
    (39, 42, "M", "+", "Resistant", "+", "C", "VH3-30", 97.3, "+", False, True, False, "D5-12", "JH6"),
    (40, 70, "F", "+", "Resistant", "+", "C", "VH3-7", 97.9, "+", False, True, False, "ND", "JH6"),
    (41, 70, "M", "-", "Resistant", "+", "C", "VH3-9", 96.6, "+", False, False, True, "D6-19", "JH4"),
    (42, 50, "F", "-", "Resistant", "+", "C", "VH4-61", 99.3, "-", False, True, False, "D3-10", "JH5"),
    (43, 64, "F", "+", "Resistant", "+", "C", "VH4-61", 97.9, "+", False, True, False, "D3-10", "JH5"),
    (44, 78, "F", "-", "Resistant", "+", "C", "VH4-61", 97.2, "+", False, True, False, "ND", "JH5"),
    (45, 60, "F", "+", "Resistant", "+", "C", "VH5-51", 95.9, "+", False, True, False, "ND", "JH3"),
]


def show_2x2(label: str, a: int, b: int, c: int, d: int) -> None:
    or_v, pf_2s = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    _, pf_1s = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    _, pc_ny, _, _ = stats.chi2_contingency([[a, b], [c, d]], correction=False)
    _, pc_y, _, _ = stats.chi2_contingency([[a, b], [c, d]], correction=True)
    or_s = f"{or_v:.2f}" if math.isfinite(or_v) else "inf"
    print(
        f"  {label}: [[{a},{b}],[{c},{d}]] | "
        f"Fisher 2-sided p={pf_2s:.6g} (OR={or_s}) | "
        f"Fisher 1-sided p={pf_1s:.6g} | "
        f"chi2 p={pc_ny:.6g} | Yates p={pc_y:.6g}"
    )


def audit_table1() -> None:
    print("=== 1. SCREENING FLOW AND TABLE 1 SUMMARIES ===")
    print(f"  Screened: 72 responsive + 60 resistant = {72 + 60} (printed: 132)")
    print(f"  Excluded: 78 (no band) + 6 (double) + 3 (nonfunctional) = {78 + 6 + 3} ({87/132*100:.1f}%); retained = {132 - 87}")
    show_2x2("Monoclonal PCR yield (Resp 23/72 vs Res 22/60)", 23, 49, 22, 38)

    for g, printed_str in [("A", "95.8+-1.07"), ("B", "93.9+-1.6"), ("C", "95.8+-4.3")]:
        rows = [r for r in TABLE1 if r[6] == g]
        homs = np.array([r[8] for r in rows])
        hp_pos = sum(1 for r in rows if r[3] == "+")
        fus_pos = sum(1 for r in rows if r[5] == "+")
        som_pos = sum(1 for r in rows if r[9] == "+")
        vh23 = sum(1 for r in rows if r[7] == "VH3-23")
        vh30 = sum(1 for r in rows if r[7] == "VH3-30")
        conf = sum(1 for r in rows if r[10])
        unconf_only = sum(1 for r in rows if (not r[10]) and r[11] and (not r[12]))
        both = sum(1 for r in rows if r[11] and r[12])
        no_only = sum(1 for r in rows if (not r[10]) and (not r[11]) and r[12])
        sd = float(np.std(homs, ddof=1))
        se = sd / math.sqrt(len(homs))
        print(
            f"  Group {g} (n={len(rows)}): HP+={hp_pos}/{len(rows)}, Fusion+ in T1={fus_pos}/{len(rows)}, "
            f"Mut(>2%)={som_pos}/{len(rows)} ({som_pos/len(rows)*100:.1f}%), VH3-23={vh23}, VH3-30={vh30}, combined={vh23+vh30}/{len(rows)} ({(vh23+vh30)/len(rows)*100:.1f}%)"
        )
        print(
            f"    Homology: mean={float(np.mean(homs)):.4f}%, median={float(np.median(homs)):.2f}%, "
            f"SD={sd:.4f}, SE={se:.4f} (printed p. 462: {printed_str})"
        )
        print(f"    Table 1 ongoing marks: Conf={conf}, Unconf-only={unconf_only}, BOTH(Unconf+No)={both}, No-only={no_only}")

    print("\n=== 2. TABLE 2, SINGLE-GENE, H. PYLORI-STRATIFIED, AND MULTIPLICITY CHECKS ===")
    show_2x2("Table 2: VH3-23/30 Group A vs B (printed P=0.0094)", 14, 9, 1, 9)
    show_2x2("Table 2: VH3-23/30 Group A vs C (printed P=0.017)", 14, 9, 2, 10)
    show_2x2("Table 2: VH3-23/30 Group A vs (B+C)", 14, 9, 3, 19)
    show_2x2("VH3-23 ALONE: Group A (9/23) vs B (0/10)", 9, 14, 0, 10)
    show_2x2("VH3-23 ALONE: Group A (9/23) vs C (1/12)", 9, 14, 1, 11)
    show_2x2("VH3-30 ALONE: Group A (5/23) vs B (1/10)", 5, 18, 1, 9)
    show_2x2("VH3-30 ALONE: Group A (5/23) vs C (1/12)", 5, 18, 1, 11)
    show_2x2("H. pylori+ ONLY: VH3-23/30 A (14/23) vs B (1/8)", 14, 9, 1, 7)
    show_2x2("H. pylori+ ONLY: VH3-23/30 A (14/23) vs C (1/5)", 14, 9, 1, 4)
    show_2x2("H. pylori+ ONLY: VH3-23/30 A (14/23) vs (B+C) (2/13)", 14, 9, 2, 11)
    show_2x2("All 45: H. pylori+ (16/36) vs H. pylori- (1/9) for VH3-23/30", 16, 20, 1, 8)
    show_2x2("If Case 26 (VH3-21; T1 fusion='+') is Group C: A vs B (n=9)", 14, 9, 1, 8)
    show_2x2("If Case 26 (VH3-21; T1 fusion='+') is Group C: A vs C (n=13)", 14, 9, 2, 11)

    genes = Counter(r[7] for r in TABLE1)
    fams = Counter(r[7].split("-")[0] for r in TABLE1)
    print(f"  VH family counts across all 45: {dict(fams)} (VH3+VH4 = {fams['VH3']+fams['VH4']}/45 = {(fams['VH3']+fams['VH4'])/45*100:.1f}%)")
    print(f"  Distinct VH genes observed ({len(genes)}): {dict(genes.most_common())}")
    n_pairs = len(genes) * (len(genes) - 1) // 2
    p_ab = stats.fisher_exact([[14, 9], [1, 9]])[1]
    p_ac = stats.fisher_exact([[14, 9], [2, 10]])[1]
    print(f"  Bonferroni across {len(genes)} observed single genes: A vs B={min(1.0, p_ab*len(genes)):.4f}, A vs C={min(1.0, p_ac*len(genes)):.4f}")
    print(f"  Bonferroni across {n_pairs} unordered observed gene pairs: A vs B={min(1.0, p_ab*n_pairs):.4f}, A vs C={min(1.0, p_ac*n_pairs):.4f}")

    hA = [r[8] for r in TABLE1 if r[6] == "A"]
    hB = [r[8] for r in TABLE1 if r[6] == "B"]
    hC = [r[8] for r in TABLE1 if r[6] == "C"]
    for name, x, y in [("A vs B", hA, hB), ("A vs C", hA, hC), ("B vs C", hB, hC)]:
        t_v, p_v = stats.ttest_ind(x, y, equal_var=True)
        print(f"  Student t-test on Table 1 homology ({name}): t={t_v:.3f}, p={p_v:.4f}")


def audit_mmc1(xls_path: Path) -> None:
    import xlrd

    raw_bytes = xls_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    print(f"\n=== 3. DIRECT PARSE OF SUPPLEMENTAL EXCEL ({xls_path.name}) ===")
    print(f"  SHA-256: {sha} | matches expected={sha == EXPECTED_MMC1_SHA256}")

    wb = xlrd.open_workbook(str(xls_path))
    sh = wb.sheet_by_name("data")
    t1_map = {r[0]: r for r in TABLE1}

    case_rows = []
    for r in range(sh.nrows):
        a = str(sh.cell_value(r, 0)).strip()
        m = re.match(r"^Case\s+(\d+)$", a)
        if m:
            case_rows.append((int(m.group(1)), r))

    total_clones = 0
    total_bp = 0
    lt11 = []
    dup_rows = []
    hom_mismatches = []
    ongoing_mismatches = []
    rs_errors = []
    aa_errors = []
    stop_codons = []
    weird_chars = []
    singleton_subs = 0
    confirmed_subs = 0
    ongoing_tally = {"A": [0, 0, 0], "B": [0, 0, 0], "C": [0, 0, 0]}
    excel_homs = {"A": [], "B": [], "C": []}

    for idx, (cnum, r_aa) in enumerate(case_rows):
        r_gl = r_aa + 1
        r_end = case_rows[idx + 1][1] if idx + 1 < len(case_rows) else sh.nrows
        gl_label = str(sh.cell_value(r_gl, 1)).strip()
        aa_label_b = str(sh.cell_value(r_aa, 1)).strip()

        # Find all columns with valid 3-base germline codons
        codon_cols = []
        gl_codons = []
        for col in range(2, sh.ncols):
            val = str(sh.cell_value(r_gl, col)).strip()
            if re.fullmatch(r"[ACGTacgt]{3}", val):
                codon_cols.append(col)
                gl_codons.append(val.upper())
                # Check header amino acid translation
                aa_raw = str(sh.cell_value(r_aa, col)).strip()
                aa_norm = THREE_TO_ONE.get(aa_raw.upper(), aa_raw.upper())
                expected_aa = CODON_TABLE[val.upper()]
                if aa_norm and aa_norm != expected_aa:
                    aa_errors.append((cnum, col, val.upper(), aa_raw, expected_aa))

        clones = []
        for rr in range(r_gl + 1, r_end):
            bval = str(sh.cell_value(rr, 1)).strip()
            m_cnt = re.fullmatch(r"\((\d+)\)", bval)
            if not m_cnt:
                continue
            cnt = int(m_cnt.group(1))
            c_codons = []
            for col in codon_cols:
                raw_c = str(sh.cell_value(rr, col)).strip()
                if "ー" in raw_c:
                    weird_chars.append((cnum, rr + 1, col, raw_c))
                    raw_c = raw_c.replace("ー", "-")
                c_codons.append(raw_c)
            clones.append((rr + 1, cnt, c_codons))

        c_tot = sum(cnt for _, cnt, _ in clones)
        total_clones += c_tot
        if c_tot < 11:
            lt11.append((cnum, c_tot))

        n_bp = len(gl_codons) * 3
        gl_seq = "".join(gl_codons)
        row_seqs = []
        for excel_row, cnt, c_codons in clones:
            total_bp += cnt * n_bp
            seq_parts = []
            for ci, (gc, cc) in enumerate(zip(gl_codons, c_codons)):
                mut_codon = "".join(g if ch == "-" else ch.upper() for g, ch in zip(gc, cc))
                seq_parts.append(mut_codon)
                gl_aa = CODON_TABLE[gc]
                mut_aa = CODON_TABLE[mut_codon]
                if mut_aa == "*":
                    stop_codons.append((cnum, excel_row, cnt, ci, gc, cc, mut_codon))
                if cc != "---":
                    letters = [ch for ch in cc if ch != "-"]
                    is_rep = mut_aa != gl_aa
                    if is_rep and not all(ch.isupper() for ch in letters):
                        rs_errors.append((cnum, excel_row, ci, gc, cc, f"{gl_aa}->{mut_aa} (R with lowercase)"))
                    elif (not is_rep) and not all(ch.islower() for ch in letters):
                        rs_errors.append((cnum, excel_row, ci, gc, cc, f"{gl_aa}->{mut_aa} (S with uppercase)"))
            row_seqs.append((excel_row, cnt, "".join(seq_parts)))

        for i in range(len(row_seqs)):
            for j in range(i + 1, len(row_seqs)):
                if row_seqs[i][2] == row_seqs[j][2]:
                    dup_rows.append((cnum, row_seqs[i][0], row_seqs[i][1], row_seqs[j][0], row_seqs[j][1]))

        dom_seq = row_seqs[0][2]
        dom_muts = sum(1 for a, b in zip(gl_seq, dom_seq) if a != b)
        dom_hom = (n_bp - dom_muts) / n_bp * 100
        t1 = t1_map[cnum]
        grp = t1[6]
        excel_homs[grp].append(dom_hom)
        if abs(round(dom_hom, 1) - t1[8]) > 0.11:
            hom_mismatches.append((cnum, n_bp, dom_muts, dom_hom, t1[8]))

        conf_sites = []
        unconf_sites = []
        for pos in range(n_bp):
            counts: dict[str, int] = {}
            for _, cnt, s in row_seqs:
                counts[s[pos]] = counts.get(s[pos], 0) + cnt
            if len(counts) > 1:
                ordered = sorted(counts.items(), key=lambda kv: -kv[1])
                for base, cnt in ordered[1:]:
                    if cnt > 1:
                        conf_sites.append((pos, ordered[0][0], base, cnt))
                        confirmed_subs += 1
                    else:
                        unconf_sites.append((pos, ordered[0][0], base, cnt))
                        singleton_subs += 1

        has_conf = len(conf_sites) > 0
        has_unconf = len(unconf_sites) > 0
        has_no = (not has_conf) and (not has_unconf)
        if has_conf:
            ongoing_tally[grp][0] += 1
        elif has_unconf:
            ongoing_tally[grp][1] += 1
        else:
            ongoing_tally[grp][2] += 1

        if (has_conf, has_unconf, has_no) != (t1[10], t1[11], t1[12]):
            ongoing_mismatches.append((cnum, grp, (has_conf, has_unconf, has_no), (t1[10], t1[11], t1[12])))

        if cnum == 15:
            print(f"  Case 15 label anomaly: row {r_aa+1} col B='{aa_label_b}', row {r_gl+1} col B='{gl_label}'")

    print(f"  Cases parsed: {len(case_rows)}")
    print(f"  Total clones summed across all 45 cases: {total_clones} (text p. 462 prints: 583; diff={583 - total_clones})")
    print(f"  Cases with <11 clones (text p. 462 claims 'at least 11 clones' per case): {lt11}")
    print(f"  Identical duplicate clone rows within same case: {dup_rows}")
    print(f"  Per-case homology mismatches (>0.1%) vs Table 1: {len(hom_mismatches)} {hom_mismatches}")
    print(f"  Ongoing-mutation mismatches vs Table 1: {ongoing_mismatches}")
    tot_conf = sum(v[0] for v in ongoing_tally.values())
    tot_unconf = sum(v[1] for v in ongoing_tally.values())
    tot_no = sum(v[2] for v in ongoing_tally.values())
    print(f"  Excel ongoing tallies: A={ongoing_tally['A']}, B={ongoing_tally['B']}, C={ongoing_tally['C']}")
    print(f"  Confirmed={tot_conf}/45 ({tot_conf/45*100:.2f}%); Any ongoing (Conf+Unconf)={tot_conf+tot_unconf}/45 ({(tot_conf+tot_unconf)/45*100:.2f}%, printed p. 464: 77%)")
    print(f"  Total bp sequenced={total_bp}; singleton intraclonal subs={singleton_subs} ({singleton_subs/total_bp*1e4:.2f} per 10,000 bp); confirmed subs={confirmed_subs}")
    print(f"  Premature stop codons in sequenced clones: {stop_codons}")
    print(f"  Non-ASCII fullwidth dash artifacts: {ascii(weird_chars)}")
    print(f"  Replacement/silent case-labeling errors: {len(rs_errors)}")
    print(f"  Germline amino-acid header translation errors: {len(aa_errors)}")
    if rs_errors:
        print(f"    Sample R/S errors (first 5): {rs_errors[:5]}")
    if aa_errors:
        print(f"    Sample germline AA header errors (first 5): {aa_errors[:5]}")
    for g in ("A", "B", "C"):
        arr = np.array(excel_homs[g])
        print(f"  Excel homology Group {g}: mean={float(np.mean(arr)):.4f}%, SD={float(np.std(arr, ddof=1)):.4f}, SE={float(np.std(arr, ddof=1))/math.sqrt(len(arr)):.4f}")


def main() -> None:
    audit_table1()
    if len(sys.argv) > 1:
        audit_mmc1(Path(sys.argv[1]))
    else:
        print("\nPass local path to 1-s2.0-S0893395222016313-mmc1.xls as argv[1] to parse all 45 cases directly via xlrd.")


if __name__ == "__main__":
    main()
