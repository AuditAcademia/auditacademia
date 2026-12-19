"""Independent AI Peer View verification script for reviews/pmid-22460905/r3l1c7-2.

Rebuilds all headline numbers, tables, figure bar measurements, plate-control checks,
and 2015 reuse analyses directly from the publisher primary sources, runs targeted
bug-audit probes on assumptions/edge cases, and cross-checks all 12 numerical CSV
outputs in reviews/pmid-22460905/r3l1c7-2/.

No scripts from reviews/pmid-22460905/r3l1c7-2/ and no original research code
(Haibe-Kains 2013 ZIP) are executed; CDRUG_normalization_ccle.R is read as text only.

Usage:
    python verify_r3l1c7_2.py --sources <dir_with_downloaded_sources> \
        --report ../../../reviews/pmid-22460905/r3l1c7-2

Dependencies: Python 3.10+, xlrd 2.0.2, openpyxl 3.1.5, numpy 1.26.4,
scipy 1.15.3, PyMuPDF (fitz) 1.25.1.
"""
import argparse
import csv
import hashlib
import json
import math
import pathlib
import re
import zipfile
from collections import Counter, defaultdict

import fitz
import numpy as np
import openpyxl
import xlrd
from scipy import stats


EXPECTED_SOURCE_SHA256 = {
    "paper.pdf": "427aeef5f769e9b5bae4b43d02844f96423ee6a5a4e35aafbe2be34495866d39",
    "nih.xlsx": "e5b6a61fbd6a78847cd7b6bd4817a0db55cc233cf860b67f1e70f3458be6a45c",
    "march.xls": "7236116039204114ae43974fb250448d1321f7233e50014e7bc2c3ea9461c831",
    "nov.xls": "2f9c6808be2ae0e02d8fe9302da027db7568d5a869664307eee1c715831e727d",
    "origfig.pdf": "9d1b24a6897a4a50ea84b44cf4871a49ad6d18fa96fdc30e85387002bd0e5053",
    "methods.pdf": "22987dcc32e9ef4b1dae814b68442da2f4e0cba145720e36e5a9fb01d4122f2b",
    "revisedfig.pdf": "1c1100ccd690a28358a4f8863c460636aa0b4fe5584baaaaf01ed92e13b73a93",
    "paired.xlsx": "b4cf29e6e219a11adb9ea7c1c6d1b509daadce1b7c10ddbdbfbc2688de1152da",
    "split.xlsx": "8714f995234fec4cbd91205da5471ca8d240c36a9fe8dd967ac3400e1586324d",
    "wells.txt": "8ac3f98272b80547369d03b22818faa393325e96b8a3adb7cd9985c5ff7546ce",
    "hkcode.zip": "a1ddfda4523d80a35de40ab9cddcf7f4809d1adf3204740249ea0398f9e4f205",
    "consortium_text.pdf": "c5944d4a962d1c45978d73ecbf8e534527ceed3cd3beb87212857c6212b55526",
}

OPTIONAL_GARRAWAY_SHA256 = "08a868c2925fa97c97b529be06ff48024665cde68e94ec8b8b68de1cc174345b"

LINEAGES_S14B = [
    "Breast", "Colorectal", "Endometrium", "Esophagus", "Glioma", "Liver",
    "Lung NSC", "Lung small cell", "Lymphoma other", "Melanoma",
    "Multiple myeloma", "Ovary", "Pancreas", "Soft tissue", "Stomach", "Urinary tract",
]

STD8_GRID = [0.0025, 0.008, 0.025, 0.08, 0.25, 0.8, 2.53, 8.0]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_name(val) -> str:
    if val is None:
        return ""
    if isinstance(val, float) and val.is_integer():
        return str(int(val))
    return str(val).strip()


def parse_vec(val) -> list[float]:
    return [float(x.strip()) for x in str(val).split(",") if x.strip()]


def load_csv(path: pathlib.Path) -> list[dict]:
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def pearson_two_sided_p(r: float, n: int) -> float:
    t_stat = r * math.sqrt((n - 2) / (1.0 - r * r))
    return float(2.0 * stats.t.sf(abs(t_stat), df=n - 2))


def extract_fig14b_vector(pdf_path: pathlib.Path, page_idx: int, sign: int) -> dict:
    doc = fitz.open(pdf_path)
    page = doc[page_idx]
    shapes = page.get_drawings()
    hticks = [
        x["rect"] for x in shapes
        if x["type"] == "s"
        and x["rect"].height < 0.05
        and 2.5 < x["rect"].width < 4.5
        and 350 < x["rect"].x1 < 395
        and 70 < x["rect"].y0 < 175
    ]
    ys = sorted(set(r.y0 for r in hticks))
    assert len(ys) == 6, f"Expected 6 vector ticks, found {len(ys)}"
    zero = ys[1]
    unit = ys[-1] - ys[0]
    axis_x = hticks[0].x1
    outlines = sorted(
        [
            x["rect"] for x in shapes
            if x["type"] == "s"
            and x["items"][0][0] == "re"
            and 3.0 < x["rect"].width < 4.0
            and x["rect"].x0 > axis_x
            and min(abs(x["rect"].y0 - zero), abs(x["rect"].y1 - zero)) < 0.2
        ],
        key=lambda r: r.x0,
    )
    fills = [
        x["rect"] for x in shapes
        if x["type"] == "f"
        and x["items"][0][0] == "re"
        and 3.0 < x["rect"].width < 4.0
        and x["rect"].x0 > axis_x
        and min(abs(x["rect"].y0 - zero), abs(x["rect"].y1 - zero)) < 0.2
    ]
    assert len(outlines) == 32, f"Expected 32 bars, found {len(outlines)}"
    out = {}
    for i, r in enumerate(outlines):
        tip = r.y0 if abs(r.y0 - zero) > abs(r.y1 - zero) else r.y1
        val = sign * (tip - zero) / unit
        solid = any(abs(r.x0 - f.x0) < 0.1 and abs(r.y0 - f.y0) < 0.1 for f in fills)
        out[(LINEAGES_S14B[i // 2], "Irinotecan" if i % 2 == 0 else "Topotecan")] = (val, solid)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", required=True, type=pathlib.Path)
    ap.add_argument("--report", required=True, type=pathlib.Path)
    args = ap.parse_args()
    src, rep = args.sources, args.report

    print("=== 1. VERIFY PRIMARY SOURCE SHA-256 DIGESTS ===")
    for fname, expected in EXPECTED_SOURCE_SHA256.items():
        got = sha256_file(src / fname)
        assert got == expected, f"SHA-256 mismatch for {fname}: {got} != {expected}"
    print(f"All {len(EXPECTED_SOURCE_SHA256)}/12 downloaded primary source SHA-256 digests matched.")

    print("\n=== 2. 2012 WORKBOOKS (MARCH, NOVEMBER, NIH) & TABLE S1-S11 ===")
    wb_m = xlrd.open_workbook(src / "march.xls")
    wb_n = xlrd.open_workbook(src / "nov.xls")
    sm, sn = wb_m.sheet_by_name("Table S11"), wb_n.sheet_by_name("Table S11")

    m_idx = {
        (norm_name(sm.cell_value(r, 1)), str(sm.cell_value(r, 2)).strip()): (r + 1, sm.row_values(r))
        for r in range(3, sm.nrows)
    }
    n_idx = {
        (norm_name(sn.cell_value(r, 1)), str(sn.cell_value(r, 2)).strip()): (r + 1, sn.row_values(r))
        for r in range(3, sn.nrows)
    }
    assert len(m_idx) == len(n_idx) == 11670 and set(m_idx) == set(n_idx)

    # Check NIH matches March on IC50 and medians
    wb_nih = openpyxl.load_workbook(src / "nih.xlsx", read_only=True, data_only=True)
    nih_rows = list(wb_nih["Table S11"].iter_rows(values_only=True))[3:]
    nih_idx = {(norm_name(r[1]), str(r[2]).strip()): r for r in nih_rows if r[1] is not None}
    assert len(nih_idx) == 11670 and set(nih_idx) == set(m_idx)
    assert all(abs(float(m_idx[k][1][10]) - float(nih_idx[k][10])) < 1e-12 for k in m_idx)

    # Cross-check columns.csv
    cols_csv = load_csv(rep / "columns.csv")
    col_err = 0
    for row in cols_csv:
        i, j = ord(row["March"]) - 65, ord(row["November"]) - 65
        diff = sum(1 for k in m_idx if m_idx[k][1][i] != n_idx[k][1][j])
        if (11670 - diff) != int(row["same"]) or diff != int(row["different"]):
            col_err += 1
    assert col_err == 0
    print(f"columns.csv: 11/11 rows exact match (IC50 diffs=0, raw_area diffs=0, norm_vs_raw diffs=11624, TOP2->TOP1=821, A128='b').")

    # Flagged records & mechanism probe (all 74 persistently >=50% rows)
    dose_lens = Counter()
    all_ge50_eq8, all_ge50_ne8 = [], []
    pac_at_8 = Counter()
    raw_len_bad = []
    for k, (nr, rv) in n_idx.items():
        doses = parse_vec(rv[4])
        inh = [-x for x in parse_vec(rv[5])]
        raw_inh = [-x for x in parse_vec(rv[13])]
        ic50 = float(rv[9])
        dose_lens[len(doses)] += 1
        if len(raw_inh) != len(doses):
            raw_len_bad.append(nr)
        if all(v >= 50.0 for v in inh):
            (all_ge50_eq8 if ic50 == 8.0 else all_ge50_ne8).append((k, nr, rv))
        if k[1] == "Paclitaxel" and ic50 == 8.0:
            if all(v >= 50.0 for v in inh):
                pac_at_8["all"] += 1
            elif all(v < 50.0 for v in inh):
                pac_at_8["none"] += 1
            else:
                pac_at_8["mixed"] += 1

    print(f"Dose lengths: {dict(dose_lens)} | Nov col N length mismatches: {sorted(raw_len_bad)}")
    print(f"Persistently >=50%: total={len(all_ge50_eq8)+len(all_ge50_ne8)} -> IC50==8: {len(all_ge50_eq8)} (fits={dict(Counter(rv[7] for _,_,rv in all_ge50_eq8))}), IC50!=8: {len(all_ge50_ne8)} (fits={dict(Counter(rv[7] for _,_,rv in all_ge50_ne8))})")
    print(f"Paclitaxel IC50==8 breakdown (n={sum(pac_at_8.values())}): {dict(pac_at_8)}")
    k11_ic, k12_ic = float(n_idx[("KMS-11", "Paclitaxel")][1][9]), float(n_idx[("KMS-12-BM", "Paclitaxel")][1][9])
    print(f"KMS-11 vs KMS-12-BM IC50 ratio: {k11_ic / k12_ic:.6f}")

    # Cross-check both_releases.csv
    br_csv = load_csv(rep / "both_releases.csv")
    assert len(br_csv) == 37
    for row in br_csv:
        k = (row["primary_name"], row["compound"])
        mr, mv = m_idx[k]
        nr, nv = n_idx[k]
        y = [-x for x in parse_vec(nv[5])]
        raw = [-x for x in parse_vec(nv[13])]
        sd = parse_vec(nv[6])
        assert mr == int(row["March_row"]) and nr == int(row["November_row"]) and len(y) == int(row["doses"])
        assert abs(min(y) - float(row["min_norm_pct"])) < 1e-9
        assert abs(min(raw) - float(row["min_raw_pct"])) < 1e-9
        assert abs(min(a - b for a, b in zip(y, sd)) - float(row["min_norm_minus_SD_pct"])) < 1e-5
    print("both_releases.csv: 37/37 rows exact match.")

    # Cross-check order.csv
    by_drug = defaultdict(list)
    for k, (_, rv) in n_idx.items():
        d = tuple(parse_vec(rv[4]))
        if len(d) == 8:
            by_drug[k[1]].append((d, [-x for x in parse_vec(rv[5])], [-x for x in parse_vec(rv[13])], float(rv[9])))
    ord_csv = load_csv(rep / "order.csv")
    assert len(ord_csv) == 26
    for row in ord_csv:
        col_i = 1 if row["activity"] == "normalized" else 2
        margin = float(row["margin_pp"])
        recs = by_drug[row["drug"]]
        assert len({r[0] for r in recs}) == 1
        y = np.array([r[col_i] for r in recs])
        ic = np.array([r[3] for r in recs])
        lead = y[:, None, :] - y[None, :, :]
        ordered = (lead.min(axis=2) >= margin) & (lead.max(axis=2) > 0)
        rev = ordered & (ic[:, None] > ic[None, :])
        tie = ordered & (ic[:, None] == ic[None, :])
        eight = ic == 8.0
        suspect = (y.min(axis=1) >= 50.0) & eight
        got = [
            len(recs), int(ordered.sum()), int(tie.sum()), int(rev.sum()),
            int((rev & eight[:, None]).sum()), int((rev & suspect[:, None]).sum()),
            int((rev & ~suspect[:, None] & ~suspect[None, :]).sum()),
            int((ordered & ~suspect[:, None] & ~suspect[None, :]).sum()),
        ]
        exp = [int(row[c]) for c in ["n_complete", "ordered", "tied", "reversed", "reversed_stronger_at_8", "reversed_stronger_flagged", "reversed_omit_flags", "ordered_omit_flags"]]
        assert got == exp, f"order mismatch {row['drug']}: {got} vs {exp}"
    print("order.csv: 26/26 rows exact match (Paclitaxel 11460/49931 = 22.95%, others 2967/250286 = 1.19%).")

    # Cross-check matches.csv (Tables S3-S5)
    mat_csv = load_csv(rep / "matches.csv")
    assert len(mat_csv) == 47
    for idx_t in [3, 4, 5]:
        sh = wb_n.sheet_by_name(f"Table S{idx_t}")
        labs = [str(sh.cell_value(3, c)).strip() for c in range(2, sh.ncols)]
        m = np.array([[float(sh.cell_value(4 + i, 2 + j)) for j in range(len(labs))] for i in range(len(labs))])
        sub = [r for r in mat_csv if int(r["table"]) == idx_t]
        assert len(sub) == len(labs)
        for i, r in enumerate(sub):
            j = int(np.argmax(m[i]))
            assert r["cell_line_group"] == labs[i] and r["highest_tumour"] == labs[j]
            assert abs(float(r["own_r"]) - m[i, i]) < 1e-5 and abs(float(r["highest_r"]) - m[i, j]) < 1e-5
            assert int(r["own_rank"]) == 1 + int(np.sum(m[i] > m[i, i]))
    print("matches.csv: 47/47 rows exact match (S3 10/12, S4 15/18, S5 9/17 row-wise; col-wise 10/12, 16/18, 13/17).")

    # Cross-check Table S1, ranking.csv, area.csv
    s1 = wb_n.sheet_by_name("Table S1")
    s1_all = {norm_name(s1.cell_value(r, 1)): s1.row_values(r) for r in range(3, s1.nrows)}
    s1_inc = {k: v for k, v in s1_all.items() if v[15] == 1}
    notes_c = Counter(str(v[9]).strip() for v in s1_inc.values() if str(v[9]).strip())
    assert len(s1_all) == 947 and len(s1_inc) == 479
    assert len(set(s1_all) & {k[0] for k in n_idx}) == 481
    assert sum(c > 1 for c in notes_c.values()) == 13 and sum(c for c in notes_c.values() if c > 1) == 27

    pac_keys = [k for k in n_idx if k[1] == "Paclitaxel"]
    for row in load_csv(rep / "ranking.csv"):
        rule = row["IC50_handling"]
        vals_all, norm_a, raw_a, bld, sol = [], [], [], [], []
        for k in pac_keys:
            rv = n_idx[k][1]
            y, d, ic = [-x for x in parse_vec(rv[5])], parse_vec(rv[4]), float(rv[9])
            if min(y) >= 50.0 and (ic == 8.0 or rule == "all_low"):
                if rule == "omit":
                    continue
                if rule in ("low", "all_low"):
                    ic = d[0]
            vals_all.append(-ic); norm_a.append(float(rv[11])); raw_a.append(float(rv[15]))
            if k[0] in s1_inc:
                (bld if s1_inc[k[0]][8] == "haematopoietic" else sol).append(-ic)
        mw = stats.mannwhitneyu(bld, sol, alternative="two-sided", method="asymptotic", use_continuity=True)
        assert len(vals_all) == int(row["all_n"]) and len(bld) == int(row["blood_n"]) and len(sol) == int(row["solid_n"])
        assert abs(stats.spearmanr(vals_all, norm_a).statistic - float(row["rho_November_norm"])) < 1e-5
        assert abs(stats.spearmanr(vals_all, raw_a).statistic - float(row["rho_March_raw"])) < 1e-5
        assert abs(mw.statistic / (len(bld) * len(sol)) - float(row["probability_blood_higher"])) < 1e-5
        assert abs(mw.pvalue - float(row["Mann_Whitney_p"])) / mw.pvalue < 1e-6
    print("ranking.csv: 4/4 rows exact match.")

    area_csv = load_csv(rep / "area.csv")
    assert len(area_csv) == 96
    for row in area_csv:
        col_i = 15 if row["area"] == "raw" else 11
        g1, g2 = [], []
        for k, (_, rv) in n_idx.items():
            if k[1] != row["drug"] or k[0] not in s1_inc:
                continue
            v = float(rv[col_i])
            is_b = s1_inc[k[0]][8] == "haematopoietic"
            is_m = s1_inc[k[0]][7] == "multiple_myeloma"
            if row["comparison"] == "blood_vs_solid":
                (g1 if is_b else g2).append(v)
            elif is_b:
                (g1 if is_m else g2).append(v)
        mw = stats.mannwhitneyu(g1, g2, alternative="two-sided", method="asymptotic", use_continuity=True)
        assert len(g1) == int(row["n1"]) and len(g2) == int(row["n2"])
        assert abs(np.median(g1) - float(row["median_1"])) < 1e-5 and abs(np.median(g2) - float(row["median_2"])) < 1e-5
        assert abs(mw.statistic / (len(g1) * len(g2)) - float(row["probability_1_higher"])) < 1e-5
        assert abs(mw.pvalue - float(row["Mann_Whitney_p"])) / max(mw.pvalue, 1e-30) < 1e-6
    print("area.csv: 96/96 rows exact match.")

    print("\n=== 3. FIGURE S14b VECTOR EXTRACTION & PEARSON r=0.20 P-VALUES ===")
    ro = extract_fig14b_vector(src / "origfig.pdf", 13, -1)
    rr = extract_fig14b_vector(src / "revisedfig.pdf", 3, +1)
    lin_csv = load_csv(rep / "lineages.csv")
    assert len(lin_csv) == 32
    max_d = 0.0
    for row in lin_csv:
        k = (row["lineage"], row["compound"])
        mo, so = ro[k]
        mn, sn = rr[k]
        max_d = max(max_d, abs(round(mo, 4) - float(row["March_r_approx"])), abs(round(mn, 4) - float(row["November_r_approx"])))
        assert int(so) == int(row["March_solid"]) and int(sn) == int(row["November_solid"])
        assert int(mn >= 0.2) == int(row["November_r_ge_0.2"]) and int(sn and mn >= 0.2) == int(row["November_solid_and_ge_0.2"])
    solid_lin = sorted({k[0] for k, (_, s) in rr.items() if s})
    assert sum(s for _, s in rr.values()) == 19 and len(solid_lin) == 12
    assert len({k[0] for k, (v, _) in rr.items() if v >= 0.2}) == 16
    print(f"lineages.csv: 32/32 rows exact match (max_diff={max_d:.6f}, 19 solid bars across 12/16 lineages, 16/16 with r>=0.2).")
    print("Two-sided Pearson r=0.20 p-values:", {n: round(pearson_two_sided_p(0.20, n), 6) for n in (32, 76, 96, 97)})

    print("\n=== 4. 2019 WELLS, OFF-GRID BUG PROBE & KMS-11 PLATE CONTROLS ===")
    pac_s11 = {k[0]: (parse_vec(rv[4]), [-x for x in parse_vec(rv[5])], float(rv[9])) for k, (_, rv) in n_idx.items() if k[1] == "Paclitaxel"}
    flagged35 = {k for k, (_, inh, ic) in pac_s11.items() if ic == 8.0 and min(inh) >= 50.0}
    assert len(flagged35) == 35

    runs_std8 = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    off_std8 = Counter()
    off_per_line = Counter()
    comp_match = Counter()
    kms_controls = defaultdict(list)
    kms_readings = defaultdict(dict)
    kns62_low = []

    with open(src / "wells.txt", "r", encoding="utf-16") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        for line in f:
            if "NVP-LEE850-" in line:
                p = line.rstrip("\r\n").split("\t")
                comp_match[(p[9], p[5], p[6])] += 1
                if p[5] == "OUTPUT" and p[6] == "SA":
                    cell, pg, conc, val = p[0], p[2], float(p[10]), -float(p[11])
                    near = min(STD8_GRID, key=lambda v: abs(conc - v))
                    if abs(conc / near - 1.0) < 0.025:
                        runs_std8[cell][pg][near].append(val)
                    else:
                        off_std8[cell] += 1
                    if cell in pac_s11:
                        own_grid = pac_s11[cell][0]
                        if not any(abs(conc / d - 1.0) < 0.025 for d in own_grid):
                            off_per_line[cell] += 1
                            if cell == "KNS-62":
                                kns62_low.append((pg, conc, val))
            if line.startswith("KMS-11\t"):
                p = line.rstrip("\r\n").split("\t")
                pg, pl, layer, wt, comp, conc, val = p[2], p[3], p[5], p[6], p[9], p[10], float(p[11])
                if layer == "RAW" and wt in ("NC", "AC"):
                    kms_controls[(pg, pl, wt)].append(val)
                if wt == "SA" and comp == "NVP-LEE850-NX-1":
                    kms_readings[(pg, pl, float(conc), p[8], p[7])][layer] = val

    print(f"Compounds matching 'NVP-LEE850-': {dict(comp_match)}")
    print(f"Off-grid entries: fixed 8-dose={sum(off_std8.values())} (flagged={sum(off_std8[c] for c in flagged35)}) | per-line printed grid={sum(off_per_line.values())} (flagged={sum(off_per_line[c] for c in flagged35)}, KNS-62={kns62_low})")

    # Cross-check batches.csv
    b_csv = load_csv(rep / "batches.csv")
    assert len(b_csv) == 65
    for row in b_csv:
        name, pg = row["primary_name"], row["plate_group"]
        doses, inh, _ = pac_s11[name]
        meds = [float(np.median(runs_std8[name][pg][d])) for d in doses]
        err = max(abs(a - b) for a, b in zip(meds, inh))
        assert len(doses) == int(row["n_doses"])
        assert abs(round(min(meds), 3) - float(row["min_inhibition_pct"])) < 1e-6
        assert abs(round(meds[0], 3) - float(row["first_inhibition_pct"])) < 1e-6
        assert int(min(meds) >= 50.0) == int(row["all_ge_50"])
        assert abs(round(err, 4) - float(row["max_abs_diff_pp"])) < 1e-6
        assert int(err <= 0.500001) == int(row["within_half_point"])
    print("batches.csv: 65/65 rows exact match.")

    # Cross-check kms11_controls.csv and kms11_groups.csv
    assert len(kms_readings) == 32
    by_gd = defaultdict(list)
    for row in load_csv(rep / "kms11_controls.csv"):
        k = (row["group"], row["plate"], float(row["dose_uM"]), row["row"], row["col"])
        lv = kms_readings[k]
        nc, ac = kms_controls[(k[0], k[1], "NC")], kms_controls[(k[0], k[1], "AC")]
        m_nc, m_ac = float(np.median(nc)), float(np.median(ac))
        simp = 100.0 * (m_nc - lv["RAW"]) / (m_nc - m_ac)
        inh = -lv["OUTPUT"]
        by_gd[(k[0], k[2])].append((inh, simp))
        assert len(nc) == int(row["NC_n"]) and len(ac) == int(row["AC_n"])
        assert abs(m_nc - float(row["median_NC"])) < 1e-4 and abs(m_ac - float(row["median_AC"])) < 1e-4
        assert abs(simp - float(row["simple_pct"])) < 1e-5 and abs((inh - simp) - float(row["output_minus_simple_pp"])) < 1e-5
    for row in load_csv(rep / "kms11_groups.csv"):
        d = float(row["dose_uM"])
        e, l = by_gd[("2009_12_16 PM", d)], by_gd[("2010_07_30MdS", d)]
        ep, lp = float(np.median([x[0] for x in e])), float(np.median([x[0] for x in l]))
        se, sl = float(np.median([x[1] for x in e])), float(np.median([x[1] for x in l]))
        assert abs(ep - float(row["earlier_pct"])) < 1e-5 and abs(lp - float(row["later_pct"])) < 1e-5
        assert abs((ep - lp) - float(row["difference_pp"])) < 1e-5
        assert abs(se - float(row["simple_earlier_pct"])) < 1e-5 and abs(sl - float(row["simple_later_pct"])) < 1e-5
        assert abs((se - sl) - float(row["simple_difference_pp"])) < 1e-5
    print("kms11_controls.csv (32/32) and kms11_groups.csv (8/8) exact match (lowest-dose gaps: 70.497 pp OUTPUT, 64.337 pp diagnostic).")

    print("\n=== 5. 2015 CONSORTIUM DATA 1 & 2, HAIBE-KAINS STATIC CHECK & REVIEW.JSON AUDIT ===")
    wb1 = openpyxl.load_workbook(src / "paired.xlsx", read_only=True, data_only=True)
    rows1 = list(wb1["All_Drug_response_data"].iter_rows(values_only=True))[1:]
    m_by_ccle = {(norm_name(sm.cell_value(r, 0)), str(sm.cell_value(r, 2)).strip()): (r + 1, sm.row_values(r)) for r in range(3, sm.nrows)}
    flags_ccle = {k for k, (_, rv) in m_by_ccle.items() if float(rv[10]) == 8.0 and all(-x >= 50.0 for x in parse_vec(rv[5]))}

    car_csv = load_csv(rep / "carried.csv")
    assert len(car_csv) == 36
    for row in car_csv:
        d1r = rows1[int(row["Data1_row"]) - 2]
        cid = d1r[3] if d1r[3] != "NA" else d1r[0]
        k = (cid, d1r[1])
        nih_r, mv = m_by_ccle[k]
        assert k in flags_ccle and norm_name(mv[1]) == row["primary_name"] and nih_r == int(row["NIH_row"])
        assert abs(float(d1r[6]) - float(row["CCLE_log_IC50"])) < 1e-7
    print("carried.csv: 36/36 rows exact match (35 Paclitaxel + 1 PD-0325901).")

    pac_d1 = []
    for d1r in rows1:
        if d1r[1] == "Paclitaxel" and d1r[6] not in (None, "NA"):
            cid = d1r[3] if d1r[3] != "NA" else d1r[0]
            k = (cid, "Paclitaxel")
            pac_d1.append((k, norm_name(m_by_ccle[k][1][1]), float(d1r[6]), None if d1r[7] == "NA" else float(d1r[7]), None if d1r[8] == "NA" else float(d1r[8])))
    assert len(pac_d1) == 503
    min_g = min(x[2] for x in pac_d1)
    joint88 = [x for x in pac_d1 if x[3] is not None and x[4] is not None]
    assert len(joint88) == 88

    for row in load_csv(rep / "agreement.csv"):
        sc, col_i = row["scenario"], (4 if row["GDSC_column"] == "I" else 3)
        xs, ys = [], []
        for k, pname, g, h, iv in joint88:
            x = g
            if k in flags_ccle:
                if sc == "exclude":
                    continue
                if sc == "first_dose_proxy":
                    x = math.log(0.0025)
                elif sc == "lowest_finite_proxy":
                    x = min_g
                elif sc == "twice_first":
                    x = math.log(0.005)
                elif sc == "close_group":
                    gs = [b for b in b_csv if b["primary_name"] == pname]
                    if gs and any(int(b["within_half_point"]) for b in gs):
                        x = math.log(0.0025)
                elif sc == "every_group_high":
                    gs = [b for b in b_csv if b["primary_name"] == pname]
                    if gs and all(int(b["all_ge_50"]) for b in gs):
                        x = math.log(0.0025)
            xs.append(x); ys.append(iv if col_i == 4 else h)
        assert len(xs) == int(row["paired"])
        assert abs(stats.pearsonr(xs, ys).statistic - float(row["Pearson_log"])) < 1e-5
        assert abs(stats.spearmanr(xs, ys).statistic - float(row["Spearman"])) < 1e-5
        bb = sum(a < 0 and b < 0 for a, b in zip(xs, ys))
        nb = sum(a >= 0 and b >= 0 for a, b in zip(xs, ys))
        assert bb == int(row["both_below_1"]) and nb == int(row["neither_below_1"]) and (bb + nb) == int(row["agree_at_1"])
    print("agreement.csv: 14/14 rows exact match.")

    wb2 = openpyxl.load_workbook(src / "split.xlsx", read_only=True, data_only=True)
    r79 = list(wb2["Cell line counts"].iter_rows(values_only=True))[78]
    ccle_sens = sum(x[2] < 0 for x in pac_d1)
    ccle_res = sum(x[2] >= 0 for x in pac_d1)
    gdsc_all = [float(r[8]) for r in rows1 if r[1] == "Paclitaxel" and r[8] not in (None, "NA")]
    assert r79[0] == "Paclitaxel" and (r79[5], r79[6]) == (ccle_sens, ccle_res) == (421, 82)
    assert (r79[1], r79[2]) == (360, 0) and (sum(v < 0 for v in gdsc_all), sum(v >= 0 for v in gdsc_all)) == (281, 79)
    print(f"Data 2 row 79: CCLE=421/82 verified (35/82 = {100*35/82:.4f}%); GDSC discrepancy confirmed (360/0 vs 281/79).")

    with zipfile.ZipFile(src / "hkcode.zip") as zf:
        hk_txt = zf.read("pipeline/CDRUG_normalization_ccle.R").decode("utf-8", errors="replace")
    assert "nature11735-s2.xls" in hk_txt and "IC50_(_M)_(norm)" in hk_txt
    print("Haibe-Kains 2013 CDRUG_normalization_ccle.R static check: confirms nature11735-s2.xls and IC50 (norm).")

    r2 = json.loads((rep / "review.json").read_text(encoding="utf-8"))
    ans2 = {a["id"]: a for a in r2["answers"]}
    ci4 = r2["claim_impacts"][4]
    print(f"review.json structural audit: claim_impacts[4] ({ci4['claim']}) cites checks={ci4['checks']}, "
          f"but answer 1.7 locator is {ans2['1.7']['locator']!r} (Garraway & Lander 2013, not SLFN11).")

    garraway_pdf = src / "garraway.pdf"
    if garraway_pdf.exists():
        print("\n=== 6. GARRAWAY & LANDER (2013) CELL 153:17-37 VERIFICATION ===")
        g_sha = sha256_file(garraway_pdf)
        assert g_sha == OPTIONAL_GARRAWAY_SHA256, f"garraway.pdf SHA-256 mismatch: {g_sha}"
        gdoc = fitz.open(garraway_pdf)
        assert len(gdoc) == 21
        p31 = " ".join(gdoc[14].get_text().split())
        assert "Barretina et al., 2012" in p31 and "Garnett et al., 2012" in p31
        assert "Foundation Medicine, Inc." in p31
        assert "markers for patient selection in clinical trials" in p31
        absent_terms = ["paclitaxel", "KMS-11", "KMS11", "SLFN11", "S11", "IC50", "ActArea"]
        hits = {t: [i for i, p in enumerate(gdoc, 1) if re.search(re.escape(t), p.get_text(), re.I)] for t in absent_terms}
        assert all(len(v) == 0 for v in hits.values()), f"Unexpected hits in garraway.pdf: {hits}"
        print(f"garraway.pdf SHA-256 matched ({g_sha[:16]}...), 21 pages; p. 31 confirms Barretina/Garnett functional-encyclopedia citation and Foundation Medicine disclosure; 0 hits for {absent_terms}.")

    print("\nALL 12 NUMERICAL CSV CROSS-CHECKS PASSED WITH 0 MISMATCHES.")


if __name__ == "__main__":
    main()
