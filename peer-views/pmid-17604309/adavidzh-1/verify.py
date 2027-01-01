#!/usr/bin/env python3
"""Independent check of Smits et al. Supplementary Tables SSU.xls and LSU.xls.

Uses xlrd to inspect the two supplementary workbooks directly. Checks the
double-counted kinetoplastid protein, the N. crassa locus duplicate, and the
human Ppe1 inclusion/count contradiction.
"""
import sys
import xlrd


def rows(wb):
    sh = wb.sheet_by_index(0)
    header = [str(sh.cell_value(0, c)).strip() for c in range(sh.ncols)]
    out = []
    for r in range(2, sh.nrows):
        vals = [sh.cell_value(r, c) for c in range(sh.ncols)]
        label = str(vals[0]).strip()
        yeast = str(vals[1]).strip()
        if not label and not yeast:
            continue
        out.append((r + 1, label, yeast, vals))
    return header, out


def nonempty(v):
    s = str(v).strip()
    return bool(s)


def main():
    ssu_path, lsu_path = sys.argv[1:3]
    ssu_wb = xlrd.open_workbook(ssu_path)
    lsu_wb = xlrd.open_workbook(lsu_path)
    ssu_h, ssu_rows = rows(ssu_wb)
    lsu_h, lsu_rows = rows(lsu_wb)
    assert ssu_h[0] == "MRP" and "Hsa" in ssu_h and "Tbr" in ssu_h and "Lma" in ssu_h
    assert lsu_h[0] == "MRP" and "Hsa" in lsu_h

    # Human rows (Hsa column), including Ppe1.
    hsa_ssu = [r for r in ssu_rows if nonempty(r[3][ssu_h.index("Hsa")])]
    hsa_lsu = [r for r in lsu_rows if nonempty(r[3][lsu_h.index("Hsa")])]
    assert len(hsa_ssu) == 33, len(hsa_ssu)
    assert len(hsa_lsu) == 48, len(hsa_lsu)
    assert len(hsa_ssu) + len(hsa_lsu) == 81
    ppe1 = [r for r in ssu_rows if r[2] == "Ppe1"]
    assert len(ppe1) == 1
    assert str(ppe1[0][3][ssu_h.index("Hsa")]).strip() == "PPME1_HUMAN"
    assert len(hsa_ssu) + len(hsa_lsu) - 1 == 80

    # Exact duplicate identifiers across S34 and LmjF26.2270.
    s34 = [r for r in ssu_rows if r[1] == "S34"]
    lmj = [r for r in ssu_rows if r[1] == "LmjF26.2270"]
    assert len(s34) == 1 and len(lmj) == 1
    for sp in ("Tbr", "Lma"):
        col = ssu_h.index(sp)
        assert str(s34[0][3][col]).strip() == str(lmj[0][3][col]).strip()
    assert str(s34[0][3][ssu_h.index("Tbr")]).strip() == "Tb927.8.5280"
    assert str(s34[0][3][ssu_h.index("Lma")]).strip() == "Q4Q8W5"

    # Row-count totals cited by the article/figures.
    for sp, expected in (("Tbr", 66), ("Lma", 66)):
        s_col = ssu_h.index(sp)
        l_col = lsu_h.index(sp)
        n = sum(nonempty(r[3][s_col]) for r in ssu_rows) + sum(
            nonempty(r[3][l_col]) for r in lsu_rows
        )
        assert n == expected, (sp, n)

    # Unique Tbr/Lma protein IDs after collapsing S34/LmjF26.2270: 65.
    for sp, target in (("Tbr", "Tb927.8.5280"), ("Lma", "Q4Q8W5")):
        s_col = ssu_h.index(sp)
        l_col = lsu_h.index(sp)
        ids = [str(r[3][s_col]).strip() for r in ssu_rows if nonempty(r[3][s_col])]
        ids += [str(r[3][l_col]).strip() for r in lsu_rows if nonempty(r[3][l_col])]
        uniq = set(ids)
        assert len(uniq) == 65, (sp, len(ids), len(uniq))
        assert ids.count(target) == 2

    # N. crassa locus NCU07386 appears as .1 and .2 on distinct rows.
    ncr = ssu_h.index("Ncr")
    ncr_vals = [str(r[3][ncr]).strip() for r in ssu_rows if nonempty(r[3][ncr])]
    assert ncr_vals.count("NCU07386.1") == 1
    assert ncr_vals.count("NCU07386.2") == 1
    assert sum(v.startswith("NCU07386") for v in ncr_vals) == 2

    print("Human rows: SSU=%d LSU=%d total=%d; Ppe1 present=%s; without Ppe1=%d" % (
        len(hsa_ssu), len(hsa_lsu), len(hsa_ssu) + len(hsa_lsu),
        bool(ppe1), len(hsa_ssu) + len(hsa_lsu) - 1))
    print("S34 and LmjF26.2270 share Tbr=Tb927.8.5280 and Lma=Q4Q8W5; unique Tbr/Lma counts=65/65")
    print("N. crassa NCU07386.1 and NCU07386.2 occupy two distinct rows")
    print("ALL INDEPENDENT CHECKS PASS")


if __name__ == "__main__":
    main()
