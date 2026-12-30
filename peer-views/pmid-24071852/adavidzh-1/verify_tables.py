"""Independent recount of the Zack et al. (2013) supplementary tables.

Inputs (publisher files, listed by URL and SHA-256 in README.md):
  41588_2013_BFng2760_MOESM70_ESM.xls   (Supplementary Table 1)
  41588_2013_BFng2760_MOESM71_ESM.xls   (Supplementary Table 2)
  41588_2013_BFng2760_MOESM72_ESM.xlsx  (Supplementary Table 3)
  41588_2013_BFng2760_MOESM73_ESM.xlsx  (Supplementary Table 4)
The two .xls files are OOXML containers and are opened from bytes.
No workbook is saved; no macros are executed.
Run: python3 -I -B verify_tables.py <directory holding the four files>
"""
import io
import re
import statistics
import sys
from itertools import combinations
from pathlib import Path

from openpyxl import load_workbook

src = Path(sys.argv[1])
PAT = "41588_2013_BFng2760_MOESM{}_ESM.{}"


def load(num, ext, read_only=True):
    data = (src / PAT.format(num, ext)).read_bytes()
    return load_workbook(io.BytesIO(data), read_only=read_only, data_only=True)


# ---- Supplementary Table 1 ----
wb = load(70, "xls")
ws = wb[wb.sheetnames[0]]
lineages = [ws.cell(r, 1).value for r in range(5, 16)]
S1 = {}
for r, name in zip(range(5, 16), lineages):
    v = [ws.cell(r, c).value for c in range(1, 12)]
    S1[name] = dict(considered=v[1], qc=v[2], amp=v[3], dele=v[4], cov=v[5], calls=v[7], wgd=v[9])
row16 = [ws.cell(16, c).value for c in range(1, 12)]
print("S1 pan-cancer row:", row16[1:])
for k in ("considered", "qc", "cov", "calls", "wgd"):
    s = sum(v[k] or 0 for v in S1.values())
    assert s == row16[{"considered": 1, "qc": 2, "cov": 5, "calls": 7, "wgd": 9}[k]], k
assert sum(v["amp"] for v in S1.values()) == 255 and sum(v["dele"] for v in S1.values()) == 376
calls, wgd, qc = row16[7], row16[9], row16[2]
assert calls == 3847 and wgd == 1536 and qc == 4934
pct_called = 100 * wgd / calls
pct_qc = 100 * wgd / qc
missing = qc - calls
upper = 100 * (wgd + missing) / qc
print(f"S1: {wgd} WGD/{calls} called = {pct_called:.4f}%; {wgd}/{qc} QC = {pct_qc:.4f}%; "
      f"missing {missing}; range {pct_qc:.4f}% to {upper:.4f}%")
assert abs(pct_called - 39.9272160125) < 1e-8
assert abs(upper - 53.1617349007) < 1e-8
assert 4957 - 4934 == 23 and row16[5] == 4670
print(f"S1: 4,957-4,934={4957-4934} exclusions; coverage {row16[5]}; 4,870-4,670={4870-row16[5]}")

# ---- Supplementary Table 3 (also read cell number formats/values for dates) ----
wb3 = load(72, "xlsx", read_only=False)
lin = ["BLCA", "BRCA", "CRC", "GBM", "HNSC", "KIRC", "LAML", "LUAD", "LUSC", "OV", "UCEC"]
S1_NAME = {"BLCA": "Bladder", "BRCA": "Breast", "CRC": "Colorectal", "GBM": "GBM",
           "HNSC": "Head and neck", "KIRC": "Kidney clear cell", "LAML": "AML*",
           "LUAD": "Lung adeno", "LUSC": "Lung squamous", "OV": "Ovarian", "UCEC": "Endometrial"}


def wide_count(ws):
    row = next(ws.iter_rows(min_row=4, max_row=4, values_only=True))
    return sum(1 for v in row[1:] if v not in (None, ""))


amp3 = {l: wide_count(wb3[f"amp_genes.annotated.{l}.txt"]) for l in lin}
del3 = {l: wide_count(wb3[f"del_genes.annotated.{l}.txt"]) for l in lin}
totals = sorted(amp3[l] + del3[l] for l in lin)
assert sum(amp3.values()) == 322 and sum(del3.values()) == 448
assert sum(totals) == 770 and statistics.median(totals) == 74 and (min(totals), max(totals)) == (25, 95)
diff = sum(amp3[l] != S1[S1_NAME[l]]["amp"] for l in lin) + sum(del3[l] != S1[S1_NAME[l]]["dele"] for l in lin)
assert diff == 22
pooled_amp = wide_count(wb3["amp_genes.All_cancer"])
pooled_del = wide_count(wb3["del_genes.All_cancer"])
assert (pooled_amp, pooled_del) == (70, 70) and row16[3] + row16[4] == 84
print(f"S3: amp {sum(amp3.values())}, del {sum(del3.values())}, total 770; median {statistics.median(totals)}, "
      f"range {min(totals)}-{max(totals)}; lineage/direction cells differing from S1: {diff}/22")
print(f"S3 pooled {pooled_amp} amp + {pooled_del} del = 140; S1 pooled {row16[3]}+{row16[4]} = 84")

date_cells = 0
date_sheets = 0
pooled_dates = []
for sn in wb3.sheetnames:
    ws = wb3[sn]
    n = 0
    for row in ws.iter_rows(min_row=5):
        for c in row:
            if c.is_date:
                n += 1
                if sn in ("amp_genes.All_cancer", "del_genes.All_cancer"):
                    pooled_dates.append((sn, c.coordinate, str(c.value)[:10]))
    if n:
        date_sheets += 1
        date_cells += n
assert date_cells == 48 and date_sheets == 19 and len(pooled_dates) == 3
print(f"S3 date cells: {date_cells} on {date_sheets} sheets; pooled: {pooled_dates}")
col_y = []
for row in wb3["amp_genes.All_cancer"].iter_rows(min_row=5, values_only=True):
    if len(row) > 24 and row[24]:
        col_y.append(row[24])
assert len(col_y) == 21 and col_y.count("RAB34") == 2 and len(set(col_y)) == 20
print(f"S3 pooled amp column Y: {len(col_y)} slots, {col_y.count('RAB34')} RAB34, {len(set(col_y))} distinct")

# ---- Supplementary Table 2 ----
wb2 = load(71, "xls")
ws2 = wb2["amp_peak_info_130818.txt"]
amp = [[ws2.cell(r, c).value for c in range(1, 9)] for r in range(6, 76)]
dele = [[ws2.cell(r, c).value for c in range(1, 9)] for r in range(80, 150)]
assert len(amp) == 70 and len(dele) == 70 and all(p[0] for p in amp + dele)


def tags(s):
    return [t.strip() for t in str(s).split(",") if t.strip()] if s else []


small = [p for p in amp + dele if p[5] is not None and p[5] < 25]
assert len(small) == 112
first_k = [p for p in small if tags(p[6]) and tags(p[6])[0].endswith("K")]
assert len(first_k) == 35
mut = [p for p in small if p[7] not in (None, "")]
mut_entries = sum(len([t for t in str(p[7]).split(",") if t.strip()]) for p in mut)
assert len(mut) == 32 and mut_entries == 35
results = {}
for name, plist in (("amp", amp), ("del", dele)):
    sm = [p for p in plist if p[5] is not None and p[5] < 25]
    km = []
    exact = []
    for p in sm:
        ks = [t[:-1].strip() for t in tags(p[6]) if t.endswith("K")]
        if ks and p[7] not in (None, ""):
            km.append(p)
            mt = set(re.findall(r"[A-Za-z][A-Za-z0-9\-.]*", str(p[7])))
            if set(ks) & mt:
                exact.append(p)
    results[name] = (len(km), len(exact), [p[0] for p in km if p not in exact])
assert results == {"amp": (8, 7, ["NKX2-1"]), "del": (12, 11, ["IKZF2"])}
print("S2: 140 peaks; 112 under 25 genes; 35 first-target K; 32 small peaks with 35 mutation entries; "
      "K+mutation peaks amp 8 (7 exact), del 12 (11 exact); exceptions NKX2-1, IKZF2")

# ---- Supplementary Table 4 ----
wb4 = load(73, "xlsx")


def pairs(sn, header_row):
    ws = wb4[sn]
    out = []
    for row in ws.iter_rows(min_row=header_row + 1, values_only=True):
        if row and isinstance(row[0], (int, float)) and row[1] is not None and row[2] is not None:
            out.append(row)
    return out


P = {}
for sn, hr in (("Anti_correlations_all_SCNAs", 1), ("Correlations_all_SCNAs", 10),
               ("Anti_correlations_high_level", 1), ("Correlations_high_level", 1)):
    rows = pairs(sn, hr)
    qs = [r[3] for r in rows if len(r) > 3 and isinstance(r[3], (int, float))]
    P[sn] = rows
    print(f"S4 {sn}: {len(rows)} pairs; q>0.25 stored: {sum(q > 0.25 for q in qs)}; "
          f"q<=0.25: {sum(q <= 0.25 for q in qs)}")
an = P["Anti_correlations_all_SCNAs"]
pos = P["Correlations_all_SCNAs"]
tall = [r[3] for r in an if isinstance(r[3], (int, float)) and r[3] > 0.25]
assert len(an) == 396 and len(pos) == 40 and len(P["Anti_correlations_high_level"]) == 108
assert len(P["Correlations_high_level"]) == 3
assert len(tall) == 29 and min(tall) == 0.250111 and max(tall) == 0.254714
assert sum(1 for r in pos if isinstance(r[3], (int, float)) and r[3] > 0.25) == 2
ws4 = wb4["Peak_IDs"]
ranks = [ws4.cell(r, 1).value for r in range(2, 142)]
assert sorted(ranks) == list(range(1, 141))
deg = lambda rows, pid=71: sum(1 for r in rows if r[1] == pid or r[2] == pid)
assert deg(an) == 9 and deg(P["Anti_correlations_high_level"]) == 15
print(f"S4 Peak_IDs: {len(ranks)} ranks 1-140; CDKN2A degree: all {deg(an)}, high-level {deg(P['Anti_correlations_high_level'])}")

# ---- Derived bounds: 112 small peaks and BH lower bound ----
small_all = [p for p in amp + dele if p[5] is not None and p[5] < 25]
chrom = {}
for p in amp + dele:
    chrom[p[0]] = str(p[3]).split(":")[0]
same = sum(1 for a, b in combinations(small_all, 2) if chrom[a[0]] == chrom[b[0]])
assert len(small_all) * (len(small_all) - 1) // 2 - same == 5906
p_le = [r for r in an if r[0] <= 0.015312]
assert len(p_le) == 369
ordered = sorted(an, key=lambda r: (r[0], r[3]))
row = ordered[368]
p, q, eps = row[0], row[3], 5e-7
lower = 369 * (q - eps) / (p + eps)
assert (p, q) == (0.015312, 0.251142) and abs(lower - 6051.9976163265) < 1e-8
print(f"Derived: 112 small peaks -> {5906} interchromosomal pairs; 369 p<=0.015312; "
      f"row {row} gives BH lower bound m >= {lower:.4f}")
print("ALL TABLE CHECKS PASS")
