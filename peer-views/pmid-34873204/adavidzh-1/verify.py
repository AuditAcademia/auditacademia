"""Independent checks of Tsuyuki et al. (2021), PMID 34873204.

Reads only the public article PDF/XML, the two supplementary PDFs and the
Ensembl variation JSON. The regression calculations, supplementary-table
parsers and PDF vector extraction are separate from the report's audit.py.
Requires PyMuPDF, NumPy and SciPy (the versions are listed in README.md).

Run: python3 -I -B verify.py ARTICLE_PDF ARTICLE_XML MOESM1_PDF MOESM2_PDF KDR37_JSON
"""
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import fitz
import numpy as np
from scipy.stats import fisher_exact

article_pdf, article_xml, supp1_pdf, supp2_pdf, kdr_json = (Path(p) for p in sys.argv[1:])

EXPECTED = {
    article_pdf.name: "c31376acba8090a8aaadd8173e8e8175ed4e7c39c5d80c28d85636bf10a08d90",
    article_xml.name: "32fa38cdac9abda7e8b5610aa1e3e19bf080405fc5c270b8d4818531e18bea7d",
    supp1_pdf.name: "92a1f5107c732e8b678069d92d00ba246c3af5271b1cd42e07acb3ff81cf1c9d",
    supp2_pdf.name: "7a28f9c2cfe02d0ebd5c9c7279c52f305bad014a112e10f7430d30cfbae4046f",
}
for path in (article_pdf, article_xml, supp1_pdf, supp2_pdf):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == EXPECTED[path.name], (path.name, digest)
print("article and supplementary hashes match")


def fisher(a, b, c, d):
    return float(fisher_exact([[a, b - a], [c, d - c]], alternative="two-sided").pvalue)


# ---- Article Tables 1 and 2: patient ledger ---------------------------------
root = ET.parse(article_xml)
tables = []
for table in root.iter("table"):
    rows = []
    for tr in table.iter("tr"):
        cells = []
        for cell in tr:
            if cell.tag not in ("td", "th"):
                continue
            text = " ".join("".join(cell.itertext()).split())
            sup = any(node.tag == "sup" for node in cell.iter())
            cells.append((text, sup))
        if cells:
            rows.append(cells)
    tables.append(rows)

groups = [("current", 0), ("past", 1)]
ledger = []
hotspot = {"current": set(), "past": set()}
samples = {}
for group, table_index in groups:
    current = None
    names = []
    for cells in tables[table_index][1:]:
        first = cells[0][0]
        if re.match(r"^(B-GC\d+|S\d+)$", first):
            current = first
            names.append(current)
            gene, sup = cells[1] if len(cells) > 1 else ("No mutation", False)
        else:
            gene, sup = first, cells[0][1]
        if gene == "No mutation":
            continue
        gene = re.match(r"[A-Z0-9]+", gene).group(0)
        ledger.append((group, current, gene, sup))
        if sup:
            hotspot[group].add(current)
    samples[group] = names
    assert len(names) == (55 if group == "current" else 35)

entries_counts = {g: sum(1 for x in ledger if x[0] == g) for g in ("current", "past")}
patients = {g: {x[1] for x in ledger if x[0] == g} for g in ("current", "past")}
points_genes = sorted({x[2] for x in ledger})
black_cells = {(x[1], x[2]) for x in ledger}
assert entries_counts == {"current": 36, "past": 32}
assert (len(patients["current"]), len(patients["past"])) == (28, 19)
assert len(points_genes) == 15 and len(black_cells) == 62
assert (len(hotspot["current"]), len(hotspot["past"])) == (4, 7)
newer = {g: [x for x in samples[g] if x.startswith("B-GC")] for g in ("current", "past")}
older = {g: [x for x in samples[g] if x.startswith("S")] for g in ("current", "past")}
assert (len(newer["current"]), len(newer["past"])) == (43, 29)
assert (len(older["current"]), len(older["past"])) == (12, 6)
assert sum(1 for x in ledger if x[1].startswith("S")) == 14
print(
    "Tables 1-2: 55+35 samples; 36+32 entries; 28+19 patients; 15 genes; "
    "62 gene-person cells; 4+7 hotspot carriers; newer/older patients 43+29 / 12+6; 14 older entries"
)
for subset, names in (("newer", newer), ("older", older)):
    a = len({x[1] for x in ledger if x[0] == "current" and x[1] in names["current"] and x[2] == "TP53"})
    c = len({x[1] for x in ledger if x[0] == "past" and x[1] in names["past"] and x[2] == "TP53"})
    print(f"TP53 carriers {subset}: {a}/{len(names['current'])} vs {c}/{len(names['past'])}")

# From gene to carrier counts in the article tables.
for gene in ("TP53", "KRAS", "PIK3CA", "ERBB2", "MET"):
    a = len({x[1] for x in ledger if x[0] == "current" and x[2] == gene})
    c = len({x[1] for x in ledger if x[0] == "past" and x[2] == gene})
    print(f"table point-mutation carrier {gene}: {a}/55 vs {c}/35 Fisher={fisher(a,55,c,35):.7g}")

# ---- Supplementary Table S2: amplifications and printed fold labels --------
supp1 = fitz.open(supp1_pdf)
s2_lines = [x.strip() for x in supp1[2].get_text().splitlines() if x.strip()]
amplifications = {"current": [], "past": []}
group = None
i = 0
while i < len(s2_lines):
    line = s2_lines[i]
    if line in ("Current", "Past"):
        group = line.lower()
        i += 1
        continue
    if group and i + 3 < len(s2_lines) and re.match(r"^(B-GC\d+|S\d+)$", line):
        sample, gene, fold, reference = s2_lines[i : i + 4]
        amplifications[group].append((sample, gene, float(fold), reference))
        i += 4
        continue
    i += 1

assert len(amplifications["current"]) == 7 and len(amplifications["past"]) == 3
amp_samples = {g: {x[0] for x in amplifications[g]} for g in ("current", "past")}
assert hotspot["current"].isdisjoint(amp_samples["current"])
assert hotspot["past"].isdisjoint(amp_samples["past"])
activation = {g: hotspot[g] | amp_samples[g] for g in ("current", "past")}
assert (len(activation["current"]), len(activation["past"])) == (11, 10)
assert abs(fisher(11, 55, 10, 35) - 0.4444496) < 1e-6
printed_folds = {(x[0], x[1]): x[2] for g in amplifications for x in amplifications[g]}
print("Table S2: 7 current / 3 past amplifications; hotspot union 11/55 vs 10/35; Fisher P=0.44445")

# ---- Supplementary Table S1: KDR and JPT denominators ----------------------
s1_lines = [x.strip() for x in supp1[1].get_text().splitlines() if x.strip()]
idx = next(i for i, x in enumerate(s1_lines) if x == "p.Gln472His")
case_field, ref_field, p_field = s1_lines[idx + 1 : idx + 4]
# The first integer in each cell is the count; the parenthesised decimal is
# the frequency. Read the counts explicitly rather than the frequencies.
a = int(case_field.split()[0])
c = int(ref_field.split()[0])
assert (a, c) == (43, 3819)
freq_case = float(re.search(r"\(([0-9.]+)\)", case_field).group(1))
freq_ref = float(re.search(r"\(([0-9.]+)\)", ref_field).group(1))
assert abs(a / 72 - 0.597) < 0.001 and abs(c / 9546 - 0.400) < 0.001
p_kdr = fisher(43, 72, 3819, 9546)
assert abs(p_kdr - 0.0009859337) < 1e-9
print(f"Table S1 KDR: {a}/72 vs {c}/9546; printed frequencies {freq_case}/{freq_ref}; Fisher P={p_kdr:.10f}")

jpt = json.loads(kdr_json.read_text())
genotypes = {
    x["genotype"]: x["count"]
    for x in jpt["population_genotypes"]
    if x["population"] == "1000GENOMES:phase_3:JPT"
}
alleles = {
    x["allele"]: x["allele_count"]
    for x in jpt["populations"]
    if x["population"] == "1000GENOMES:phase_3:JPT"
}
assert genotypes == {"T|T": 51, "A|T": 38, "A|A": 15}
assert alleles == {"A": 68, "T": 140}
carriers = genotypes["A|A"] + genotypes["A|T"]
assert carriers == 53 and sum(genotypes.values()) == 104
print(f"JPT: {genotypes}; A allele {alleles['A']}/{sum(alleles.values())}; carriers {carriers}/104")
print(
    "KDR unit checks: 43/72 vs 68/208 Fisher=%.7g; vs 53/104 Fisher=%.7g"
    % (fisher(43, 72, 68, 208), fisher(43, 72, 53, 104))
)

# ---- Supplementary Tables S7/S8: matrices and regression rules -------------
S7_SAMPLES = [
    "B-GC1", "B-GC2", "B-GC3", "B-GC4", "B-GC6", "B-GC7", "B-GC8",
    "B-GC9", "B-GC11", "B-GC12", "B-GC13", "B-GC14", "B-GC15", "B-GC16",
    "B-GC17", "B-GC18", "B-GC19", "B-GC21", "B-GC22", "B-GC23", "B-GC25",
    "B-GC26", "B-GC27", "B-GC28", "B-GC30", "B-GC33", "B-GC34", "B-GC35",
    "B-GC37", "B-GC38", "B-GC39", "B-GC41", "B-GC43", "B-GC45", "B-GC46",
    "B-GC47", "B-GC50", "B-GC51", "B-GC52", "B-GC53", "B-GC55", "B-GC56",
]
S8_SAMPLES = [
    "B-GC58", "B-GC60", "B-GC61", "B-GC62", "B-GC63", "B-GC64", "B-GC66",
    "B-GC68", "B-GC70", "B-GC71", "B-GC73", "B-GC74", "B-GC75", "B-GC77",
    "B-GC78", "B-GC80", "B-GC81", "B-GC82", "B-GC83", "B-GC85", "B-GC86",
    "B-GC87", "B-GC88", "B-GC90", "B-GC91", "B-GC92", "B-GC95", "B-GC96",
    "B-GC97", "B-GC98", "B-GC99", "B-GC72",
]


def parse_coverage(page_index, n_samples):
    lines = [x.strip() for x in supp1[page_index].get_text().splitlines() if x.strip()]
    rows = []
    i = 2
    while len(rows) < 190:
        assert lines[i].startswith("AMPL"), (page_index, i, lines[i])
        amp, gene, region, length = lines[i : i + 4]
        values = [int(x) for x in lines[i + 4 : i + 4 + n_samples + 1]]
        assert len(values) == n_samples + 1
        rows.append((amp, gene, region, int(length), values))
        i += 4 + n_samples + 1
    return rows


v7 = parse_coverage(7, 42)
v8 = parse_coverage(8, 32)
for rows, samples in ((v7, S7_SAMPLES), (v8, S8_SAMPLES)):
    assert len(rows) == 190 and len(samples) == len(rows[0][4]) - 1

# Low-coverage rule: an amplicon with <=50 reads; exclude samples with >=10%.
low = {
    s: sum(row[4][S7_SAMPLES.index(s)] <= 50 for row in v7)
    for s in ("B-GC4", "B-GC7")
}
assert low == {"B-GC4": 90, "B-GC7": 119}
print("S7 low coverage: B-GC4=90, B-GC7=119 of 190; exclusion matches Methods")


def panel_ratios(rows, samples, sample, gene):
    values = np.array([r[4][: len(samples)] for r in rows], dtype=float)
    printed_avg = np.array([r[4][len(samples)] for r in rows], dtype=float)
    good = [i for i, s in enumerate(samples) if s not in ("B-GC4", "B-GC7")] if samples is S7_SAMPLES else list(range(len(samples)))
    retained_avg = values[:, good].mean(axis=1)
    y = values[:, samples.index(sample)]
    gene_mask = np.array([r[1] == gene for r in rows])
    out = {}
    for label, x in (("printed", printed_avg), ("retained", retained_avg)):
        def slope(mask, free):
            xx, yy = x[mask], y[mask]
            if free:
                xx = xx - xx.mean()
            return float(xx @ yy / (xx @ xx))
        out[label] = {
            "through": slope(gene_mask, False) / slope(np.ones(len(rows), bool), False),
            "free": slope(gene_mask, True) / slope(np.ones(len(rows), bool), True),
        }
    return out, printed_avg, retained_avg


fit_results = {}
for sample, gene, _ in [(x[0], x[1], x[2]) for g in ("current", "past") for x in amplifications[g] if x[0].startswith("B-GC")]:
    rows = v7 if sample in S7_SAMPLES else v8
    samples = S7_SAMPLES if rows is v7 else S8_SAMPLES
    fits, printed_avg, retained_avg = panel_ratios(rows, samples, sample, gene)
    fit_results[sample] = fits
    printed = printed_folds[(sample, gene)]
    assert round(fits["retained"]["through"], 1) == printed
    print(
        f"{sample} {gene}: printed {printed:.1f}, retained/through {fits['retained']['through']:.5f}, "
        f"retained/free {fits['retained']['free']:.5f}, printed/through {fits['printed']['through']:.5f}"
    )

# ---- Figure 2 vector extraction --------------------------------------------
doc = fitz.open(article_pdf)
page = doc[7]
drawings = page.get_drawings()
frames = []
for z in drawings:
    r = z["rect"]
    if z["type"] == "s" and abs(r.width - 87.05) < 0.3 and abs(r.height - 87.05) < 0.3:
        frames.append(r)
frames.sort(key=lambda r: (round(r.y0, 1), round(r.x0, 1)))
panel_labels = ["B-GC1", "B-GC45", "B-GC73", "B-GC43", "B-GC88", "B-GC38", "B-GC91"]
assert len(frames) == len(panel_labels)


def line_ratio(frame):
    segments = {}
    black = white = 0
    for z in drawings:
        r = z["rect"]
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        if not (frame.x0 - 3 < cx < frame.x1 + 3 and frame.y0 - 8 < cy < frame.y1 + 8):
            continue
        if (
            z["type"] in ("fs", "f")
            and z["items"]
            and z["items"][0][0] == "c"
            and len(z["items"]) == 4
            and 3.7 < r.width < 4.1
        ):
            if z["fill"][0] == 0:
                black += 1
            elif z["fill"][0] == 1:
                white += 1
        if z["type"] == "s" and abs((z.get("width") or 0) - 0.495) < 0.03:
            for item in z["items"]:
                if item[0] != "l":
                    continue
                p0, p1 = item[1], item[2]
                if abs(p0.x - p1.x) > 5 and abs(p0.y - p1.y) > 4:
                    key = tuple(sorted([(round(p0.x, 1), round(p0.y, 1)), (round(p1.x, 1), round(p1.y, 1))]))
                    segments[key] = (p0, p1)
    slopes = sorted(-(p1.y - p0.y) / (p1.x - p0.x) for p0, p1 in segments.values())
    assert len(slopes) == 2, (frame, slopes)
    return slopes[-1] / slopes[0], black, white


drawn = {}
for label, frame in zip(panel_labels, frames):
    ratio, black, white = line_ratio(frame)
    drawn[label] = ratio
    assert black == 190
    sample = label
    rows = v7 if sample in S7_SAMPLES else v8
    samples = S7_SAMPLES if rows is v7 else S8_SAMPLES
    gene = next(g for s, g, _, _ in amplifications["current"] + amplifications["past"] if s == sample)
    fits = fit_results[sample]["retained"]["free"]
    assert white == sum(r[1] == gene for r in rows)
    assert abs(ratio - fits) < 0.01
    print(f"Figure 2 {label}: black markers={black}, white overlays={white}, drawn ratio={ratio:.5f}, data/free={fits:.5f}")
assert drawn["B-GC45"] < 3 and drawn["B-GC91"] < 3
assert abs(drawn["B-GC45"] - 1.5577) < 0.001
assert abs(drawn["B-GC91"] - 2.7888) < 0.001
print(
    "Headline: B-GC45 ERBB2 drawn ratio %.5f and B-GC91 MET drawn ratio %.5f; "
    "printed labels 5.2 and 4.8, both matching retained through-zero fits %.5f and %.5f"
    % (
        drawn["B-GC45"],
        drawn["B-GC91"],
        fit_results["B-GC45"]["retained"]["through"],
        fit_results["B-GC91"]["retained"]["through"],
    )
)
print("ALL INDEPENDENT CHECKS PASS")
