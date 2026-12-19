#!/usr/bin/env python3
"""Recount the supplements to Zack et al. (2013), DOI 10.1038/ng.2760.

Python 3.10+. PyMuPDF is used only to read Supplementary Figure 2e.
Reads local files only. Never saves or executes a source workbook.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import date, timedelta
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import median
from xml.etree import ElementTree as ET
from zipfile import ZipFile

X = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
LINEAGES = ("BLCA", "BRCA", "CRC", "GBM", "HNSC", "KIRC", "LAML", "LUAD", "LUSC", "OV", "UCEC")
POOL = ("amp_genes.All_cancer", "del_genes.All_cancer")
DUPLICATE = "amp_genes.annotated.pancan12.tx"
ALL_NEG = "Anti_correlations_all_SCNAs"
HIGH_NEG = "Anti_correlations_high_level"
PAIRS = (ALL_NEG, "Correlations_all_SCNAs", HIGH_NEG, "Correlations_high_level")
EPS = Fraction(1, 2_000_000)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source(folder, number):
    suffix = re.compile(rf"MOESM{number}_ESM\.(?:xls[x]?|pdf)$", re.I)
    matches = [f for f in folder.iterdir() if f.is_file() and suffix.search(f.name)
               and not f.name.startswith("~$")]
    require(len(matches) == 1, f"Expected one MOESM{number}_ESM file. Found {matches}")
    return matches[0]


def save(folder, name, header, data):
    with (folder / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def col(n):
    value = ""
    while n:
        n, rest = divmod(n - 1, 26)
        value = chr(65 + rest) + value
    return value


def roster_check(path):
    # This file is binary Excel, unlike the four numerical tables. Recognize
    # only the three compressed ASCII BIFF8 BOUNDSHEET names in this release.
    raw = path.read_bytes()
    require(raw.startswith(bytes.fromhex("d0cf11e0a1b11ae1")), "Expected OLE roster")
    for title in (b"Grantees", b"Collaborators", b"Index"):
        pattern = (b"\x85\x00" + bytes([8 + len(title), 0]) + b".{6}"
                   + bytes([len(title), 0]) + title)
        require(re.search(pattern, raw, re.S), "Roster sheet signature missing")


@dataclass(frozen=True)
class Cell:
    value: str
    runs: tuple = ()
    fmt: int = 0
    bold: bool = False
    formula: str = ""


def load_book(path):
    """Read the saved OOXML bytes, including rich text, styles and formula caches."""
    book = {}
    with ZipFile(path) as z:
        def xml(member):
            return ET.fromstring(z.read(member))

        wb = xml("xl/workbook.xml")
        if "MOESM72_" in path.name.upper():
            require(wb.find(X+"workbookPr").get("date1904", "0") in ("0", "false"),
                    "Expected the 1900 Excel calendar for S3")
        targets = {r.get("Id"): r.get("Target") for r in xml("xl/_rels/workbook.xml.rels")}
        styles = xml("xl/styles.xml")
        bold = [f.find(X+"b") is not None and f.find(X+"b").get("val", "1") not in ("0", "false")
                for f in styles.find(X+"fonts")]
        xfs = [(int(x.get("numFmtId", "0")), bold[int(x.get("fontId", "0"))])
               for x in styles.find(X+"cellXfs")]
        strings = []
        for item in xml("xl/sharedStrings.xml"):
            runs = []
            for run in item.findall(X+"r"):
                align = run.find(f"{X}rPr/{X}vertAlign")
                superscript = align is not None and align.get("val") == "superscript"
                runs.append((run.findtext(X+"t", ""), superscript))
            if not runs:
                runs = [(item.findtext(X+"t", ""), False)]
            strings.append(("".join(t for t, _ in runs), tuple(runs)))
        for sh in wb.find(X+"sheets"):
            rel = targets[sh.get(REL+"id")]
            tree = xml(rel[1:] if rel.startswith("/") else "xl/" + rel)
            cells = {}
            for c in tree.iter(X+"c"):
                ref, typ = c.get("r"), c.get("t", "n")
                require(typ in ("s", "str", "n"), f"Unexpected cell type at {ref}")
                raw = c.findtext(X+"v")
                formula = c.findtext(X+"f", "")
                if not raw:
                    require(not formula, f"Uncached formula at {ref}")
                    continue
                value, runs = strings[int(raw)] if typ == "s" else (raw, ())
                fmt, strong = xfs[int(c.get("s", "0"))]
                cells[ref] = Cell(value, runs, fmt, strong, formula)
            book[sh.get("name")] = cells
    return book


def t1_checks(s1, s3, out, notes):
    c = s1["2013-03-19"]
    number = lambda key: int(c[key].value) if key in c else 0
    rows = []
    for i, code in enumerate((*LINEAGES, "pooled"), start=5):
        for num, den, ratio in (("F", "B", "G"), ("H", "F", "I"), ("J", "H", "K")):
            if number(den+str(i)):
                expected = number(num+str(i)) / number(den+str(i))
                require(math.isclose(float(c[ratio+str(i)].value), expected, abs_tol=1e-14,
                                     rel_tol=1e-14), f"Unexpected S1 ratio {ratio}{i}")
            else:
                require(ratio+str(i) not in c, "Unexpected zero denominator")
        sheets = POOL if code == "pooled" else tuple(
            f"{direction}_genes.annotated.{code}.txt" for direction in ("amp", "del"))
        counts = []
        for name in sheets:
            cols = [v.value for ref, v in s3[name].items()
                    if re.fullmatch("[A-Z]+4", ref) and ref != "A4"]
            require(cols and len(cols) == len(set(cols)), f"Duplicate or absent bounds in {name}")
            require(all(re.fullmatch(r"chr[0-9X]+:\d+-\d+", x) for x in cols), name)
            counts.append(len(cols))
        a, d = number(f"D{i}"), number(f"E{i}")
        rows.append((code, f"D{i}:E{i}", a, d, *counts, counts[0]-a, counts[1]-d,
                     sum(counts)-a-d, *sheets))
    save(out, "peak_counts.csv", "lineage S1_range S1_amp S1_del S3_amp S3_del delta_amp "
         "delta_del delta_total S3_amp_sheet S3_del_sheet", rows)
    for k in "BCFHJ":
        require(sum(number(k+str(i)) for i in range(5, 16)) == number(k+"16"),
                f"S1 total does not reconcile in {k}")
    b, qc, covered, called, wgd = (number(k+"16") for k in "BCFHJ")
    totals = [sum(r[j] for r in rows[:-1]) for j in range(2, 6)]
    sizes = [r[4]+r[5] for r in rows[:-1]]
    high_coverage = [i for i in range(5, 16) if number(f"F{i}") > number(f"C{i}")]
    notes.extend([
        "S1   2013-03-19, rows 5–16",
        f"Considered {b}, QC pass {qc}, ABSOLUTE coverage {covered}, calls {called}, WGD {wgd}.",
        f"G = F/B, I = H/F and K = J/H wherever defined. K16 equals {wgd/called:.8%}.",
        f"Assuming all calls passed QC, the QC set has {qc-called} unclassified cases.",
        f"Extreme assignments give {wgd/qc:.4%} to {(wgd+qc-called)/qc:.4%} of QC passes.",
        *(f"ABSOLUTE coverage exceeds QC pass in {c[f'A{i}'].value}. "
          f"F{i} = {number(f'F{i}')}, C{i} = {number(f'C{i}')}."
          for i in high_coverage),
        f"Methods p. 8 reports 4,870 processed. Difference from F16 is {4870-covered},"
        f" versus {number('B11')} AML considered and {number('C11')} passed.",
        f"Lineage sums (amp, del) in S1 {totals[:2]}, in S3 {totals[2:]}. "
        f"{sum(v != 0 for r in rows[:-1] for v in r[6:8])} of 22 cells differ.",
        f"S3 total {sum(sizes)}, median {median(sizes)}, range {min(sizes)}–{max(sizes)}.",
        f"Pooled S1 {rows[-1][2:4]} and S3 {rows[-1][4:6]}, counted separately.", ""
    ])


def target_tags(cell):
    """Separate normal text names from ordered superscript tags, including L,K."""
    tags = {}
    for text, superscript in cell.runs:
        if superscript:
            tags[name] += re.sub(r"[\s,]", "", text)
        else:
            for part in text.split(","):
                if part.strip():
                    name = part.strip()
                    require(name not in tags, f"Repeated target {name}")
                    tags[name] = ""
    return tags


def as_genes(cells):
    result = defaultdict(dict)
    for ref, cell in cells.items():
        match = re.fullmatch(r"([A-Z]+)(\d+)", ref)
        c, r = match.groups()
        if c != "A" and int(r) >= 5:
            result[c][int(r)] = cell
    return result


def gene_checks(s3, out, notes):
    dates, duplicate, outliers = [], [], []
    for name, cells in s3.items():
        if not cells:
            continue
        for column, data in as_genes(cells).items():
            entries = defaultdict(list)
            for r, v in sorted(data.items()):
                ref = column + str(r)
                entries[v.value].append(ref)
                if v.fmt == 16:  # built-in Excel d-mmm
                    value = date(1899, 12, 30) + timedelta(days=int(v.value))
                    dates.append((name, ref, cells[column+"1"].value, v.value, value.isoformat()))
                else:
                    require(bool(v.runs), f"Unexpected numeric gene field {name}!{ref}")
            for value, refs in entries.items():
                if len(refs) > 1:
                    duplicate.append((name, value, " ".join(refs)))
        for ref, value in cells.items():
            if ref[0] == "A" and len(ref) == 2:
                continue
            if re.fullmatch("[A-Z]+[23]", ref) and Decimal(value.value) >= Decimal("0.25"):
                outliers.append(f"{name}!{ref} ({float(value.value):.6g})")
    save(out, "gene_dates.csv", "S3_sheet cell cytoband serial ISO_date", dates)
    notes.extend([
        "S3   Wide peaks in row 4, gene lists from row 5",
        f"Excel date cells {len(dates)} on {len(set(r[0] for r in dates))} worksheets. "
        f"Primary pooled sheets contain {sum(r[0] in POOL for r in dates)}.",
        "Exact repetitions within a single gene column",
        *(f"  {sheet}   {ref}   {name}" for sheet, name, ref in duplicate),
        "Row 2 q or row 3 residual q at least 0.25, listed without imposing a filter",
        *("  " + line for line in outliers), "",
    ])


@dataclass
class Peak:
    id: int
    row: int
    name: str
    s4_name: str
    band: str
    chrom: str
    genes: list
    n: int
    tags: dict
    mutated: set
    bold: dict
    q: Decimal
    resid: Decimal

    @property
    def direction(self):
        return "amp" if self.id <= 70 else "del"

    @property
    def rank(self):
        return self.id if self.id <= 70 else self.id - 70

    @property
    def column(self):
        return col(self.rank + 1)

    @property
    def known(self):
        return {g for g, tags in self.tags.items() if "K" in tags}

    @property
    def tags_all(self):
        return "".join(self.tags.values())

    @property
    def first(self):
        return next(iter(self.tags.values()), "")[:1]


def read_peaks(s2, s3, s4):
    c = s2["amp_peak_info_130818.txt"]
    ids = s4["Peak_IDs"]
    genes = {name: as_genes(s3[name]) for name in (*POOL, DUPLICATE)}
    peaks = {}
    for i in range(1, 141):
        row, rank = (i+5, i) if i <= 70 else (i+9, i-70)
        source_sheet = POOL[int(i > 70)]
        z = col(rank+1)
        src = s3[source_sheet]
        name = c[f"A{row}"].value
        location = src[z+"4"].value
        band = src[z+"1"].value
        q, resid = (Decimal(src[z+str(r)].value) for r in (2, 3))
        n = int(c[f"F{row}"].value)
        require(int(c[f"B{row}"].value) == rank and c[f"D{row}"].value == location,
                f"S2/S3 coordinate or rank mismatch for ID {i}")
        require(c[f"C{row}"].value.strip().removesuffix("T") == band, f"Band mismatch {i}")
        saved = Decimal(c[f"E{row}"].value)
        require(saved == resid or float(saved) == float(f"{resid:.3g}"),
                f"S2/S3 residual q mismatch for ID {i}")
        require(int(ids[f"A{i+1}"].value) == i and ids[f"C{i+1}"].value == band
                and Decimal(ids[f"D{i+1}"].value) == q, f"S3/S4 ID mismatch {i}")
        if i <= 70:
            require(s3[DUPLICATE][z+"4"].value == location, f"Second pooled interval {i}")
            def labels(sheet):
                return Counter(re.sub(r"-\{[^{}]*\}$", "", v.value)
                               for v in genes[sheet][z].values())
            require(labels(source_sheet) == labels(DUPLICATE), f"Second pooled list {i}")
        tags = target_tags(c.get(f"G{row}", Cell("")))
        mutated = {entry.split("=")[0].strip() for entry in
                   c.get(f"H{row}", Cell("")).value.split(",") if entry}
        column = genes[source_sheet][z]
        bold = {v.value: z+str(r) for r, v in column.items() if v.bold}
        members = [v.value for v in column.values() if not v.value.startswith("[")]
        require(n == len(members), f"Slot count mismatch at S2 F{row}")
        require(mutated <= set(members), f"H entry outside S3 list at S2 H{row}")
        require(all(g in members or "**" in flags for g, flags in tags.items()),
                f"Unmarked target outside S3 list at S2 G{row}")
        peaks[i] = Peak(i, row, name, ids[f"B{i+1}"].value, band, location.split(":")[0],
                        members, n, tags, mutated, bold, q, resid)
    return peaks


def target_checks(peaks, out, notes):
    rows = []
    for scope, subset in (("all_sizes", list(peaks.values())),
                          ("under_25", [p for p in peaks.values() if p.n < 25])):
        symbols = set().union(*(p.mutated for p in subset))
        for direction in ("amp", "del", "both"):
            grp = [p for p in subset if direction in (p.direction, "both")]
            rows.append((scope, direction, len(grp), sum(bool(p.known) for p in grp),
                         sum(p.first == "K" for p in grp), sum(bool(p.bold) for p in grp),
                         sum(bool(p.mutated) for p in grp), sum(len(p.mutated) for p in grp),
                         len(set().union(*(p.mutated for p in grp))),
                         sum(bool(p.mutated) and not p.known for p in grp),
                         sum(bool(p.known) and bool(p.mutated) for p in grp),
                         sum(len(p.known & p.mutated) for p in grp),
                         sum(len(p.known & symbols) for p in grp),
                         sum(len(p.mutated) == 2 for p in grp)))
    save(out, "target_counts.csv", "scope direction peaks any_K first_K S3_bold_peaks H_peaks "
         "H_entries H_distinct H_peaks_without_K K_peaks_with_H K_same_row_symbol "
         "K_in_either_direction_H_set H_peaks_with_two_entries", rows)
    notes.extend([
        "S2   amp_peak_info_130818.txt, rows 6–75 and 80–149",
        "All 140 bounds, ranks, bands and gene-slot counts agree with S3 after excluding "
        "[ZNF703]. S2 E matches S3 row 3 directly or to 3 significant figures.",
        "Both pooled amplification sheets have the same 70 intervals and the same gene "
        "labels with repetitions after stripping trailing annotation codes.",
        "Every S4 Peak_IDs rank, band and row-2 q matches S3. S2 vs S4 name changes",
        *(f"  ID {p.id}   {p.name} / {p.s4_name}" for p in peaks.values() if p.name != p.s4_name),
        "Small K peaks with H entries but without a corresponding K-target symbol",
        *(f"  G{p.row}   {','.join(sorted(p.known))}   H{p.row}   {','.join(sorted(p.mutated))}"
          for p in peaks.values() if p.n < 25 and p.known and p.mutated and not p.known & p.mutated),
        f"S3 bold gene cells {sum(len(p.bold) for p in peaks.values())}. "
        f"Peaks without a bold cell {sum(not p.bold for p in peaks.values())}.",
        "S3 bold genes differing from S2 K annotations",
        *(f"  {p.direction}   {p.bold[g]}   {g}   bold only"
          for p in peaks.values() for g in sorted(set(p.bold)-p.known)),
        *(f"  {p.direction}   G{p.row}   {g}   K only"
          for p in peaks.values() for g in sorted(p.known-set(p.bold))),
        "Exact symbol counts across the two pooled lists",
        *(f"  {g}   {sum(p.genes.count(g) for p in peaks.values())}" for g in ("PHF1", "PHF12")),
        "",
    ])


def fig2e(path, peaks, out, notes):
    import fitz

    extracted = []
    with fitz.open(path) as document:
        page = document[2]
        for b in page.get_text("dict")["blocks"]:
            for line in b.get("lines", []):
                left, top = line["bbox"][:2]
                x, y = left/page.rect.width, top/page.rect.height
                if not (0.635 < y < 0.875 and (0.51 < x < 0.55 or 0.91 < x < 0.92)):
                    continue
                text = "".join(t["text"] for t in line["spans"])
                match = re.fullmatch(r"([\w.-]+)\s*(?:\((\d+)\))?", text)
                require(match, f"Unexpected Supplementary Fig. 2e label {text}")
                label, count = match.groups()
                direction = "amp" if x > 0.9 else "del"
                extracted.append((direction, top, label, int(count) if count else None))
    require(Counter(x[0] for x in extracted) == {"amp": 25, "del": 25},
            "Expected two sets of 25 labels")
    rows = []
    for direction, top, label, count in sorted(extracted):
        group = [p for p in peaks.values() if p.direction == direction]
        hits = [p for p in group if label in (p.name, p.band) or label in p.genes]
        if len(hits) != 1:
            rows.append((direction, round(top, 2), label, count, "", "", "", "", "",
                         "no_unique_match", ""))
            continue
        p = hits[0]
        rank = 1 + sum(v.q < p.q for v in group)
        rrank = 1 + sum(v.resid < p.resid for v in group)
        status = "no_count" if count is None else ("same" if count == p.n else "different")
        rows.append((direction, round(top, 2), label, count, f"F{p.row}", p.n,
                     p.column, rank, rrank, status, int(min(rank, rrank) > 25)))
    save(out, "supp_fig2e.csv", "direction pdf_top_pt label figure_count S2_cell S2_gene_count "
         "S3_column q_rank residual_q_rank result outside_both_top25", rows)
    tally = Counter(r[9] for r in rows)
    notes.extend([
        "Supplementary Fig. 2e   MOESM69 pp. 3–4, compared to S2 and S3",
        f"Of {len(rows)} labels, {tally['same']} agree and {tally['different']} differ on count. "
        f"Missing counts {tally['no_count']}, unmatched labels {tally['no_unique_match']}.",
        f"Mapped labels below the top 25 on both q rankings {sum(r[10] == 1 for r in rows)}.",
        "",
    ])


def epigenetic_tail(sizes, eligible, threshold):
    # Exact distribution under independent draws from a common sampling pool.
    pmf = [1.]
    for n in sizes:
        miss = (1-eligible)**n
        new = [0.] * (len(pmf)+1)
        for j, value in enumerate(pmf):
            new[j] += value*miss
            new[j+1] += value*(1-miss)
        pmf = new
    return sum(pmf[threshold:])


def epigenetics(peaks, out, notes):
    group = [p for p in peaks.values() if p.direction == "amp" and not p.known and p.n < 25]
    k = sum("E" in p.tags_all for p in group)
    m = sum("M" in p.tags_all for p in group)
    rows = []
    for case, sizes in (("slots", [p.n for p in group]),
                        ("distinct_per_peak", [len(set(p.genes)) for p in group])):
        for eligible in (0.01, 0.02, 0.025, 0.03, 0.04, 0.05):
            rows.append((case, len(group), sum(sizes), k, eligible,
                         f"{epigenetic_tail(sizes, eligible, k):.12g}"))
    save(out, "epigenetic_sensitivity.csv", "unit peaks slots with_E assumed_fraction "
         "Pr_at_least_observed", rows)
    notes.extend([f"Small amplification peaks without K {len(group)}, with E {k}, with M {m}.",
                  "Epigenetic tail probabilities use hypothetical eligible fractions.", ""])


@dataclass(frozen=True)
class Pair:
    row: int
    p: Fraction
    q: Fraction
    a: int
    b: int

    @property
    def endpoints(self):
        return self.a, self.b

    @property
    def q_pass(self):
        return self.q < Fraction(1, 4)


def read_pairs(s4, peaks, out, notes):
    lists, counts, excluded = {}, [], []
    for sheet in PAIRS:
        block = s4[sheet]
        edges = []
        for r in sorted(int(k[1:]) for k in block if re.fullmatch("A[0-9]+", k)):
            if block[f"A{r}"].value in ("p", "p_value"):
                continue
            p, a, b, q, x, y = (block[c+str(r)].value for c in "ABCDEF")
            # Excel serialization can give a short decimal a 17-digit tail.
            # Require that normalization to six places changes only this tail.
            pv, qv = Fraction(p), Fraction(q)
            edge = Pair(r, round(pv, 6), round(qv, 6), int(a), int(b))
            require(max(abs(pv-edge.p), abs(qv-edge.q)) < Fraction(1, 10**15)
                    and (qv < Fraction(1, 4)) == edge.q_pass,
                    f"Unexpected p/q precision at {sheet}!A{r}")
            u, v = (peaks[i] for i in edge.endpoints)
            require(u.chrom != v.chrom, f"Intra-chromosome pair at {sheet}!B{r}")
            require((x, y) == (u.s4_name, v.s4_name), f"Lookup discrepancy {sheet}!E{r}")
            edges.append(edge)
            if not edge.q_pass or max(u.n, v.n) >= 25:
                excluded.append((sheet, r, a, b, f"{float(edge.q):.6f}", u.n, v.n, int(not edge.q_pass),
                                 int(max(u.n, v.n) >= 25)))
        require(len(edges) == len({tuple(sorted(e.endpoints)) for e in edges}), "Repeated pair")
        lists[sheet] = edges
        size = lambda e: max(peaks[i].n for i in e.endpoints) < 25
        counts.append((sheet, len(edges), sum(e.q_pass for e in edges), sum(map(size, edges)),
                       sum(e.q_pass and size(e) for e in edges),
                       sum(e.q == Fraction(1, 4) for e in edges),
                       sum(not e.q_pass and round(e.q, 2) == Fraction(1, 4) for e in edges),
                       sum(e.q < Fraction(1, 20) for e in edges),
                       sum(e.q < Fraction(1, 10) for e in edges)))
    save(out, "pair_counts.csv", "S4_sheet listed q_lt_025 both_under_25 both_rules "
         "q_eq_025 nonpassing_round_to_025 q_lt_005 q_lt_010", counts)
    save(out, "pair_exclusions.csv", "S4_sheet row ID1 ID2 q genes1 genes2 q_fails size_fails",
         excluded)
    notes.extend([
        "S4   Separate directional lists, interchromosomal, unique unordered pairs within each.",
        f"All {2*sum(len(e) for e in lists.values())} cached endpoint names agree with Peak_IDs.",
        "WGD lists, checked separately from the four pair lists",
    ])
    for name in ("Anticorrelates with WGD", "Correlates with WGD"):
        block = s4[name]
        categories = Counter()
        for r in sorted(int(k[1:]) for k in block if re.fullmatch("A[0-9]+", k)):
            value = block[f"A{r}"].value
            if value in ("Amplifications", "Deletions", "Mutations"):
                category = value
            elif block.get(f"B{r}", Cell("")).value.isdigit():
                if category != "Mutations":
                    peak = peaks[int(block[f"B{r}"].value)]
                    require(peak.s4_name == value, f"Bad WGD lookup at {name}!A{r}")
                categories[category] += 1
        notes.append(f"  {name}   {dict(categories)}")
    return lists


def bh_adjust(ps, m):
    q = Fraction(1)
    result = []
    for rank in reversed(range(1, len(ps)+1)):
        q = min(q, m*ps[rank-1]/rank)
        result.append(q)
    return result[::-1]


def bh_bounds(lists, out, notes, details):
    rows, witnesses = [], []
    for name, pairs in lists.items():
        ordered = sorted(pairs, key=lambda e: (e.p, e.q, e.row))
        require(all(a.q <= b.q for a, b in zip(ordered, ordered[1:])),
                f"Nonmonotone adjusted values in {name}")
        # Every displayed q is at most m*p_i/i. Even omitted earlier tests
        # can only make the true rank larger than the observed rank.
        lower, low = max(((e.q-EPS)*j/(e.p+EPS), j) for j, e in enumerate(ordered, 1))
        # The upper bound does assume complete leading ranks. A strict q
        # jump forces equality at the last rank before that jump.
        upper, high = min(((e.q+EPS)*j/(e.p-EPS), j)
                          for j, e in enumerate(ordered[:-1], 1) if ordered[j].q > e.q+2*EPS)
        # A witness, not a claim about the actual permutation counts. Extend
        # this ordered prefix with p=1 for all unlisted ranks in the family.
        high_level = "high_level" in name
        m, denominator = (1094, 8300) if high_level else (6052, 9600)
        require(lower <= m <= upper, "Witness m excluded by necessary bounds")
        ps = []
        for e in ordered:
            candidate = Fraction(round(e.p*denominator), denominator)
            if abs(candidate-e.p) > EPS:
                candidate = Fraction(1, 8200)
            ps.append(candidate)
        require(ps == sorted(ps), "Grid order reversed")
        computed = bh_adjust(ps, m)
        p_error = max(abs(p-e.p) for e, p in zip(ordered, ps))
        q_error = max(abs(q-e.q) for e, q in zip(ordered, computed))
        require(max(p_error, q_error) <= EPS, f"Grid could not reproduce {name}")
        # Some exact grid fractions lie at half-unit rounding boundaries.
        # Also verify an interior solution, independent of how these ties round.
        interior = [p+(e.p-p)/1_000_000 for e, p in zip(ordered, ps)]
        require(interior == sorted(interior) and
                all(abs(p-e.p) < EPS and abs(q-e.q) < EPS
                    for e, p, q in zip(ordered, interior, bh_adjust(interior, m))),
                f"Interior witness failed for {name}")
        fits_5000 = sum(abs(Fraction(round(e.p*5000), 5000)-e.p) <= EPS for e in ordered)
        rows.append((name, len(pairs), f"{float(lower):.10f}", f"{float(upper):.10f}",
                     math.ceil(lower), math.floor(upper), low, high, ordered[low-1].row,
                     ordered[high-1].row, fits_5000, m, denominator, ps.count(Fraction(1, 8200)),
                     f"{float(p_error):.10g}", f"{float(q_error):.10g}"))
        if details:
            witnesses.extend((name, e.row, j, m, p.numerator, p.denominator, q.numerator,
                              q.denominator, float(p-e.p), float(q-e.q))
                             for j, (e, p, q) in enumerate(zip(ordered, ps, computed), 1))
    save(out, "bh_bounds.csv", "S4_sheet entries m_lower m_upper first_integer last_integer "
         "binding_low_rank binding_high_rank binding_low_row binding_high_row p_on_5000_grid "
         "witness_m main_grid_denominator fallback_1_over_8200 max_p_error max_q_error", rows)
    if details:
        save(out, "bh_witness.csv", "S4_sheet row rank m p_num p_den q_num q_den delta_p delta_q",
             witnesses)
    notes.extend(["", "Conditional Benjamini–Hochberg check",
                  "Assume one family per list and ±0.0000005 rounding. "
                  "The upper bound also assumes complete leading ranks.",
                  f"A constructed witness fits {sum(r[1] for r in rows)} pairs of stored p and q "
                  "values. The implied family sizes depend on the assumptions.", ""])


def tail(N, K, n, observed, upper):
    """One-sided hypergeometric probability with a fixed group of size n."""
    hits = range(max(0, n+K-N), min(K, n)+1)
    return sum(math.comb(K, x)*math.comb(N-K, n-x) for x in hits
               if (x >= observed if upper else x <= observed)) / math.comb(N, n)


def graph(peaks, lists, out, notes):
    small = {i for i, p in peaks.items() if p.n < 25}
    extra = {i for edges in lists.values() for e in edges for i in e.endpoints} - small
    def inter(ids):
        return sum(peaks[a].chrom != peaks[b].chrom for a, b in combinations(ids, 2))

    notes.extend([
        "All-SCNA negative pairs, compared with Fig. 4f",
        f"Under-25 peaks {len(small)}, possible pairs {math.comb(len(small), 2)}, "
        f"interchromosomal {inter(small)}. Extra IDs {sorted(extra)}.",
        f"Including those IDs gives {inter(small | extra)} possible interchromosomal pairs.",
    ])
    modes = ("list_then_restrict_nodes", "both_small", "both_small_and_q")
    def degree(name, mode):
        return Counter(i for e in lists[name]
                       if (mode == modes[0] or set(e.endpoints) <= small)
                       and (mode != modes[2] or e.q_pass) for i in e.endpoints)

    all_degrees = [degree(ALL_NEG, mode) for mode in modes]
    high_degrees = [degree(HIGH_NEG, mode) for mode in modes]
    histograms = []
    results = []
    for mode, degrees in zip(modes, all_degrees):
        hist = Counter(degrees[i] for i in small)
        histograms.append(hist)
        isolated = {i for i in small if degrees[i] < 3}
        notes.append(f"  {mode}   {sum(k*v for k,v in hist.items())} endpoints, "
                     f"{len(isolated)} with degree below 3.")
        for rule in ("first", "any"):
            for flag in "LK":
                group = {i for i in small if flag in (
                    peaks[i].first if rule == "first" else peaks[i].tags_all)}
                overlap = len(group & isolated)
                p = tail(len(small), len(group), len(isolated), overlap, flag == "L")
                results.append((mode, rule, flag, len(small), len(group), len(isolated), overlap,
                                "upper" if flag == "L" else "lower", f"{p:.12g}"))
    save(out, "node_tails.csv", "degree_rule tag_rule tag N tagged isolated common tail p", results)
    save(out, "degree_histogram.csv", "degree " + " ".join(modes),
         ((d, *(h[d] for h in histograms)) for d in range(max(35, *(max(h) for h in histograms))+1)))
    save(out, "peak_checks.csv", "S4_ID S2_row S3_direction S3_column gene_slots unique_labels "
         "first_tag all_tags K_symbols bold_symbols H_symbol_count K_H_overlap "
         "all_degree all_degree_small all_degree_both high_degree high_degree_small "
         "high_degree_both",
         ((i, p.row, p.direction, p.column, p.n, len(set(p.genes)), p.first,
           "".join(sorted(set(p.tags_all))), "|".join(sorted(p.known)), "|".join(sorted(p.bold)),
           len(p.mutated), "|".join(sorted(p.known & p.mutated)),
           *(d[i] for d in (*all_degrees, *high_degrees))) for i, p in peaks.items()))
    notes.append(f"CDKN2A (ID 71) across these rules   "
                 f"all {[d[71] for d in all_degrees]}, high {[d[71] for d in high_degrees]}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", "--input", required=True, type=Path,
                        help="Folder containing the MOESM68–73 source files")
    parser.add_argument("--output-dir", "--out", default=Path("table_results"), type=Path)
    parser.add_argument("--details", action="store_true", help="Also write all 547 BH witness rows")
    parser.add_argument("--skip-figure", action="store_true",
                        help="Check only workbooks. Skip PyMuPDF and MOESM69")
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    roster_check(source(args.input_dir, 68))
    s1, s2, s3, s4 = (load_book(source(args.input_dir, n)) for n in range(70, 74))
    notes = ["Zack et al. 2013, supplementary table checks", "DOI 10.1038/ng.2760", "",
             "MOESM68 contains the three roster sheet names. No personal data extracted.", ""]
    t1_checks(s1, s3, out, notes)
    gene_checks(s3, out, notes)
    peaks = read_peaks(s2, s3, s4)
    target_checks(peaks, out, notes)
    epigenetics(peaks, out, notes)
    if not args.skip_figure:
        fig2e(source(args.input_dir, 69), peaks, out, notes)
    lists = read_pairs(s4, peaks, out, notes)
    bh_bounds(lists, out, notes, args.details)
    graph(peaks, lists, out, notes)
    with (out / "table_summary.txt").open("w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(notes) + "\n")
    print(f"Checks complete. See {out / 'table_summary.txt'}")


if __name__ == "__main__":
    main()
