#!/usr/bin/env python3
"""Read the original Scott et al. PDFs and three XLS files. Write derived checks only.

Python 3.10+. Input adapters require xlrd, pypdf and Pillow. Analysis uses stdlib.
See methods.md for data provenance, units, assumptions and limitations.
"""
import argparse
import csv
import hashlib
import json
import re
import statistics as st
from pathlib import Path

# Labels in printed order, independently read from Figure 2C. HOXA1 is censored.
BAR_ORDER = ("GFP ACP5 ANLN ASF1B NCAPH DEPDC1 FSCN1 HMGB1 HOXA1 HSF1 ITGB3BP "
             "NDC80 MCM7 MTHFD2 RNF2 SPAG5 UBE2C UCHL5 VSIG4").split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


# Source adapters. No workbook execution, network access or PDF rasterization.
def read_workbooks(paths):
    import xlrd

    sheets = [xlrd.open_workbook(str(p)).sheet_by_index(0) for p in paths]
    require([s.name.strip() for s in sheets] == ["Table S2", "Table S3", "Table S4"],
            "Expected mmc2, mmc3, mmc4 in order")
    s2, s3, s4 = sheets

    def indexed(sheet, start, end, column=1):
        result = {}
        for i in range(start - 1, end):
            code = sheet.cell_value(i, 0)
            name = sheet.cell_value(i, column)
            require(isinstance(code, float) and code.is_integer() and code not in result
                    and isinstance(name, str) and name.strip(), f"Invalid row {sheet.name} {i+1}")
            result[int(code)] = (name.strip(), i+1)
        return result

    down, up = indexed(s2, 6, 70), indexed(s2, 78, 372)
    screen, hits = indexed(s3, 7, 205), indexed(s3, 7, 51, 2)
    require(not any(s3.col_values(2, 51)), "Additional hits beyond S3 C51")
    # The only two B/C disagreements were checked independently (see methods).
    disagreements = {k: (screen[k][0], v[0]) for k, v in hits.items() if v != screen[k]}
    require(disagreements == {55220: ("KLHDC8A", "FLJ10748"), 10403: ("NDCC80", "NDC80")},
            "Re-check S3 hit column alignment")
    secondary, annotations = {}, {}
    for i in range(2, s4.nrows):
        if s4.cell_value(i, 0):
            m = re.fullmatch(r"Gene ID:\s*(\d+)", s4.cell_value(i, 1).strip())
            require(m and int(m[1]) not in secondary, f"Invalid S4 block {i+1}")
            code = int(m[1])
            secondary[code] = (s4.cell_value(i, 0).strip(), i+1)
        elif s4.cell_value(i, 1) == "GOTERM_BP_FAT":
            terms = {t.strip().lower() for t in s4.cell_value(i, 2).split(",")}
            annotations[code] = (i+1, terms)
    require(annotations.keys() == secondary.keys(), "Review S4 annotations")
    return down, up, screen, hits, secondary, annotations


def read_pdfs(article, supplement):
    from pypdf import PdfReader

    paper, sup = PdfReader(article), PdfReader(supplement)
    text = paper.pages[4].extract_text(extraction_mode="layout")
    fig2 = next(i.image for i in paper.pages[3].images if i.image.size == (897, 1111))
    fig_s2 = next(i.image for i in sup.pages[2].images if i.name == "Im7.jpg")
    return text, fig2.convert("RGB"), fig_s2.convert("L")


def parse_table(text):
    """Read Table 1 directly. Preserve ns, inequalities and TNTC."""
    row = re.compile(r"^(\w+) (\d+) .+? (TNTC|\d+\.\dX) (ns|\d+\.\dX)(.*)$")
    p = r"(ns|p [=<] 0\.\d+)"
    tail = re.compile(rf"^ {p} {p} (Yes|No) (Yes|nt)$")
    result = {}
    for line in text.splitlines():
        match = row.fullmatch(" ".join(line.split()))
        if not match:
            continue
        name, ident, first, second, rest = match.groups()
        clinic = tail.fullmatch(rest)
        if clinic:
            transform, progress, passed, vivo = clinic.groups()
        else:
            require(rest == ("" if second == "ns" else " No antibody nf"), name)
            transform = progress = passed = vivo = None
        require(int(ident) not in result, "Duplicate Table 1 ID")
        result[int(ident)] = dict(name=name, first=None if first == "TNTC" else float(first[:-1]),
                                  second=None if second == "ns" else float(second[:-1]),
                                  transform=transform, progress=progress, passed=passed, vivo=vivo)
    require(len(result) == 18, "Expected 18 Table 1 rows on article PDF page 5")
    return result


def starts(flags):
    return [i for i, v in enumerate(flags) if v and (i == 0 or not flags[i-1])]


def figure2c(image):
    """Check heights against the two end ticks, in original image pixels."""
    require(image.size == (897, 1111), "Unexpected Figure 2")
    px = image.load()

    def blue(x, y):
        r, g, b = px[x, y]
        return b - r > 55 and b - g > 18

    ticks = [y for y in range(710, 1030)
             if sum(max(px[x, y]) < 180 for x in range(70, 77)) >= 5]
    low = st.mean(y for y in ticks if y > 1010)
    high = st.mean(y for y in ticks if y < 740)
    locations = starts([blue(x, 1010) for x in range(579)])
    require(len(locations) == len(BAR_ORDER), "Review Figure 2C labels")
    heights = {}
    for gene, x in zip(BAR_ORDER, locations):
        if gene == "HOXA1":
            continue
        y = next(y for y in range(700, 1019) if sum(blue(i, y) for i in range(x+2, x+13)) >= 7)
        heights[gene] = (low - y) * 10 / (low - high)
    return heights, {"zero_y": low, "ten_y": high, "control_fold": round(heights["GFP"], 3)}


def figure_s2b(image):
    require(image.size == (862, 142), "Unexpected Figure S2B lower image")
    px = image.load()
    counts, after = [], []
    for y in (84, 90, 100):
        for threshold in (90, 130, 170):
            marks = [74+i for i in starts([px[x, y] < threshold for x in range(74, 862)])]
            counts.append(len(marks))
            for x in (524, 527, 530):  # 2 SD arrow and plus/minus one position
                after.append(sum(mark > x for mark in marks))
    return {"bar_count_range": [min(counts), max(counts)],
            "bars_right_of_arrow_range": [min(after), max(after)]}


def concordance(table, rank_tntc_high):
    """Compare only within the 18 selected genes. No assumed value for WM115 ns."""
    positive, other = [], []
    for r in table.values():
        value = r["first"]
        if value is None:
            if not rank_tntc_high:
                continue
            value = float("inf")
        (positive if r["second"] is not None else other).append(value)
    scores = [int(x > y) + 0.5 * int(x == y) for x in positive for y in other]
    return {"ordered_pairs_ties_half": sum(scores), "pairs": len(scores),
            "positive_median": st.median(positive), "ns_median": st.median(other)}


def holm(values):
    result = {}
    largest = 0.0
    for i, (label, value) in enumerate(sorted(values.items(), key=lambda item: item[1])):
        largest = max(largest, (len(values)-i)*value)
        result[label] = min(1, round(largest, 6))
    return result


def clinical(table):
    """Sensitivity calculations only. ns occupies a slot but is never a discovery."""
    def reported(s):
        return 1.0 if s == "ns" else float(s.split()[-1])

    tested = {r["name"]: r for r in table.values() if r["passed"] is not None}
    a = {k: reported(r["transform"]) for k, r in tested.items()}
    b = {k: reported(r["progress"]) for k, r in tested.items()}
    any_hit = {k for k in tested if min(a[k], b[k]) < .05}
    both = sorted(k for k in tested if max(a[k], b[k]) < .05)
    require(any_hit == {k for k in tested if tested[k]["passed"] == "Yes"}, "Table 1 pass flags")
    # Allow one of two nevi contrasts in the transformation cell. To claim BOTH
    # outcomes for a marker, both component tests must be significant.
    conjunction = {k: max(min(1, 2*a[k]), b[k]) for k in tested}
    joint = {k+" transformation": v for k, v in a.items()}
    joint.update({k+" progression": v for k, v in b.items()})
    return {
        "tested": len(tested), "nominal_either": len(any_hit), "nominal_both": both,
        "progression_holm_7_for_reported_positives":
            {k: v for k, v in holm(b).items() if b[k] < .05},
        "holm_14_retained_at_05": [k for k, v in holm(joint).items() if v <= .05],
        "bonferroni_21_retained_displayed_cells": [k for k, v in joint.items() if v*21 <= .05],
        "both_endpoints_holm_7_for_nominal_dual_hits": {k: holm(conjunction)[k] for k in both},
        "in_vivo_yes": sum(r["vivo"] == "Yes" for r in table.values())
    }

def audit(books, table, fig2, fig_s2):
    down, up, screen, hits, secondary, annotations = books
    require(not down.keys() & up.keys(), "Duplicate S2 IDs")
    require(secondary.keys() == table.keys() <= hits.keys() <= up.keys(), "Review nested IDs")
    require(all(up[k][0] == r["name"] for k, r in table.items()), "Table 1 symbols")
    require(set(BAR_ORDER[1:]) == {r["name"] for r in table.values()}, "Figure 2 labels")
    # One documented retired ID. Other spelling disagreements are counted, not recoded.
    require(screen[219928][0] == up[116535][0] == "MRGPRF", "Review MRGPRF")
    ids = {116535 if k == 219928 else k for k in screen}
    exact = up.keys() & screen.keys()
    labels = lambda data: {s for s, _ in data.values()}
    linkage = {
        "s2_down": len(down), "s2_up": len(up), "s3_screened": len(screen),
        "s3_primary": len(hits), "s4_secondary": len(secondary),
        "s2_up_s3_exact_ids": len(exact), "s2_up_s3_exact_symbols": len(labels(up) & labels(screen)),
        "exact_ids_different_symbols": sum(up[k][0] != screen[k][0] for k in exact),
        "s2_up_s3_allow_retired_id": len(up.keys() & ids),
        "s3_hit_s4_overlap_ids": len(hits.keys() & secondary.keys()),
        "s3_hit_s4_overlap_symbols": len(labels(hits) & labels(secondary)),
        "s4_table1_overlap_ids": len(secondary.keys() & table.keys())
    }
    heights, calibration = figure2c(fig2)
    rows, gaps = [], {}
    for key, r in table.items():
        name = r["name"]
        if r["first"] is not None:
            gaps[name] = heights[name] - r["first"]
        rows.append(dict(marker=name, s2_row=up[key][1], s3_row=hits[key][1], s4_row=secondary[key][1],
                         fig2c_minus_table1_fold=round(gaps[name], 3) if name in gaps else "TNTC",
                         wm115_class="ns" if r["second"] is None else
                         "boundary" if r["second"] == 2 else "above_2",
                         tissue_class="/".join(label for label in ["transform", "progress"]
                                               if r[label] not in ("ns", None)) or
                         ("neither" if r["passed"] else "unassessed")))
    ordered = sorted(gaps, key=lambda name: abs(gaps[name]), reverse=True)
    worst = ordered[0]
    fig_check = dict(calibration, n_numeric=len(gaps), largest_gap_marker=worst,
                     largest_gap_table_fold=table[next(k for k, r in table.items()
                                                       if r["name"] == worst)]["first"],
                     largest_gap_figure_fold=round(heights[worst], 3),
                     max_abs_gap_other_fold=round(abs(gaps[ordered[1]]), 3))
    second = [r["second"] for r in table.values() if r["second"] is not None]
    substituted = {k: dict(r, first=heights[worst]) if r["name"] == worst else r
                   for k, r in table.items()}
    terms = ["cell cycle", "immune response", "inflammatory response",
             "response to cytokine stimulus", "response to bacterium",
             "response to lipopolysaccharide"]
    selected_annotations = {
        term: {table[k]["name"]: "C"+str(idx) for k, (idx, labels) in annotations.items()
               if term in labels} for term in terms}
    tissue = clinical(table)
    missed = len(second) - tissue["tested"]
    outcome = {
        "wm115_ge2_printed": sum(v >= 2 for v in second),
        "wm115_gt2_printed": sum(v > 2 for v in second),
        "wm115_ns": len(table) - len(second), "wm115_missing_antibody": missed,
        "possible_tissue_positive_count_among_wm115":
            [tissue["nominal_either"], tissue["nominal_either"] + missed],
        "hmelscore_wm115_order_omit_tntc": concordance(table, False),
        "hmelscore_wm115_order_tntc_highest": concordance(table, True),
        "substitute_largest_gap_omit_tntc": concordance(substituted, False),
        "substitute_largest_gap_tntc_highest": concordance(substituted, True)
    }
    return ({"linkage": linkage, "figure_2c": fig_check, "figure_s2b": figure_s2b(fig_s2),
             "secondary_screen": outcome, "tissue": tissue,
             "selected_s4_annotation_matches": selected_annotations}, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("article", type=Path)
    parser.add_argument("supplement", type=Path)
    parser.add_argument("xls", nargs=3, type=Path, help="mmc2.xls mmc3.xls mmc4.xls")
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    text, fig2, fig_s2 = read_pdfs(args.article, args.supplement)
    result, rows = audit(read_workbooks(args.xls), parse_table(text), fig2, fig_s2)
    result["sha256"] = {name: hashlib.sha256(path.read_bytes()).hexdigest()
                        for name, path in zip(("paper", "supplement", "S2", "S3", "S4"),
                                              (args.article, args.supplement, *args.xls))}
    args.out.mkdir(exist_ok=True, parents=True)
    with (args.out / "table_checks.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (args.out / "table_audit.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
    print("Wrote table_audit.json and table_checks.csv")


if __name__ == "__main__":
    main()
