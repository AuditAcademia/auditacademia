#!/usr/bin/env python3
"""Read-only checks on Zack et al. (2013), DOI 10.1038/ng.2760.

Usage: python audit_figures.py INPUT_DIR [--output DIR]
Requires Python 3.10+, PyMuPDF and openpyxl. See README.md for scope.
All page coordinates are PDF points from the upper left. Outputs are aggregates.
"""

import argparse
import csv
import io
import json
import re
from bisect import bisect
from collections import Counter, defaultdict
from contextlib import closing
from itertools import groupby, pairwise
from math import dist, sqrt
from pathlib import Path
from statistics import correlation, mean

import openpyxl
import pymupdf

# Supplementary Table 1, sheet 2013-03-19.
S1_ROWS = dict(BLCA=5, BRCA=6, CRC=7, GBM=8, HNSC=9, KIRC=10, LAML=11,
               LUAD=12, LUSC=13, OV=14, UCEC=15)
KINDS = ("amp", "del")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def supplement(root, number, ext):
    matches = list(root.glob(f"*41588_2013_BFng2760_MOESM{number}_ESM.{ext}"))
    check(len(matches) == 1, f"Expected one MOESM{number} file ending in .{ext}")
    return matches[0]


def workbook(root, number):
    # The publisher labels two OOXML files as .xls. Inspect as byte streams.
    path = supplement(root, number, "xls" if number <= 71 else "xlsx")
    return closing(openpyxl.load_workbook(io.BytesIO(path.read_bytes()),
                                         read_only=True, data_only=True))


def write_csv(out, filename, rows):
    with (out / filename).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def center(d):
    x0, y0, x1, y1 = d["rect"]
    return (x0 + x1) / 2, (y0 + y1) / 2


def circles(paths, lo, hi):
    return [d for d in paths if d.get("fill") and len(d["items"]) == 4
            and all(i[0] == "c" for i in d["items"])
            and lo < d["rect"].width < hi and lo < d["rect"].height < hi]


def words(page, xlo, xhi, ylo, yhi):
    return sorted((w[0], w[1], w[4]) for w in page.get_text("words")
                  if xlo < w[0] < xhi and ylo < w[1] < yhi)


def tick_scale(page, xlo, xhi, ylo, yhi):
    labels = {int(t): y for x, y, t in words(page, xlo, xhi, ylo, yhi) if t.isdigit()}
    scale = (labels[min(labels)] - labels[max(labels)]) / (max(labels) - min(labels))
    check(scale > 0, "Expected upright vertical axis")
    return scale


def figure1a(page, paths, s1, stable):
    # Legend swatches, in order from top to bottom: 2+, 1, near diploid.
    legend = sorted((d for d in circles(paths, 4, 4.5)
                     if 508 < center(d)[0] < 513 and 110 < center(d)[1] < 133),
                    key=lambda d: center(d)[1])
    palette = {sw["fill"]: k for k, sw in zip(("two_plus", "one", "near"), legend,
                                               strict=True)}
    dots = circles(paths, .50, .58)
    check(all(338 < center(d)[0] < 493 and 107 < center(d)[1] < 203
              and d["fill"] in palette for d in dots), "Unexpected ploidy symbol")

    dividers = sorted(r.x0 for r in (d["rect"] for d in paths)
                      if 346 < r.x0 < 493 and r.height > 90 and r.width < 1)
    names = [s for x, y, s in words(page, 342, 490, 206, 209)]
    printed = [int(s) for x, y, s in words(page, 342, 490, 226, 228)]
    check(len(names) == len(dividers) + 1 == len(printed), "Missing divider or label")
    check(set(names) == set(S1_ROWS) - {"LAML"}, "Unexpected disease labels")
    counts = defaultdict(Counter)
    for dot in dots:
        group = names[bisect(dividers, center(dot)[0])]
        counts[group][palette[dot["fill"]]] += 1

    # Purity symbols can touch class boundaries. Split each painted run where
    # the x position jumps. These are marginal counts, never sample pairings.
    purity = circles(paths, 1.19, 1.25)
    xs = [center(d)[0] for d in purity]
    cuts = [0] + [n for n, (a, b) in enumerate(pairwise(xs), 1) if abs(a - b) > 1] + [len(xs)]
    run_sizes = [b - a for a, b in pairwise(cuts)]
    check(len(run_sizes) == len(names), "Purity runs changed")
    # S1d labels carry the plotted positions. Compare to the WGD percentage scale.
    s1d_ticks = {int(l): y for x, y, l in words(s1, 549, 571, 1334, 1604) if l.isdigit()}
    scale = (s1d_ticks[10] - s1d_ticks[70]) / 60
    s1d = {l: round(10 + (s1d_ticks[10] - y) / scale)
           for x, y, l in words(s1, 571, 933, 1340, 1605) if l in names}
    rows = []
    for label, pct, pcount in zip(names, printed, run_sizes):
        c = counts[label]
        n = c.total()
        w = c["one"] + c["two_plus"]
        source = stable[S1_ROWS[label]]
        rows.append(dict(lineage=label,table1_row=S1_ROWS[label],purity=pcount,
                         near_diploid=c["near"],one_wgd=c["one"],two_plus_wgd=c["two_plus"],
                         any_wgd=w,ploidy=n,percent_any=round(100*w/n, 5),
                         figure1a_percent=pct,figureS1d_percent=s1d[label],
                         counts_match_table1=(n == source[7] and w == source[9]),
                         percentages_agree=(round(100*w/n) == pct == s1d[label]
                                            == round(100*source[10]))))
    total = sum(counts.values(), Counter())
    w = total["one"] + total["two_plus"]
    n = total.total()
    check("UCEC, uterine cervix" in page.get_text() and stable[15][0] == "Endometrial",
          "Reinspect UCEC mapping")
    result = dict(total_ploidy=n,total_purity=len(purity),categories=dict(total),
                  any_wgd=w,percent_any=100*w/n,percent_one=100*total["one"]/n,
                  percent_one_after_excluding_two_plus=100*total["one"]/(n-total["two_plus"]),
                  counted_wgd_per_100_qc=100*w/stable[16][2],
                  minimum_distance_to_ploidy_divider_pt=min(abs(center(d)[0] - x)
                                                           for d in dots for x in dividers),
                  lineage_matches=sum(r["counts_match_table1"] and r["percentages_agree"]
                                      and r["purity"] == r["ploidy"] for r in rows),
                  table1_total_matches=(n == stable[16][7] and w == stable[16][9]
                                        and abs(w/n - stable[16][10]) < 1e-9),
                  UCEC_caption="uterine cervix",UCEC_table1=stable[15][0])
    return result, rows


def timing_stacks(page, paths, is_amp, is_arm):
    xlo, xhi = (328, 406) if is_amp else (426, 505)
    ylo, yhi = (261, 312) if is_arm else (350, 399)
    label_y = 314 if is_arm else 400
    labels = [t for x, y, t in words(page, xlo - 3, xhi, label_y, label_y + 2)]
    scale = tick_scale(page, *( (314, 324) if is_amp else (410, 422) ),
                       *( (260, 310) if is_arm else (341, 398) ))
    rects = [d["rect"] for d in paths if d.get("fill") and 1.8 < d["rect"].width < 2.1
             and xlo < d["rect"].x0 < xhi and ylo < d["rect"].y0 < yhi]
    groups = [list(g) for _, g in groupby(sorted(rects, key=lambda r: r.x0),
                                          key=lambda r: round(r.x0))]
    check(len(groups) == 2*len(labels) == 20, "Unexpected stack count")
    stacks = {}
    for label, parts in zip(labels, groups[1::2]):  # right bar is the WGD group
        # Some rectangles have an exact underpaint of a different color.
        unique = {tuple(round(z, 2) for z in r): r for r in parts if r.height > 0}
        parts = sorted(unique.values(), key=lambda r: -r.y1)
        check(len(parts) in (2, 3) and all(abs(a.y0-b.y1) < .1 for a,b in pairwise(parts)),
              "Unexpected gap or overlapping segments")
        # Bottom to top: before, after, timing undetermined.
        stacks[label] = [r.height / scale for r in parts] + [0.]*(3-len(parts))
    return stacks


def weighted_r(a, b, weights):
    # Integer frequency weights, equivalent to repeating lineage-level pairs.
    def expanded(vals):
        return [z for z, w in zip(vals, weights, strict=True) for _ in range(w)]
    return correlation(expanded(a), expanded(b))


def timing(page, paths, supplement_page, stable):
    sp = supplement_page
    ds = sp.get_drawings()
    # S1c and S1d supply controls on the accompanying legends.
    purity = [d for d in circles(ds, .5, 4) if 117 < center(d)[0] < 416
              and 1315 < center(d)[1] < 1616 and d["fill"][2] > .5]
    s1d_ink = [d for d in ds if 570 < d["rect"].x0 < 920 and 1310 < d["rect"].y0 < 1610]
    red_lines = sum(d.get("color") is not None and d["color"][0] > .5
                    and d["color"][0] > d["color"][1] + .25 for d in s1d_ink)
    check(sp.search_for("WGD Rate (%)") and sp.search_for("SCNA Rate (Events/sample)"),
          "Unexpected S1d axis titles")
    # S1e: pair neighboring bars by x. Each pair has one blue and one red bar.
    bars = sorted((d for d in ds if d.get("fill") and 1090 < d["rect"].x0 < 1420
                   and 7 < d["rect"].width < 8 and abs(d["rect"].y1 - 1595.478) < .01),
                  key=lambda d: center(d)[0])
    labels = [t for x, y, t in words(sp, 1090, 1425, 1598, 1601)]
    check(len(bars) == 2*len(labels) == 20 and
          all((d["fill"][2] > d["fill"][0]) == (i%2 == 0) for i,d in enumerate(bars)),
          "Unexpected S1e bar pairs")
    deletion = [d["rect"].height for d in bars[::2]]
    amp = [d["rect"].height for d in bars[1::2]]
    r = correlation(amp, deletion)
    def ranks(v):
        check(len(set(v)) == len(v), "Ties require midranks")
        return [sorted(v).index(z) for z in v]

    omitted = [correlation(amp[:i]+amp[i+1:], deletion[:i]+deletion[i+1:])
               for i in range(len(labels))]
    # Conservative positive lower bound from centering and Cauchy-Schwarz.
    # Each measured bar HEIGHT may differ from the plotted height by 1 pt.
    a, b = [sqrt(sum((z-mean(v))**2 for z in v)) for v in (amp, deletion)]
    h = sqrt(len(amp))
    lower = (r*a*b - h*(a+b) - h*h) / ((a+h)*(b+h))
    weights = [[stable[S1_ROWS["CRC" if l == "COAD" else l]][col] for l in labels]
               for col in (7,9)]
    res = dict(S1c_purity_marks=len(purity),S1d_red_strokes=red_lines,
               S1e_pairs=len(labels),S1e_pearson=r,S1e_r_squared=r*r,
               S1e_spearman=correlation(ranks(amp),ranks(deletion)),
               S1e_unweighted_lower_bound_at_one_pt=lower,
               S1e_leave_one_out_range=[min(omitted),max(omitted)],
               S1e_call_weighted_r=weighted_r(amp, deletion, weights[0]),
               S1e_WGD_weighted_r=weighted_r(amp, deletion, weights[1]))
    # A sensitivity check, not a claim about the authors' statistical workflow.
    for scope, flags in (("focal", (False,)), ("arm_and_focal", (False, True))):
        counts = []
        for is_amp in (True, False):
            maps = [timing_stacks(page, paths, is_amp, flag) for flag in flags]
            counts.append([[sum(m[l][i] for m in maps) for i in range(3)] for l in labels])
        for k, denom in ((2, "timed"), (3, "all")):
            series = [[v[0]/sum(v[:k]) for v in group] for group in counts]
            res[f"figure1b_{scope}_before_over_{denom}_r"] = correlation(*series)
    return res


def heatmap(paths, xlo, xhi):
    cells = defaultdict(dict)
    for d in paths:
        r = d["rect"]
        if d.get("fill") and xlo < r.x0 < xhi and 72 < r.y0 < 193 and 4 < r.width < 5:
            check(len(d["items"]) == 1 and d["items"][0][0] == "re", "Nonrectangular cell")
            y, x = round(r.y0, 2), round(r.x0, 2)
            check(x not in cells[y], "Duplicate heatmap cell")
            cells[y][x] = d["fill"]
    check(len({tuple(sorted(row)) for row in cells.values()}) == 1, "Ragged heatmap")
    return [[cells[y][x] for x in sorted(cells[y])] for y in sorted(cells)]


def figure3a(page, stable, s2):
    paths = page.get_drawings()
    lineages = [v for x, y, v in words(page, 241, 291, 194, 203)]
    check(set(lineages) == set(S1_ROWS), "Unexpected heatmap labels")
    grid = heatmap(paths, 243, 295)
    pan = heatmap(paths, 297, 308)
    inset = heatmap(paths, 320, 373)
    pan_inset = heatmap(paths, 375, 386)
    ranks = [t for x, y, t in sorted(words(page, 236, 239, 72, 193), key=lambda w: w[1])]
    check(ranks == ["1", "70", "1", "70"], "Reinspect ranks")
    check(len(grid[0]) == len(lineages) and len(grid) == len(pan),
          "Unexpected row count in pan-cancer strip")
    check(all(len(r) == 2 and r[0] == r[1] for r in pan + pan_inset),
          "Paired pan-cancer rectangles have different colors")
    check(inset == grid[:10] + grid[70:80] and pan_inset == pan[:10] + pan[70:80],
          "Magnifications differ from source rows")
    # CDKN2A/CDKN2B represents a single deletion peak in the zoomed view.
    targets = [t.split("/")[0] for x, y, t in sorted(words(page, 385, 387, 71, 188),
                                                    key=lambda w: w[1])]
    check(targets == [r[0] for r in s2[:10] + s2[70:80]], "Unexpected inset labels")
    check(page.search_for("all 84 significant peak regions"), "Reinspect Fig. 3a caption")
    return dict(rows=len(grid),lineages=len(lineages),filled_cells=sum(map(len,grid)),
                pan_rows=len(pan),pan_paint_rectangles=sum(map(len,pan)),
                matched_enlargement_rows=len(inset),matched_inset_labels=len(targets),
                caption=84,table1_total=sum(stable[16][3:5]),table2_rows=len(s2)), lineages


def chromosome_map(page, names, s3):
    # Legend colors distinguish red amplification and blue deletion fills.
    paths = page.get_drawings()
    swatches = sorted([d for d in paths if d.get("fill") and 13 < d["rect"].width < 14
                       and 690 < d["rect"].x0 < 710 and 625 < d["rect"].y0 < 650],
                      key=lambda d: center(d)[1])
    colors = {d["fill"]: kind for d, kind in zip(swatches, KINDS, strict=True)}
    marks = [d for d in paths if d.get("fill") in colors and d["rect"].width < 3]
    # Separate the two chromosome bands. Top row runs from 1 through X,
    # bottom row from 22 to 13. The rightmost, wider marks anchor each strip.
    def bottom(d):
        r = d["rect"]
        return r.y0 > (450 if r.x0 > 388 else 500)

    chrom = [list(map(str, range(1,13))) + ["X"], list(map(str, range(22,12,-1)))]
    anchors = [sorted(set(round(center(d)[0], 1) for d in marks
                          if d["rect"].width > 2 and bottom(d) == band))
               for band in (False, True)]
    check(list(map(len, anchors)) == [13,10], "Missing chromosome guides")
    counts = Counter()
    for d in marks:
        x, y = center(d)
        band = bottom(d)
        wide = d["rect"].width > 2
        # The eleven lineage strips are ~2.44 pt apart, 5.5–29.9 pt left of
        # the pan-cancer column. Pick the anchor nearest the strip midpoint.
        anchor = min(anchors[band], key=lambda u: abs(x + (0 if wide else 17) - u))
        chromosome = chrom[band][anchors[band].index(anchor)]
        if wide:
            group = "All_cancer"
        else:
            z = (x-anchor+29.9)/2.44
            check(abs(z-round(z)) < .1 and 0 <= round(z) < len(names), "Off-grid mark")
            group = names[round(z)]
        counts[group,colors[d["fill"]],chromosome] += 1

    rows = []
    totals = Counter()
    for group in names + ["All_cancer"]:
        for kind in KINDS:
            suffix = group if group == "All_cancer" else f"annotated.{group}.txt"
            sheet = s3[f"{kind}_genes.{suffix}"]
            data = list(sheet.iter_rows(max_row=4, values_only=True))
            check(data[3][0] == "wide peak boundaries", "Expected wide peak boundaries")
            intervals = defaultdict(list)
            for band, bounds in zip(data[0][1:], data[3][1:]):
                if band is None and bounds is None:
                    continue
                m = re.fullmatch(r"chr([0-9]+|X):(\d+)-(\d+)", bounds)
                check(m and str(band).startswith(m[1]), "Inconsistent chromosome")
                intervals[m[1]].append((int(m[2]), int(m[3])))
            for c in chrom[0] + chrom[1]:
                ordered = sorted(intervals[c])
                observed = counts[group,kind,c]
                total_key = "pan" if group == "All_cancer" else "lineage"
                totals[f"{total_key}_{kind}_rectangles"] += observed
                totals[f"{total_key}_{kind}_table_columns"] += len(ordered)
                if len(ordered) == observed:
                    continue
                gaps = [b[0]-a[1]-1 for a,b in pairwise(ordered)]
                rows.append(dict(lineage=group,event=kind,chromosome=c,
                                 table3_peaks=len(ordered),map_rectangles=observed,
                                 smallest_gap_bp=max(0,min(gaps)) if gaps else None))
    totals["differing_groups"] = len(rows)
    totals["overlapping_in_differing_groups"] = sum(r["smallest_gap_bp"] == 0 for r in rows)
    totals["largest_minimum_gap_bp_in_differing_groups"] = max(
        r["smallest_gap_bp"] for r in rows if r["smallest_gap_bp"] is not None)
    return dict(totals), rows


def read_networks(s2, s4):
    peaks = {r[0]: r for r in list(s4["Peak_IDs"].values)[1:]}
    sizes = {}
    for i, row in enumerate(s2, 1):
        check(row[1] == (i-1) % 70 + 1 and row[2].strip().removesuffix("T") == peaks[i][2],
              f"Peak rank or cytoband changed at ID {i}")
        sizes[i] = row[5]
    networks = []
    for title in ("Anti_correlations_all_SCNAs", "Anti_correlations_high_level"):
        pairs = {}
        for _, u, v, q, *_ in list(s4[title].values)[1:]:
            edge = tuple(sorted((u,v)))
            check(u != v and edge not in pairs and u in sizes and v in sizes,
                  "Duplicate, self-loop or unknown node")
            pairs[edge] = q
        networks.append(pairs)
    return peaks, {k for k,v in sizes.items() if v < 25}, *networks


def components(edges):
    adj = defaultdict(set)
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    left = set(adj)
    groups = []
    while left:
        pending = {min(left)}
        seen = set()
        while pending:
            u = pending.pop()
            seen.add(u)
            pending.update(adj[u] - seen)
        left -= seen
        groups.append(seen)
    return sorted(groups, key=len, reverse=True)


def degrees(edges):
    return Counter(node for edge in edges for node in edge)


def induced(edges, vertices):
    return {e for e in edges if set(e) <= vertices}


def figure4d(page, paths, peaks, small, high):
    nodes = [center(d) for d in circles(paths, 6.3, 6.5)
             if 405 < center(d)[0] < 550 and 60 < center(d)[1] < 186]
    labels = [(w[4],((w[0]+w[2])/2,(w[1]+w[3])/2)) for w in page.get_text("words")
              if 390 < w[0] < 550 and 60 < w[1] < 185]
    index = {p[1]: i for i,p in peaks.items()}
    # Two peak names are displayed by cytoband in this diagram. ID 10 is
    # already separately identified as WHSC1L1, leaving ID 29 for 8p11.23.
    index.update({"8p11.23":29, "8q23.3":65})
    check(peaks[29][2] == peaks[10][2] == "8p11.23" and peaks[65][2] == "8q23.3",
          "Cytoband labels changed")
    ids = {}
    for pt in nodes:
        label, pos = min(labels, key=lambda pair: dist(pt,pair[1]))
        check(dist(pt,pos) < 8, "Ambiguous node label")
        ids[pt] = index[label]
    check(len(set(ids.values())) == len(nodes) and 10 in ids.values(), "Repeated node ID")

    def endpoint(pt):
        d, node = min((dist(pt, n), n) for n in nodes)
        check(3.30 < d < 3.36, "Edge does not end on a node rim")
        return ids[node]

    lines = [i for d in paths if 405 < d["rect"].x0 < 550 and 60 < d["rect"].y0 < 186
             for i in d["items"] if i[0] == "l"]
    drawn = {tuple(sorted((endpoint(tuple(a)),endpoint(tuple(b))))) for _, a,b in lines}
    check(len(drawn) == len(lines) and set(degrees(drawn)) == set(ids.values()),
          "Repeated or unassigned displayed edge")
    check(drawn <= set(high), "Unmatched figure edge")
    # This boundary is selected after viewing the figure. It is a description
    # of a matching subset and cannot establish how the subset was chosen.
    cutoff = max(high[e] for e in drawn)
    prefix = {e for e,q in high.items() if q <= cutoff}
    groups = components(prefix)
    check(list(high.values()) == sorted(high.values()), "Table sort order changed")
    small_graph = induced(high, small)
    cdk = index["CDKN2A"]
    return dict(nodes=len(nodes),edges=len(drawn),all_nodes_below_25_genes=set(ids.values())<=small,
                all_edges_found_in_table4=drawn<=set(high),max_displayed_q=cutoff,
                next_table_q=min(q for q in high.values() if q>cutoff),
                prefix_edges=len(prefix),prefix_components_nodes_edges=[
                    [len(g),len(induced(prefix,g))] for g in groups],
                exact_largest_component_match=drawn == induced(prefix, groups[0]),
                full_table_edges=len(high),full_table_nodes=len(degrees(high)),
                full_table_components=len(components(high)),small_only_edges=len(small_graph),
                CDKN2A_degree_display=degrees(drawn)[cdk],
                CDKN2A_degree_full=degrees(high)[cdk],
                CDKN2A_degree_small_only=degrees(small_graph)[cdk])


def figure4e(paths):
    # Count every histogram bar once including zero-height paths. Y-axis
    # endpoints correspond to 0 and 500. X calibration is explicitly conditional.
    axes = [d["rect"] for d in paths if 294 < d["rect"].x0 < 295
            and 87 < d["rect"].height < 88 and 110 < d["rect"].width < 112]
    axis = max(axes, key=lambda r:r.x0)
    bars = sorted([d["rect"] for d in paths if d.get("fill") and .65 < d["rect"].width < .71
                   and abs(d["rect"].y1-axis.y1) < .01 and 300 < d["rect"].x0 < 390],
                  key=lambda r:r.x0)
    check(all(abs(a.x1-b.x0) < .01 for a,b in pairwise(bars)), "Missing histogram interval")
    h = [r.height*500/axis.height for r in bars]
    n = [round(v) for v in h]
    error = max(abs(v-count) for v,count in zip(h,n))
    check(error < .25, "Histogram heights ambiguous")
    arrow, = [d["rect"] for d in paths if 395 < d["rect"].x0 < 396 and
              d["rect"].width == 0 and 24 < d["rect"].height < 25]
    scale = (arrow.x0-axis.x0)/100
    low, high = [round((z-axis.x0)/scale) for z in (bars[0].x0,bars[-1].x1)]
    # For integer overlaps, test a grid of equal right-closed bins with
    # their first left endpoint included. The span is from the drawing.
    bins = {max(0, ((i-low)*len(bars)-1)//(high-low)):i for i in range(low,high+1)}
    check(all(c == 0 or i in bins for i,c in enumerate(n)), "Grid does not fit occupied bars")
    width = (high-low)/len(n)
    left = low + width*sum(k*c for k,c in enumerate(n))/sum(n)
    return dict(bins=len(n),nonempty=sum(c>0 for c in n),rounded_total=sum(n),
                max_count_rounding_error=error,conditional_overlap_range=[low,high],
                conditional_left_endpoint_mean=left,conditional_midpoint_mean=left+width/2,
                conditional_integer_mean=sum(n[k]*v for k,v in bins.items())/sum(n))


def figure4f(page, paths, small, all_pairs):
    swatch, = [d for d in circles(paths, 2.1, 2.3)
               if 485 < center(d)[0] < 489 and 205 < center(d)[1] < 208]
    dots = sorted((center(d) for d in circles(paths, 1.8, 1.9)
                   if d["fill"] == swatch["fill"] and 433 < center(d)[0] < 550
                   and 193 < center(d)[1] < 294))
    check(all(3.05 < b[0]-a[0] < 3.15 for a,b in pairwise(dots)), "Connectivity grid gap")
    # Assign the leftmost red circle to degree 0. Use the bottom row of
    # repeated red circles as zero nodes and the 0–30 tick spacing for scale.
    scale = tick_scale(page, 423, 431, 192, 286)
    baseline = max(y for x,y in dots)
    raw = [(baseline-y)/scale for x,y in dots]
    ycounts = [round(v) for v in raw]
    err = max(abs(v-n) for v,n in zip(raw,ycounts))
    check(err < .05, "Node-count grid mismatch")

    def histogram(edges):
        deg = degrees(edges)
        counts = Counter(deg[i] for i in small)
        check(max(counts) < len(ycounts), "Degree beyond grid")
        return counts

    full = histogram(all_pairs)
    strict = {e for e,q in all_pairs.items() if q < .25}
    filtered = histogram(strict)
    closed = induced(all_pairs,small)
    closed_counts = histogram(closed)
    rows = [dict(degree=k,red_count=v,table4_all=full[k],
                 table4_q_below_025=filtered[k],table4_only_small_partners=closed_counts[k])
            for k,v in enumerate(ycounts)]
    selected = Counter(len(small.intersection(e)) for e in all_pairs)
    result = dict(red_mark_count=len(rows),displayed_nodes=sum(ycounts),
                  degree_sum=sum(i*v for i,v in enumerate(ycounts)),below_three=sum(ycounts[:3]),
                  two_small_endpoints=selected[2],one_small_endpoint=selected[1],
                  neither_endpoint_small=selected[0],full_table_edges=len(all_pairs),
                  full_table_bins_matching=sum(v == full[k] for k,v in enumerate(ycounts)),
                  q_below_025_edges=len(strict),q_below_025_below_three=sum(filtered[k] for k in range(3)),
                  small_partners_only_below_three=sum(closed_counts[k] for k in range(3)),
                  max_count_rounding_error=err)
    return result, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path, help="Location of main PDF and supplements")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "results")
    args = parser.parse_args()
    root, out = args.input_dir, args.output
    with workbook(root, 70) as book:
        check(book.active.title == "2013-03-19", "Unexpected Table 1 sheet")
        stable = dict(enumerate(book.active.values, 1))
    with workbook(root, 71) as book:
        s2 = [r for r in book.active.values if isinstance(r[1], int)]
    with workbook(root, 73) as book:
        peaks, small, all_pairs, high = read_networks(s2, book)

    result = {}
    with pymupdf.open(root/"pan-cancer.pdf") as main_pdf, \
            pymupdf.open(supplement(root, 69, "pdf")) as supp:
        check(len(main_pdf) == 10 and len(supp) == 8, "Expected publisher pagination")
        page = main_pdf[1]
        paths = page.get_drawings()
        result["figure1a"], lineage_rows = figure1a(page, paths, supp[0], stable)
        result["timing_and_supplementary_figure1"] = timing(page, paths, supp[0], stable)
        result["figure3a"], names = figure3a(main_pdf[3], stable, s2)
        with workbook(root, 72) as book:
            result["supplementary_figure3"], map_rows = chromosome_map(supp[4], names, book)
        page = main_pdf[4]
        paths = page.get_drawings()
        result["figure4d"] = figure4d(page, paths, peaks, small, high)
        result["figure4e"] = figure4e(paths)
        result["figure4f"], degree_rows = figure4f(page, paths, small, all_pairs)

    out.mkdir(parents=True, exist_ok=True)
    write_csv(out, "figure1a_lineages.csv", lineage_rows)
    write_csv(out, "figure4f_degrees.csv", degree_rows)
    write_csv(out, "figureS3_differences.csv", map_rows)
    (out / "figure_summary.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Figure audit complete. Aggregate results in {out}")


if __name__ == "__main__":
    main()
