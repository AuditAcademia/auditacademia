"""Audit Bailey et al., Cell 2018, from local public data. No network, writes or execution of archive contents.

Run with Python 3.10+ as in README.md. Data folders are passed explicitly.
"""
import argparse
import sys
sys.dont_write_bytecode=True
import csv
import gzip
import hashlib
import json
import math
import re
import statistics as st
import tarfile
import warnings
from collections import Counter, defaultdict
from pathlib import Path
import fitz
import openpyxl
from scipy.stats import pearsonr


def inputs(root, journal):
    p = root
    j = journal
    papers = {"main": p / "article.pdf", "erratum": p / "erratum.pdf"}
    for i in range(1, 8):
        papers["S" + str(i)] = p / f"NIHMS948705-supplement-{i}.pdf"
    docs = {k: fitz.open(v) for k, v in papers.items()}
    assert all(len(v) == 1 for k, v in docs.items() if k.startswith("S"))
    assert len(docs["main"]) == 34 and len(docs["erratum"]) == 3
    fn = p / "NIHMS948705-supplement-8.xlsx"
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unknown extension is not supported.*")
        wb = openpyxl.load_workbook(fn, data_only=True, read_only=True)
        sheets = [list(wb[f"Table S{i}"].values) for i in range(1, 8)]
        wb.close()
    hashes = {k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in {**papers, "workbook": fn}.items()}
    return j, docs, sheets, hashes


def verify_gdc(j, skip_mc3):
    # Use the published MD5 values to verify file identity, not for security.
    selected = {"mc3.v0.2.8.PUBLIC.maf.gz", "merged_sample_quality_annotations.tsv"}
    verified = []
    for manifest in ["gdc-manifest.tsv", "gdc-general-open.tsv"]:
        if manifest.startswith("gdc-general") and skip_mc3:
            continue
        with (j / manifest).open(encoding="utf-8-sig") as f:
            for rec in csv.DictReader(f, delimiter="\t"):
                name = rec["filename"]
                if manifest.startswith("gdc-general") and name not in selected:
                    continue
                assert name == Path(name).name
                path = j / name
                # Only required data files are read. Additional mutation tools are in the archive.
                if not path.exists() and name not in selected:
                    continue
                h = hashlib.md5()
                with path.open("rb") as g:
                    for chunk in iter(lambda: g.read(2**20), b""):
                        h.update(chunk)
                assert h.hexdigest() == rec["md5"] and path.stat().st_size == int(rec["size"]), name
                verified.append(name)
    return sorted(verified)


def genes(rows):
    return {r[0] for r in rows}


def size(rows):
    return {"associations": len(rows), "genes": len(genes(rows)),
            "genes_flagged_novel": len({r[0] for r in rows if r[9] == 1})}


def summarize_s1(allrows, official, s2, s3, s7):
    rescued = [r for r in allrows if r[4] == "rescued"]
    high = [r for r in official if r[7] >= 1.5]
    low = [r for r in official if r[7] < 1.5]
    adjusted = [r for r in official if r[8] >= 1.5]
    assert len({r[2] for r in allrows}) == len(allrows) and not genes(official) & genes(rescued)
    assert all(r[11] not in (None, 0, "#N/A") for r in low)
    assert all(isinstance(r[8], (float, int)) and r[8] <= r[7] for r in official)
    assert Counter(r[:2] for r in official) == Counter(r[:2] for r in s2)
    tissues = defaultdict(set)
    for g, t, *_ in official:
        tissues[g].add(t)
    pathway = {}
    for typ in sorted({r[2] for r in s2}):
        pairs = [(g, c) for g, c, label in s2 if typ == label]
        areas = {c for g, c in pairs} - {"PANCAN"}
        pathway[typ] = {"genes": len(genes(pairs)), "tissue_labels": len(areas), "COADREAD_combined": "COADREAD" in areas}
    fractions, each, pooled, unweighted_by_study, included = [], [], [0, 0], [], []
    for study, ref, a, b, new, pa, pb, *_ in s3:
        gains = []
        for old, printed in [(a, pa), (b, pb)]:
            baseline = int(str(old).rstrip("*"))
            improvement = 100 * (new / baseline - 1)
            each.append(improvement)
            if "*" in str(old):
                continue
            assert round(improvement) == printed
            gains.append(improvement)
            fractions.append(improvement)
            pooled[0] += new
            pooled[1] += baseline
        included.append([study, len(gains)])
        unweighted_by_study.append(st.mean(gains))
    train = [{r[j] for r in s7 if r[j]} for j in (0, 2)]
    assert not train[0] & train[1]
    return {
        "S1_all": size(allrows), "official": size(official), "manual": size(rescued),
        "manual_scores": sorted(Counter(r[7] for r in rescued).items()),
        "manual_network_notes": sum(bool(re.search("oncoimpact|drivernet", r[10], re.I)) for r in rescued),
        "manual_contexts": Counter(r[1] for r in rescued),
        "H_below_1.5_official": size(low),
        "low_rows_with_other_context_at_1.5_or_more": sum(r[0] in genes(high) for r in low),
        "low_only_genes": sorted(genes(official) - genes(high)),
        "H_at_least": {str(v): size([r for r in official if r[7] >= v]) for v in (1.5, 2, 2.5, 3, 4.5)},
        "I_at_least_1.5": size(adjusted), "I_genes_dropped_from_H_at_1.5": sorted(genes(high) - genes(adjusted)),
        "official_by_label": Counter(r[1] for r in official),
        "official_one_tissue_multiple_tissue_pan_only": [
            sum(len(a - {"PANCAN"}) == 1 for a in tissues.values()),
            sum(len(a - {"PANCAN"}) > 1 for a in tissues.values()),
            sum(a == {"PANCAN"} for a in tissues.values())],
        "examples_gene_label_novel": [[r[0], r[1], r[9]] for r in official if r[0] in {"KIF1A", "GNA13", "RRAS2"}],
        "S2_pathways": pathway,
        "S3_relative_overlap_gain_pct": {
            "eligible_comparisons_by_study": included, "unstarred_average": st.mean(fractions),
            "one_vote_per_study": st.mean(unweighted_by_study), "ratio_of_sums": 100 * (pooled[0] / pooled[1] - 1),
            "all_comparisons": st.mean(each), "unstarred_without_largest": (sum(fractions)-max(fractions))/(len(fractions)-1)},
        "S7_training_classes": {"positive": len(train[0]), "negative": len(train[1]),
                                "positive_in_S1": len(train[0] & genes(allrows)), "negative_in_S1": sorted(train[1] & genes(allrows))}
    }


def weights_from_s2(page):
    # The original vector map shows 8 tool rows by 34 columns. Labels are kept separate from the inset.
    w = page.get_text("words")
    cols = sorted((x, name) for x, y, _, _, name, *_ in w if 255 < y < 257 and x < 365)
    rows = sorted((y, name) for x, y, _, _, name, *_ in w if 188 < y < 246 and x < 90)
    def nearest(axis, v):
        return min(axis, key=lambda z: abs(z[0]-v))[1]
    weights = {}
    for obj in page.get_drawings():
        r = obj["rect"]
        if obj["type"] == "f" and 7.7 < r.height < 7.9 and 90 < r.x0 < 355 and 189 < r.y0 < 246:
            weights[nearest(cols, r.x0), nearest(rows, r.y0)] = .5 if obj["fill"][0] > .86 else 1
    assert len(rows) == 8 and len(cols) == 34 and len(weights) == 272
    return weights


def vote_bounds(rows, weights):
    halves = Counter(t for (t, _), value in weights.items() if value == .5)
    possible = {}
    for r in rows:
        # Figure S2 shows the same number of half votes for COAD and READ.
        ts = ["COAD", "READ"] if r[1] == "COADREAD" else [r[1]]
        options = {h + f for c in ts for h in range(halves[c] + 1) for f in range(9-halves[c])
                   if h + 2*f == 2*r[7]}
        assert options
        possible[r[2]] = options
    return {
        "S2A_half_weight_cells": sum(halves.values()),
        "votes_at_least": {str(k): {name: size([r for r in rows if func(possible[r[2]]) >= k])
                                    for name, func in (("required", min), ("possible", max))} for k in range(1, 9)},
        "eight_vote_rows": [r[2] for r in rows if 8 in possible[r[2]]],
    }


TOOLS = {
    "2020plus": ("20/20+", .05), "ActiveDriver": ("ActiveDriver", .0001),
    "CompositeDriver": ("CompositeDriver", .05), "MuSiC": ("MuSiC", None),
    "MutSig2CV": ("MutSig2CV", .1), "OncodriveCLUST": ("OncodriveCLUST", .05),
    "OncodriveFML": ("OncodriveFML", .25), "e-Driver": ("e-Driver", .05)
}


def raw_calls(folder):
    calls, strict_active = {}, defaultdict(set)
    totals = Counter()
    for tag, (tool, limit) in TOOLS.items():
        # Read tabular data in memory only. Skip hidden metadata, README and non-data members.
        with tarfile.open(folder / (tag + ".tar.gz"), mode="r|gz", bufsize=2**20) as tf:
            for member in tf:
                name = Path(member.name)
                if not member.isfile() or name.name.startswith(".") or name.stem.lower() == "readme":
                    continue
                assert name.suffix.lower() in {".txt", ".tsv"}
                fp = tf.extractfile(member)
                assert next(fp).rstrip().split(b"\t")[:6] == [b"gene", b"transcript", b"protein_change", b"score", b"pvalue", b"qvalue"]
                code = "PANCAN" if name.stem == "pancancer" else name.stem
                hits = set()
                for line in fp:
                    totals[tool] += 1
                    rec = line.rstrip().split(b"\t")
                    if len(rec) < 6:
                        continue
                    if tool == "MuSiC":
                        ok = rec[-1] == b"FILTER=PASS"
                    else:
                        if not rec[5]:
                            continue
                        q = float(rec[5])
                        ok = q < limit if tool == "e-Driver" else q <= limit
                        if tool == "ActiveDriver" and q <= 1e-5:
                            strict_active[code].add(rec[0].decode())
                    if ok:
                        hits.add(rec[0].decode())
                calls[tool, code] = hits
    return calls, strict_active, totals


def compare_calls(folder, rows, weights):
    calls, strict_active, totals = raw_calls(folder)
    missing = sorted((t, c) for c, t in weights if (t, c) not in calls)
    tools = [t for t, cutoff in TOOLS.values()]
    def scenario(no_pool=False, strict=False):
        def tally(gene, tissue):
            support = {}
            for tool in tools:
                if no_pool and tool == "MuSiC" and tissue == "PANCAN":
                    continue
                in_set = strict_active[tissue] if strict and tool == "ActiveDriver" else calls.get((tool, tissue), set())
                if gene in in_set:
                    support[tool] = weights[tissue, tool]
            return support
        agreements, all8, differ, n = Counter(), [], [], []
        for r in rows:
            gene, label, key = r[:3]
            codes = ("COAD", "READ") if label == "COADREAD" else (label,)
            result = max((tally(gene, c) for c in codes), key=lambda d: sum(d.values()))
            score = sum(result.values())
            agreements[str(score - r[7])] += 1
            if len(result) == 8:
                all8.append(key)
            if score != r[7]:
                differ.append(key)
            n.append((r, len(result)))
        summary = {
            "exact_official_rows": agreements["0.0"] + agreements["0"],
            "score_deltas": agreements,
            "all_eight_keys": all8,
            "at_least_five_votes": size([r for r, count in n if count >= 5]),
            "at_least_two_votes": size([r for r, count in n if count >= 2]),
        }
        if len(differ) < 30:
            summary["exceptions"] = differ
        return summary
    return {
        "rows_read": totals, "unavailable_tissue_outputs": missing,
        "MuSiC_PANCAN_FILTER_PASS": len(calls["MuSiC", "PANCAN"]),
        "printed_q_and_archived_filter": scenario(),
        "exclude_pooled_MuSiC": scenario(True),
        "also_tighten_ActiveDriver_to_1e-5": scenario(True, True)
    }


def mutation_rows(gdc, allrows, official, s4):
    genes299, genes258 = genes(allrows), genes(official)
    considered = set()
    keep = {}
    kb = Counter()
    population = 0
    with (gdc / "Mutation.CTAT.3D.Scores.txt").open(encoding="utf-8") as f:
        header = next(f).rstrip("\n").split("\t")
        assert [header[i] for i in (8, 16, 17, 33, 56, 57, 58, 59, 60)] == [
            "eigen score (cancer)", "recurrence", "OncoKB", "eigen score (functional)",
            "New_Linear (functional) flag", "New_Linear (cancer-focused) flag", "New_nmethods",
            "New_3D mutational hotspot flag", "downstream considered gene"]
        for line in f:
            population += 1
            v = line.rstrip("\n").split("\t")
            assert len(v) == 61
            gene = v[0]
            new = (int(v[56]), int(v[57]), int(v[59]))
            kb[v[17] or "blank", gene in genes258 and sum(new) >= 2] += 1
            if v[60] == "yes":
                considered.add(gene)
            if gene not in genes299 and v[60] != "yes":
                continue
            key = tuple(v[:3])
            assert key not in keep
            literal = (int(bool(v[33]) and float(v[33]) >= 1.2),
                       int(bool(v[8]) and float(v[8]) >= 2.4), int(int(v[58]) >= 2))
            keep[key] = (int(v[16]), new, tuple(map(int, v[36:39])), int(v[58]), v[60] == "yes",
                         literal, float(v[33]) if v[33] else None, float(v[8]) if v[8] else None)
    def hits(keys, index=1, cutoff=2):
        return {k for k in keys if sum(keep[k][index]) >= cutoff}
    def counts(keys):
        return {"unique": len(keys), "gene_and_protein_change": len({(x[0], x[2]) for x in keys}),
                "recurrences": sum(keep[k][0] for k in keys), "genes": len(genes(keys))}
    def linear_boundary(yes, i):
        return {"max_unflagged_score": max(keep[k][i+6] for k in yes if keep[k][i+6] is not None and not keep[k][1][i]),
                "min_flagged_score": min(keep[k][i+6] for k in yes if keep[k][1][i] and keep[k][i+6] is not None)}
    yes = {k for k in keep if keep[k][4]}
    new, old, literal = hits(yes), hits(yes, 2), hits(yes, 5)
    s1 = {k for k in keep if k[0] in genes299}
    s1_official = {k for k in s1 if k[0] in genes258}
    triples = hits(yes, 1, 3)
    table = set(s4)
    assert len(table) == len(s4)
    assert all(keep[k][1][2] == int(keep[k][3] >= 2) for k in yes)
    def masks(keys):
        return Counter("".join(str(z) for z in keep[k][1]) for k in keys)
    def labels(keys):
        return sorted(k[0] + " " + k[2] for k in keys)
    totals = {name: sum(keep[k][1][ix] for k in yes) for ix, name in enumerate(["functional", "cancer", "structure"])}
    positives = {"Oncogenic", "Likely Oncogenic"}
    tp, fn, tn, fp = [sum(v for (key, call), v in kb.items() if (key in positives) == status and call == prediction)
                      for status, prediction in [(True, True), (True, False), (False, False), (False, True)]]
    variant_sets = {"new": new, "old": old, "literal": literal, "triple": triples,
                    "S1": hits(s1), "official": hits(s1_official)}
    for col, label in [(7,"S1_H"),(8,"S1_I")]:
        eligible = genes(r for r in official if r[col] >= 1.5)
        variant_sets[label] = {k for k in hits(s1) if k[0] in eligible}
    variant_counts = {name: {k:keep[k][0] for k in keys} for name,keys in variant_sets.items()}
    return variant_counts, {
        "score_table_rows": population, "yes_rows": len(yes), "yes_genes": len(considered),
        "yes_missing_from_S1": sorted(considered - genes299), "S1_not_in_yes": sorted(genes299 - considered),
        "new_flags_by_F_C_S": masks(yes), "new_approach_totals": totals,
        "new_two_or_more": counts(new), "old_two_or_more": counts(old),
        "old_only": labels(old-new), "new_only": labels(new-old),
        "using_S1_299": counts(hits(s1)), "using_S1_official_258": counts(hits(s1_official)),
        "outside_S1": counts(new - hits(s1)), "outside_counts_by_gene": Counter(k[0] for k in new-hits(s1)),
        "outside_flag_combinations": masks(new-hits(s1)), "S1_only_candidates": counts(hits(s1)-new),
        "S4_all_three": counts(triples), "S4_symmetric_diff": len(table ^ triples),
        "S4_structural_vote_counts": Counter(keep[k][3] for k in triples),
        "structure_flagged_genes": len(genes(k for k in yes if keep[k][1][2])),
        "printed_thresholds_on_yes": counts(literal), "lost_to_printed_thresholds": len(new-literal),
        "gained_at_printed_thresholds": len(literal-new),
        "functional_flag_boundary": linear_boundary(yes, 0), "cancer_flag_boundary": linear_boundary(yes, 1),
        "S5E_annotated_or_blank": {name: {"predicted": kb[name, True], "other": kb[name, False]} for name in sorted({a for a,b in kb})},
        "S5E_official_2plus": {"tp": tp, "fn": fn, "tn": tn, "fp": fp, "sensitivity": tp/(tp+fn),
                                 "specificity": tn/(tn+fp), "blank_in_negative_reference": kb["blank", True]+kb["blank", False]}
    }


def plot_summaries(docs, official, s5, s6):
    labels = docs["S1"][0].get_text()
    starting = {k:int(v) for k,v in re.findall(r"([A-Z]+) \(n=(\d+)\)", labels)}
    exclusions = [int(x) for x in re.findall(r"\d+", labels.split("Fraction of samples filtered")[-1].split("Samples filtered")[0])]
    removed = Counter(c for _,c,k in s6 if k != "RNA degradation")
    assert len(starting) == len(exclusions) == 33
    assert Counter(dict(zip(starting.keys(), exclusions))) == removed
    s4labels = {k:int(v) for k,v in re.findall(r"([A-Z]+)\s*\(n=(\d+)\)", docs["S4"][0].get_text())}
    assert s4labels == Counter(r[1] for r in official)
    assert {(r[0],r[1]) for r in s5} == {(a[:12], c) for a,c,w in s6 if w=="hypermutated sample"}
    assert len({r[0] for r in s5}) == len(s5)
    assert len({r[0] for r in s6}) == len(s6)
    assert all(r[2] > {"LUAD":1047, "SKCM":2122, "UCEC":2545}.get(r[1], 1000) for r in s5)
    report = {
        "S1B_start": sum(starting.values()), "S1B_removed": sum(exclusions),
        "S1B_minus_S6_tissue_check": 33, "S6_reasons": Counter(k for _,c,k in s6),
        "S4B_all_label_totals_match": len(s4labels),
        "S5_hypermutators": len(s5), "S5_MSI_at_least_4": sum(v[3] >= 4 for v in s5),
        "S5_MSI_exactly_4": sum(v[3] == 4 for v in s5),
        "S3B_caption_values_match": all(s in docs["S3"][0].get_text() for s in ("0.66", "4.1e-05")),
        "S5E_caption_values_match": all(s in docs["S5"][0].get_text() for s in ("sensitivity=0.729", "specificity=0.997")),
        "S6_log2_RSEM_labels": docs["S6"][0].get_text().count("log2(RSEM+1)"),
        "STAR_RPPA_label": "RPPA expression" in docs["main"][21].get_text()
    }
    return starting, report


def printed_class_counts(main):
    # Order in Data Preparation, journal page e2.
    order = ["Missense_Mutation", "Silent", "3'UTR", "Nonsense_Mutation", "Intron", "Frame_Shift_Del", "5'UTR",
             "Splice_Site", "RNA", "Frame_Shift_Ins", "3'Flank", "5'Flank", "In_Frame_Del", "Translation_Start_Site",
             "Nonstop_Mutation", "In_Frame_Ins"]
    excerpt = main[17].get_text().split("samples having a total of")[1].split("in-frame insertions")[0]
    numbers = [int(v.replace(",", "")) for v in re.findall(r"\b(?:\d{1,3}(?:,\d{3})+|\d{3})\b", excerpt)]
    assert len(numbers) == len(order) and "1,457,702" in main[2].get_text()
    return dict(zip(order, numbers))


def validation(main, mutations):
    text = main[7].get_text()
    predicted = [int(v.replace(",", "")) for v in re.findall(r"([\d,]+)\nPredicted mutations", text)]
    scores = [(int(v),int(n)) for v,n in re.findall(r"\((\d+)/(\d+)\)", text)]
    assert predicted == [mutations["new_approach_totals"][a] for a in ("functional","cancer","structure")]
    assert len(scores) == 3
    result = {}
    names = ["functional", "cancer", "structure", "all_three"]
    p9 = " ".join(main[8].get_text().split())
    assert "39 of the 46 tested" in p9 and p9.count("E418K") == 2
    assert "KIF1A in head and neck" in " ".join(main[5].get_text().split())
    for method, total, (positive, n) in zip(names, predicted+[mutations["S4_all_three"]["unique"]], scores+[(39,46)]):
        result[method] = {"predicted":total,"tested":n,"positive":positive,
                          "positive_per_tested":positive/n,"tested_per_predicted":n/total}
    return result


def signature_intersections(page):
    # Counts are printed left to right. The active dots are vector circles 3.776 pt wide.
    # The first two membership rows label all hypermutators and those called high by MSIsensor.
    values = list(map(int, page.get_text().split("0\n50\n100\n150\nIntersection Size")[0].split()))
    points = set()
    for obj in page.get_drawings():
        r = obj["rect"]
        if obj["fill"] and 3.7 < r.width < 3.8 and 170 < r.x0 < 329 and 230 < r.y0 < 285:
            points.add((round((r.x0+r.x1)/2, 1), round((r.y0+r.y1)/2, 1)))
    xs = sorted({x for x,y in points})
    ys = sorted({y for x,y in points}, reverse=True)
    assert len(xs) == len(values) == 17 and len(ys) == 11
    assert all((x,ys[0]) in points and sum((x,y) in points for y in ys[2:]) == 1 for x in xs)
    sizes = [sum(v for x,v in zip(xs, values) if (x,y) in points) for y in ys]
    return {"bars": values, "all_displayed": sizes[0], "MSIsensor_displayed": sizes[1],
            "five_primary_signatures": sum(sizes[2:7]), "MSI_or_POLE_signature": sizes[2]+sizes[4]}


def actionability(page):
    area = {}
    words, drawing = page.get_text("words"), page.get_drawings()
    sizes = [(t,int(n)) for t,n in re.findall(r"([A-Z]+) \(n=(\d+)\)", page.get_text())]
    for k, name in enumerate(["PHIAL", "DEPO"]):
        pairs = sizes[33*k:33*(k+1)]
        printed = sorted((x,int(v[:-1])) for x,y,b,c,v,*_ in words
                         if (280 < y < 402 if k else 126 < y < 230) and re.fullmatch(r"\d+%",v))
        ticks = {v:y for x,y,b,c,v,*_ in words if v.endswith(".0%") and (y>260 if k else y<260)}
        # Use the 25-100 interval for B because the zero label sits below the axis.
        height = (ticks["25.0%"]-ticks["100.0%"])*4/3 if k else ticks["0.0%"]-ticks["100.0%"]
        groups = defaultdict(list)
        for obj in drawing:
            r = obj["rect"]
            if abs(r.width-(10.6 if k else 10)) < .1 and obj["fill"] and (280 < r.y0 < 400 if k else r.y1<228):
                groups[round(r.x0,1)].append(r)
        assert len(groups) == len(pairs) == len(printed) == 33
        counts, residuals, panel_values, segment_totals = [], [], [], Counter()
        sample_n = sum(n for t,n in pairs)
        inferred = {}
        for (t,n), (tx,label), (x,rects) in zip(pairs, printed, sorted(groups.items())):
            assert abs(tx-x) < 5
            components = [n*r.height/height for r in sorted(rects,key=lambda z: -z.y1)]
            # Independent digitizations by component and total height of the stack.
            total_height = max(r.y1 for r in rects)-min(r.y0 for r in rects)
            estimated = n*total_height/height
            count = sum(round(z) for z in components)
            residuals.extend(abs(z-round(z)) for z in components)
            assert count == round(estimated) and abs(count-estimated) < .1
            if not k:
                assert len(components) == 3
                for col, v in zip(["both", "SNV_indel_only", "CNV_only"], components):
                    segment_totals[col] += round(v)
            assert (round(100*count/n) if k else 100*count//n) == label
            counts.append(count)
            panel_values.append(100*count/n)
            inferred[t] = [n,label,count]
        labels = [v for x,v in printed]
        area[name] = {
            "N": sample_n, "printed_unweighted_mean_pct": st.mean(labels), "printed_SD_pct": st.stdev(labels),
            "printed_sample_weighted_pct": sum(n*y for (t,n), y in zip(pairs,labels))/sample_n,
            "reconstructed_cases": sum(counts), "reconstructed_sample_pct": 100*sum(counts)/sample_n,
            "mean_type_pct": st.mean(panel_values), "SD_type_pct": st.stdev(panel_values),
            "rectangles": len(residuals), "max_absolute_residual_in_cases": max(residuals),
            "type_to_N_labelPct_cases": inferred
        }
        if not k:
            area[name]["component_counts"] = segment_totals
            area[name]["possible_sample_counts_using_only_truncated_labels"] = [
                sum((n*y + 99)//100 for (t,n),y in zip(pairs,labels)),
                sum((n*(y+1) - 1)//100 for (t,n),y in zip(pairs,labels))]
    return area


# Manually transcribed from the image on p. 2 of the erratum, which has no embedded row-label text.
CORRECTED_ROWS = """
PIK3CA:H1047R PIK3CA:E545K PIK3CA:E542K NRAS:Q61R NRAS:Q61L NRAS:Q61K NRAS:Q61H NRAS:G13R NRAS:G13D NRAS:G12D NRAS:G12C
MAP2K1:P124S MAP2K1:P124L KRAS:Q61R KRAS:Q61L KRAS:Q61K KRAS:Q61H KRAS:G13D KRAS:G13C KRAS:G12V KRAS:G12S KRAS:G12R KRAS:G12D KRAS:G12C KRAS:G12A KRAS:A146V KRAS:A146T
KIT:V559A KIT:N822K KIT:L576P KIT:K642E KIT:D816V IDH2:R172K IDH2:R140Q IDH1:R132H GNAQ:Q209P GNA11:Q209L
FGFR2:S252W FGFR2:N550K FGFR2:K660N ERBB2:V777L ERBB2:L755S ERBB2:D769Y ERBB2:D769H
EGFR:T790M EGFR:T263P EGFR:S768I EGFR:R108K EGFR:L861Q EGFR:L858R EGFR:G719A EGFR:G598V EGFR:A289V CTNNB1:S37C CTNNB1:D32V BRAF:V600M BRAF:V600G BRAF:V600E BRAF:G469A BRAF:G466V
""".split()
CORRECTED_TISSUES = """
ACC BLCA BRCA CESC CHOL COAD ESCA GBM HNSC KICH KIRC KIRP LAML LGG LIHC LUAD
LUSC MESO OV PAAD PCPG PRAD READ SARC SKCM STAD TGCT THCA THYM UCEC UCS UVM
""".split()


def correction(docs):
    note = docs["erratum"]
    text = " ".join(note[0].get_text().split())
    assert "S6A" in text and "S7A" in text and "COAD and READ" in text
    assert "(corrected)" in note[1].get_text() and "(original)" in note[2].get_text()
    orig = docs["S7"][0].get_text()
    rows = {s for s in orig.splitlines() if ":" in s}
    tissues = set(orig.split("PIK3R2:N561D")[-1].split("Cancer types")[0].split())
    assert rows == {s for s in docs["main"][33].get_text().splitlines() if s in rows}
    new = set(CORRECTED_ROWS)
    return {"original_rows": len(rows), "corrected_rows": len(new), "added": sorted(new-rows),
            "removed": sorted(rows-new), "original_tissues": len(tissues), "corrected_tissues": len(CORRECTED_TISSUES),
            "dropped_labels": sorted(tissues-set(CORRECTED_TISSUES))}


def mc3(folder, start, s5, s6, official, printed, depo, vote_sets):
    # Only aggregates are emitted. No individual identifiers appear in output.
    tissue = defaultdict(set)
    with (folder / "merged_sample_quality_annotations.tsv").open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["cancer type"] in start:
                tissue[r["patient_barcode"]].add(r["cancer type"])
    # NCI tissue source site codes for the six unresolved samples.
    fallback = {"17":"LUAD", "AA":"COAD", "AB":"LAML", "AG":"READ"}
    samples, unmatched, wga = {}, set(), set()
    all_counts, by_class, accepted, flags = Counter(), Counter(), Counter(), Counter()
    ex1 = {a for a,t,z in s6 if z in ("mutation call filter", "pathology review")}
    hyper = {a for a,t,z in s6 if z=="hypermutated sample"}
    exclude = ex1 | hyper
    coding = {b"Missense_Mutation", b"Nonsense_Mutation", b"Splice_Site", b"Frame_Shift_Del",
              b"Frame_Shift_Ins", b"In_Frame_Ins", b"In_Frame_Del", b"Nonstop_Mutation", b"Translation_Start_Site"}
    consensus = genes(official)
    context_genes = {r[:2] for r in official}
    seen, mut_counts, non_silent = defaultdict(set), Counter(), Counter()
    key_to_set, observed, variant_barcodes = defaultdict(set), Counter(), defaultdict(set)
    for label, counts in vote_sets.items():
        for k in counts:
            key_to_set[k].add(label)
    with gzip.open(folder / "mc3.v0.2.8.PUBLIC.maf.gz", "rb") as f:
        header = next(f).rstrip().split(b"\t")
        ix, iy, iz = [header.index(k) for k in (b"Variant_Classification", b"Tumor_Sample_Barcode", b"FILTER")]
        g,tx,aa = [header.index(k) for k in (b"Hugo_Symbol", b"Transcript_ID", b"HGVSp_Short")]
        for line in f:
            fields = line.split(b"\t", iz+1)
            barcode = fields[iy].decode()
            if barcode not in samples:
                known = tissue[barcode[:12]]
                assert len(known) <= 1
                if not known:
                    unmatched.add(barcode)
                samples[barcode] = next(iter(known)) if known else fallback[barcode.split("-")[1]]
            label, flag = samples[barcode], fields[iz]
            all_counts[barcode] += 1
            if b"wga" in flag:
                wga.add(barcode)
            if flag == b"PASS" or (flag==b"wga" and label in ("OV", "LAML")):
                accepted[barcode] += 1
                if barcode not in exclude:
                    flags[flag.decode()] += 1
                    by_class[fields[ix].decode()] += 1
                    gene = fields[g].decode()
                    if fields[ix] == b"Missense_Mutation":
                        key = (gene,fields[tx].decode(),fields[aa].decode())
                        if key in key_to_set:
                            observed[key] += 1
                            for tag in key_to_set[key]:
                                variant_barcodes[tag].add(barcode)
                    if gene in consensus:
                        cancer = "COADREAD" if label in ("COAD", "READ") else label
                        seen[barcode].add(gene)
                        if fields[ix] in coding and (gene, cancer) in context_genes:
                            non_silent[barcode] += 1
    assert Counter(samples.values()) == start
    assert exclude <= samples.keys() and samples.keys()-exclude <= accepted.keys()
    assert all(samples[a]==t for a,t,w in s6 if w!="RNA degradation")
    high_counts = {r[0]:r[2] for r in s5}
    assert all(accepted[a] == high_counts[a[:12]] for a in hyper)
    pre = defaultdict(list)
    post = defaultdict(list)
    for a in sorted(samples):
        t = samples[a]
        if a not in ex1:
            pre[t].append(accepted[a])
        if a not in exclude:
            post[t].append(accepted[a])
    assert {k:len(v) for k,v in post.items()} == {t:r[0] for t,r in depo["type_to_N_labelPct_cases"].items()}
    cutoffs = {}
    for t, values in pre.items():
        a,b,c = st.quantiles(values, n=4, method="inclusive")
        cutoffs[t] = max(1000, c+1.5*(c-a))
    found = {a for a,t in samples.items() if a not in ex1 and accepted[a]>cutoffs[t]}
    merged = {t:v for t,v in post.items() if t not in {"COAD","READ"}}
    merged["COADREAD"] = post["COAD"] + post["READ"]
    comparison = {}
    for label, targets in vote_sets.items():
        comparison[label] = {
            "variants": len(targets), "total_occurrences": sum(observed[k] for k in targets),
            "tumors": len(variant_barcodes[label]),
            "different_recurrence_counts":sum(n!=observed[k] for k,n in targets.items()),
            "tumors_lost_vs_new": len(variant_barcodes["new"]-variant_barcodes[label]),
            "tumors_added_vs_new": len(variant_barcodes[label]-variant_barcodes["new"])}
    by_tissue = defaultdict(list)
    for a in sorted(samples.keys() - exclude):
        t = "COADREAD" if samples[a] in ("COAD","READ") else samples[a]
        for gene in seen[a]:
            mut_counts[gene, t] += 1
            mut_counts[gene, "PANCAN"] += 1
        by_tissue[t].append(non_silent[a])
    distribution = {
        "median_fraction": st.median(sum(x>0 for x in counts)/len(counts) for counts in by_tissue.values()),
        "UCEC_mean": st.mean(by_tissue["UCEC"]),
        "groups_with_mean_below_one": sorted(t for t,counts in by_tissue.items() if st.mean(counts)<1)}
    matched_tissue = sum(abs(r[5]-mut_counts[r[0],r[1]]/len(by_tissue[r[1]])) < 1e-8
                         for r in official if r[1] != "PANCAN")
    matched_pan = sum(abs(r[6]-mut_counts[r[0],"PANCAN"]/(len(samples)-len(exclude))) < 1e-8 for r in official)
    def correlation(rows):
        x = [st.mean(merged[t]) for t in sorted(merged)]
        y = [sum(r[1]==t for r in rows) for t in sorted(merged)]
        coeff, p = pearsonr(x, y)
        return {"tissue_groups":len(x), "r":float(coeff), "p":float(p)}
    return {
        "variant_joins": comparison, "S3F": distribution,
        "S1_exact_tissue_frequencies": matched_tissue, "S1_exact_pan_frequencies": matched_pan,
        "rows": sum(all_counts.values()), "sample_barcodes": len(samples),
        "participant_prefixes": len({a[:12] for a in samples}),
        "sample_tissue_code_fallbacks": len(unmatched),
        "wga_substring_case_counts": {t:sum(samples[a]==t for a in wga) for t in ["OV","LAML"]},
        "excluded_before_hypermutators": len(ex1), "pre_hypermutator": len(samples)-len(ex1),
        "computed_Tukey_cutoffs_above_1000": {t:c for t,c in cutoffs.items() if c>1000},
        "hypermutators": len(found), "difference_from_S6": len(found ^ hyper),
        "S5_exact_tallies_matched": len(hyper), "discovery":len(samples)-len(exclude),
        "accepted_by_filter":flags, "mutations":sum(by_class.values()), "by_class":by_class,
        "discordant_classes_printed_then_rebuilt": {k:[printed[k],by_class[k]] for k in printed if printed[k]!=by_class[k]},
        "S3B":correlation(official),
        "S3B_restrict_H_at_least_1.5":correlation([r for r in official if r[7]>=1.5]),
        "S3B_restrict_I_at_least_1.5":correlation([r for r in official if r[8]>=1.5])}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--skip-mc3", action="store_true", help="Skip optional 753 MB public MC3 check.")
    ap.add_argument("--skip-hashes", action="store_true", help="Skip GDC file identity checks.")
    ap.add_argument("journal", type=Path)
    args = ap.parse_args()
    journal=args.journal
    root = args.folder
    j, docs, sheets, hashes = inputs(root, journal)
    s1,s2,s3,s4,s5,s6,s7 = sheets
    allrows = [r for r in s1[4:] if r[0]]
    official = [r for r in allrows if r[4] == "official"]
    if any(r[4] not in {"official","rescued"} for r in allrows):
        raise ValueError("Wrong Table S1 version")
    summary = {"sha256": hashes}
    if not args.skip_hashes:
        summary["verified_GDC_files"] = verify_gdc(j, args.skip_mc3)
    summary["gene_tables"] = summarize_s1(allrows, official, s2[4:], s3[5:10], s7[4:])
    start, summary["sample_tables"] = plot_summaries(docs, official, s5[9:353], s6[4:])
    weights = weights_from_s2(docs["S2"][0])
    summary["S2_vote_bounds"] = vote_bounds(allrows, weights)
    summary["raw_calls"] = compare_calls(j, official, weights)
    variant_counts, result = mutation_rows(j, allrows, official, s4[4:])
    summary["mutations"] = result
    derived = sorted(v for k,v in result["new_flags_by_F_C_S"].items() if k != "000")
    assert all(str(n) in docs["main"][6].get_text().splitlines() for n in derived)
    summary["validation"] = validation(docs["main"], result)
    summary["signature_intersections"] = signature_intersections(docs["main"][10])
    summary["actionability"] = actionability(docs["main"][11])
    summary["correction"] = correction(docs)
    published = printed_class_counts(docs["main"])
    summary["published_classes"] = published
    summary["published_class_sum"] = sum(published.values())
    if not args.skip_mc3:
        summary["MC3"] = mc3(j, start, s5[9:353], s6[4:], official, published, summary["actionability"]["DEPO"], variant_counts)
    for doc in docs.values():
        doc.close()
    print(json.dumps(summary, sort_keys=True, indent=2, allow_nan=False))
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from b9panels import extend
    extend(root,journal,summary)


if __name__ == "__main__":
    main()
