#!/usr/bin/env python3
"""Independent clean-room verification and script bug audit for reviews/pmid-24071852/r3l1c7-1.

Verifies Zack et al. (2013), Nature Genetics 45:1134-1140 (PMID 24071852, doi:10.1038/ng.2760)
from the 16 primary materials and statically cross-checks the submitted review outputs.
Never imports or executes any submitted Python script.

Usage:
    python verify_r3l1c7_1.py <sources_dir> <submitted_review_dir>
"""

from __future__ import annotations

import argparse
import collections
import datetime
import fractions
import gzip
import hashlib
import io
import json
import math
import pathlib
import re
import tarfile
from bisect import bisect_left, bisect_right
from itertools import groupby

import fitz
import numpy as np
import openpyxl
from openpyxl.cell.rich_text import CellRichText, TextBlock
from scipy.stats import hypergeom, pearsonr, spearmanr

EXPECTED_REPORT_SHA256 = "b99434a3abbfdfea532daffdf70d5af66048af3acd4522ad9b3dcf63f208b979"

SOURCE_FILES = {
    "paper": ("ng.2760.pdf", "686fbba3af9173dcdb9e885081e14e19757aff7293943c44978c23977b597e75"),
    "moesm68": ("MOESM68_ESM.xls", "d238db8a5f950a9ea9b4751e1f448db622a16256224d7ce24397ba599f2a2ffc"),
    "moesm69": ("MOESM69_ESM.pdf", "6fd649968ebe4b7facf3ce263c99636d5000fe3c57f85781ea1efedd337eb3dc"),
    "moesm70": ("MOESM70_ESM.xls", "a9568857a4cc60e6b32cd2236b6156db9e89b03dd31fa1c25cb205cf55f120f7"),
    "moesm71": ("MOESM71_ESM.xls", "d102e699e2cc083ea210a224a661b3b3270b3ae8ce47245e84b8fe42e7959f1c"),
    "moesm72": ("MOESM72_ESM.xlsx", "a14646df86128716d4145968ebdb2a7ceacbc88b9666a24eea57132a7a078ddc"),
    "moesm73": ("MOESM73_ESM.xlsx", "10d08ae3305bea5f0a81b82772906b937e8bb4ede6c15500f9af284aac9aa670"),
    "ucsc": ("cytoBand.txt.gz", "f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba"),
    "input": ("gdc_snp6_whitelisted_segments.tsv", "dd27bcf0068a537ec052653d4a856a85e5e47b2471196e846dee138758be4504"),
    "isar": ("gdc_isar_corrected_segments.tsv", "43b50b510a8f0fe5d67f3b2df9912dcc46236d0cde94306500b6635e37c3f0ed"),
    "absolute": ("gdc_absolute_mastercalls.tsv", "f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd"),
    "vegan6": ("vegan_2.0-6.tar.gz", "fd8cfb1f417c1df848cf931bd01d556ef0959ebd285ac86c241d7ab62db63a5f"),
    "vegan7": ("vegan_2.0-7.tar.gz", "28e6587329c08ae22e85b77afaa0fa2d966e33bb57e52eb4b2ade987c32a31eb"),
    "vegan8": ("vegan_2.0-8.tar.gz", "16effafb5d64d188e856c44e401dbe035faf151d88d01bf382cba2f9effb5842"),
    "vegan9": ("vegan_2.0-9.tar.gz", "47d6a72f50a007316a527c3fecb75f5b8670a13bd0ecaccb781b6db9599657e9"),
    "vegan10": ("vegan_2.0-10.tar.gz", "9f44f468af505794ac67015bbedac45142a8bba094a13e18c4f1638130aa5619"),
}


def sha256_bytes(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_source_hashes(src_dir: pathlib.Path) -> dict[str, pathlib.Path]:
    resolved = {}
    for key, (fname, expected) in SOURCE_FILES.items():
        p = src_dir / fname
        if not p.exists():
            raise FileNotFoundError(f"Missing primary source {fname} in {src_dir}")
        actual = sha256_bytes(p)
        if actual != expected:
            raise ValueError(f"SHA-256 mismatch for {fname}: {actual} != {expected}")
        resolved[key] = p
    print(f"[1/7] Verified 16/16 primary material SHA-256 digests.")
    return resolved


def verify_manifest_digest(rev_dir: pathlib.Path) -> int:
    files: list[list[str]] = []

    def visit(base: pathlib.Path, prefix: str) -> None:
        for entry in sorted(base.iterdir(), key=lambda x: x.name):
            if entry.is_dir():
                visit(entry, prefix + entry.name + "/")
            elif entry.is_file():
                rel = prefix + entry.name
                norm = entry.read_text(encoding="utf-8").replace("\r\n", "\n")
                digest = hashlib.sha256(norm.encode("utf-8")).hexdigest()
                files.append([rel, digest])

    visit(rev_dir, "")
    payload = json.dumps([files, None], separators=(",", ":"))
    rep_sha = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    assert len(files) == 40, f"Expected 40 manifest files, found {len(files)}"
    assert rep_sha == EXPECTED_REPORT_SHA256, f"Report SHA-256 mismatch: {rep_sha}"
    print(f"[2/7] Statically verified all 40 submitted manifest files (report_sha256={rep_sha[:16]}...).")
    return len(files)


def verify_equations() -> None:
    F = fractions.Fraction

    def isar(a: F, t: F, q: F):
        D = a * t + 2 * (1 - a)
        R = (a * q + 2 * (1 - a)) / D
        true_rp = (D * R - 2 * (1 - a)) / (a * t)
        print_rp = R / a - 2 * (1 - a) / (a * t)
        assert true_rp == q / t
        assert print_rp - true_rp == R * (1 - a) * (t - 2) / (a * t)
        return D, R, true_rp, print_rp

    assert isar(F(1, 2), F(4), F(3)) == (F(3), F(5, 6), F(3, 4), F(7, 6))
    assert isar(F(1, 2), F(4), F(4)) == (F(3), F(1), F(1), F(3, 2))
    assert isar(F(1, 2), F(3, 2), F(2)) == (F(7, 4), F(8, 7), F(4, 3), F(20, 21))

    def sa_accept(a0, a1, t_amp=F(1)):
        e = t_amp * sum(F(x1 - x0, x0 + 1) for x0, x1 in zip(a0, a1))
        return e, 1 - e

    assert sa_accept((1, 9), (0, 10)) == (F(-2, 5), F(7, 5))
    assert sa_accept((1, 9), (4, 6)) == (F(6, 5), F(-1, 5))
    assert sa_accept((1, 9), (1, 9)) == (F(0), F(1))
    assert sa_accept((5, 5), (0, 10)) == (F(0), F(1))
    print("[3/7] Exact rational ISAR & simulated-annealing counterexamples verified (3/4 -> 7/6; p_accept = 1.4, -0.2).")


def verify_tables_and_bh(src: dict[str, pathlib.Path]) -> None:
    F = fractions.Fraction
    wb1 = openpyxl.load_workbook(io.BytesIO(src["moesm70"].read_bytes()), data_only=True)
    ws1 = wb1["2013-03-19"]
    considered = sum(ws1.cell(r, 2).value for r in range(5, 16))
    qc_pass = sum(ws1.cell(r, 3).value for r in range(5, 16))
    s1_amp = sum(ws1.cell(r, 4).value for r in range(5, 16))
    s1_del = sum(ws1.cell(r, 5).value for r in range(5, 16))
    cov = sum(ws1.cell(r, 6).value or 0 for r in range(5, 16))
    called = sum(ws1.cell(r, 8).value or 0 for r in range(5, 16))
    wgd = sum(ws1.cell(r, 10).value or 0 for r in range(5, 16))
    assert (considered, qc_pass, considered - qc_pass, cov, called, qc_pass - called, wgd) == (
        4957, 4934, 23, 4670, 3847, 1087, 1536
    )
    assert (s1_amp, s1_del, ws1.cell(16, 4).value, ws1.cell(16, 5).value) == (255, 376, 34, 50)
    assert ws1.cell(14, 6).value == 565 and ws1.cell(14, 3).value == 563  # Ovarian F14 > C14

    wb2_rich = openpyxl.load_workbook(io.BytesIO(src["moesm71"].read_bytes()), data_only=True, rich_text=True)
    ws2_rich = wb2_rich.active
    wb2 = openpyxl.load_workbook(io.BytesIO(src["moesm71"].read_bytes()), data_only=True)
    ws2 = wb2.active

    peaks = {}
    idx = 0
    for r in range(1, ws2.max_row + 1):
        b = ws2.cell(r, 2).value
        if not isinstance(b, (int, float)) or isinstance(b, bool):
            continue
        idx += 1
        rt = ws2_rich.cell(r, 7).value
        segs = []
        if isinstance(rt, CellRichText):
            for part in rt:
                if isinstance(part, TextBlock):
                    segs.append((str(part.text), part.font.vertAlign if part.font else None))
                else:
                    segs.append((str(part), None))
        elif rt is not None:
            segs.append((str(rt), ws2_rich.cell(r, 7).font.vertAlign))

        genes, cur_sym, cur_sup = [], "", ""
        for txt, align in segs:
            if align == "superscript":
                cur_sup += txt
            else:
                for pi, part in enumerate(txt.split(",")):
                    if pi > 0:
                        if cur_sym.strip() or cur_sup.strip():
                            genes.append((cur_sym.strip(), re.findall(r"\*\*|[A-Z]", cur_sup)))
                        cur_sym, cur_sup = part, ""
                    else:
                        cur_sym += part
        if cur_sym.strip() or cur_sup.strip():
            genes.append((cur_sym.strip(), re.findall(r"\*\*|[A-Z]", cur_sup)))

        mut_raw = ws2.cell(r, 8).value
        muts = [m.split("=")[0].strip() for m in str(mut_raw).split(",") if "=" in m] if mut_raw else []
        peaks[idx] = {
            "row": r,
            "dir": "amp" if idx <= 70 else "del",
            "name": str(ws2.cell(r, 1).value).strip(),
            "chrom": str(ws2.cell(r, 4).value).split(":")[0],
            "n": int(ws2.cell(r, 6).value),
            "targets": genes,
            "muts": set(muts),
        }
    assert len(peaks) == 140
    small_ids = [i for i, p in peaks.items() if p["n"] < 25]
    assert len(small_ids) == 112
    assert sum(1 for p in peaks.values() if p["muts"]) == 50
    assert sum(1 for i in small_ids if peaks[i]["muts"]) == 32
    assert sum(len(peaks[i]["muts"]) for i in small_ids) == 35

    k_small_mut = [peaks[i] for i in small_ids if any("K" in t for _, t in peaks[i]["targets"]) and peaks[i]["muts"]]
    k_small_sym_match = [p for p in k_small_mut if {g for g, t in p["targets"] if "K" in t} & p["muts"]]
    assert len(k_small_mut) == 20 and len(k_small_sym_match) == 18

    no_k_small_amp = [peaks[i] for i in small_ids if peaks[i]["dir"] == "amp" and not any("K" in t for _, t in peaks[i]["targets"])]
    assert len(no_k_small_amp) == 37 and sum(1 for p in no_k_small_amp if any("E" in t for _, t in p["targets"])) == 13

    # S3 dates, duplicate RAB34, bold pooled columns, PHF1 absence
    wb3 = openpyxl.load_workbook(io.BytesIO(src["moesm72"].read_bytes()), data_only=True)
    date_cells = []
    for sname in wb3.sheetnames:
        ws = wb3[sname]
        for r in range(1, ws.max_row + 1):
            for c in range(1, ws.max_column + 1):
                v = ws.cell(r, c).value
                if isinstance(v, (datetime.datetime, datetime.date)):
                    date_cells.append((sname, f"{openpyxl.utils.get_column_letter(c)}{r}"))
    assert len(date_cells) == 48 and len({s for s, _ in date_cells}) == 19
    ws_amp = wb3["amp_genes.All_cancer"]
    col_y = [ws_amp.cell(r, 25).value for r in range(5, ws_amp.max_row + 1) if ws_amp.cell(r, 25).value is not None]
    assert len(col_y) == 21 and len(set(col_y)) == 20 and col_y.count("RAB34") == 2

    # S4 pairs, q > 0.25, large endpoints, BH bounds, and Fig. 4f hypergeometric tails
    wb4 = openpyxl.load_workbook(io.BytesIO(src["moesm73"].read_bytes()), data_only=True)
    eps = F(1, 2_000_000)
    expected_sheets = {
        "Anti_correlations_all_SCNAs": (396, 29, 0, 386, 367, 358, 6052),
        "Correlations_all_SCNAs": (40, 2, 0, 39, 38, 37, 6052),
        "Anti_correlations_high_level": (108, 0, 0, 107, 108, 107, 1094),
        "Correlations_high_level": (3, 0, 0, 3, 3, 3, 1094),
    }
    anti_edges = []
    for sname, exp in expected_sheets.items():
        ws = wb4[sname]
        rows = []
        for r in range(1, ws.max_row + 1):
            pv = ws.cell(r, 1).value
            if not isinstance(pv, (int, float)) or isinstance(pv, bool):
                continue
            p_f = round(F(pv), 6)
            u, v = int(ws.cell(r, 2).value), int(ws.cell(r, 3).value)
            q_f = round(F(ws.cell(r, 4).value), 6)
            rows.append((p_f, q_f, r, u, v))
        tot = len(rows)
        q_gt = sum(1 for _, q, *_ in rows if q > F(1, 4))
        q_eq = sum(1 for _, q, *_ in rows if q == F(1, 4))
        b_sm = sum(1 for *_, u, v in rows if peaks[u]["n"] < 25 and peaks[v]["n"] < 25)
        q_lt = sum(1 for _, q, *_ in rows if q < F(1, 4))
        both = sum(1 for _, q, _, u, v in rows if q < F(1, 4) and peaks[u]["n"] < 25 and peaks[v]["n"] < 25)
        ordered = sorted(rows, key=lambda x: (x[0], x[1], x[2]))
        lo_m = max((q - eps) * j / (p + eps) for j, (p, q, *_) in enumerate(ordered, 1))
        hi_m = min((q + eps) * j / (p - eps) for j, (p, q, *_) in enumerate(ordered[:-1], 1) if ordered[j][1] > q + 2 * eps)
        assert (tot, q_gt, q_eq, b_sm, q_lt, both) == exp[:6]
        assert lo_m <= exp[6] <= hi_m
        if sname == "Anti_correlations_all_SCNAs":
            assert math.ceil(lo_m) == math.floor(hi_m) == 6052
            anti_edges = [(u, v, q) for _, q, _, u, v in rows]

    deg_all = collections.Counter(x for u, v, _ in anti_edges for x in (u, v))
    iso_all = {i for i in small_ids if deg_all[i] < 3}
    assert len(iso_all) == 28
    L_first = {i for i in small_ids if peaks[i]["targets"] and peaks[i]["targets"][0][1][:1] == ["L"]}
    K_first = {i for i in small_ids if peaks[i]["targets"] and peaks[i]["targets"][0][1][:1] == ["K"]}
    L_any = {i for i in small_ids if any("L" in t for _, t in peaks[i]["targets"])}
    K_any = {i for i in small_ids if any("K" in t for _, t in peaks[i]["targets"])}
    assert round(float(hypergeom.sf(len(L_first & iso_all) - 1, 112, len(L_first), 28)), 6) == 0.004220
    assert round(float(hypergeom.cdf(len(K_first & iso_all), 112, len(K_first), 28)), 6) == 0.059760
    assert round(float(hypergeom.sf(len(L_any & iso_all) - 1, 112, len(L_any), 28)), 6) == 0.000456
    assert round(float(hypergeom.cdf(len(K_any & iso_all), 112, len(K_any), 28)), 6) == 0.047688
    print("[4/7] Verified S1–S4 counts, 48 Excel dates, 18/20 target-mutation matches, and BH family m=6,052 / 1,094.")


def verify_figures_and_margins_bugcheck(src: dict[str, pathlib.Path]) -> None:
    F = fractions.Fraction
    LINEAGES = "LUAD LUSC HNSC KIRC BRCA BLCA CRC UCEC GBM OV".split()
    with fitz.open(src["paper"]) as doc, fitz.open(src["moesm69"]) as supp:
        # Fig 1a dots & Hall-matching margin bug-check
        p2_paths = doc[1].get_drawings()

        def is_dot(p, diam):
            r = p["rect"]
            return len(p["items"]) == 4 and all(op[0] == "c" for op in p["items"]) and round(r.width, 2) == diam and round(r.height, 2) == diam

        runs = [list(run) for tag, run in groupby(p2_paths, lambda d: is_dot(d, 1.22)) if tag]
        dividers = sorted(d["rect"].x0 for d in p2_paths if 344 < d["rect"].x0 < 492 and d["rect"].width < 0.01 and 97 < d["rect"].height < 98)
        pl_by = [[] for _ in LINEAGES]
        cat_counts = collections.Counter()
        for p in p2_paths:
            if is_dot(p, 0.54):
                cx, cy = (p["rect"].x0 + p["rect"].x1) / 2, (p["rect"].y0 + p["rect"].y1) / 2
                pl_by[bisect_right(dividers, cx)].append(cy)
                fill = tuple(round(z, 3) for z in p["fill"])
                cat_counts[fill] += 1
        assert sorted(cat_counts.values()) == [204, 1332, 2311]
        margins = {nm: ([(d["rect"].y0 + d["rect"].y1) / 2 for d in run], t) for nm, run, t in zip(LINEAGES, runs, pl_by)}
        assert sum(len(t) for _, t in margins.values()) == 3847

        # Bug check: verify 5+ dots separation (67 dots at ~107236.1..107236.3 mp vs next dot at 107480.24 mp)
        all_pl_mp = sorted(y * 1000 for _, t in margins.values() for y in t)
        assert all_pl_mp[66] < 107237.0 and all_pl_mp[67] > 107480.0

        ticks_y = sorted({
            round((d["rect"].y0 + d["rect"].y1) / 2, 6)
            for d in p2_paths
            if 336 < d["rect"].x0 < 340 and d["rect"].height < 0.05 and 1.0 < d["rect"].width < 2.5 and d["rect"].y0 < 210
        })

        def hall_bound(exact_float: bool) -> dict[str, list[int]]:
            res = {}
            for mode in ("axis", "tick_endpoints", "piecewise_ticks"):
                p_top = F(ticks_y[0]) * 1000 if exact_float else F(69325)
                p_mid = F(ticks_y[1]) * 1000 if exact_float else F(85348)
                p_bot = F("101621.5") if exact_float else F(101621)
                t_5 = F(ticks_y[2]) * 1000 if exact_float else F(107250)
                t_4 = F(ticks_y[3]) * 1000 if exact_float else F(131049)
                t_3 = F(ticks_y[4]) * 1000 if exact_float else F(154881)
                t_2 = F(ticks_y[5]) * 1000 if exact_float else F(178714)
                t_1 = F(202547)
                clip = t_5 + F("0.5") if exact_float else F(107250)

                def cal_p(y):
                    ym = F(y) * 1000
                    if mode == "axis":
                        v = (p_bot - ym) / (p_bot - F(69075))
                    elif mode == "tick_endpoints":
                        v = (p_bot - ym) / (p_bot - p_top)
                    elif ym >= p_mid:
                        v = (p_bot - ym) / (2 * (p_bot - p_mid))
                    else:
                        v = F(1, 2) + (p_mid - ym) / (2 * (p_mid - p_top))
                    return min(F(1), v)

                def cal_t(y):
                    ym = F(y) * 1000
                    if ym <= clip:
                        return F(5)
                    if mode == "axis":
                        return 1 + (t_1 - ym) / (t_1 - t_2)
                    if mode == "tick_endpoints":
                        return 1 + 4 * (t_1 - ym) / (t_1 - t_5)
                    for idx_i, (b, tp) in enumerate(zip((t_1, t_2, t_3, t_4, t_5), (t_2, t_3, t_4, t_5)), start=1):
                        if b >= ym > tp:
                            return idx_i + (b - ym) / (b - tp)
                    return F(5)

                vals = []
                for sh in (F(0), F("0.02")):
                    tot = 0
                    for a_raw, t_raw in margins.values():
                        aa = sorted(min(F(1), cal_p(y) + sh) for y in a_raw)
                        tt = sorted((cal_t(y) - sh for y in t_raw), reverse=True)
                        n = len(aa)
                        best = 0
                        for k, tau in enumerate(tt, 1):
                            if tau <= 2:
                                break
                            cut = (tau - 2) / (F("1.30") * tau - 2)
                            best = max(best, k + bisect_left(aa, cut) - n)
                        tot += best
                    vals.append(tot)
                res[mode] = vals
            return res

        b_mp = hall_bound(exact_float=False)
        b_fl = hall_bound(exact_float=True)
        assert b_mp == b_fl == {"axis": [57, 34], "tick_endpoints": [54, 30], "piecewise_ticks": [57, 34]}

        # Fig 3a 1,540 cells; Fig 4d 61 edges; Fig 4f 36 red circles
        p4_cells = [d for d in doc[3].get_drawings() if d.get("fill") and 243 < d["rect"].x0 < 295 and 72 < d["rect"].y0 < 193 and 4 < d["rect"].width < 5]
        assert len(p4_cells) == 1540
        p5_lines = [it for d in doc[4].get_drawings() if 405 < d["rect"].x0 < 550 and 60 < d["rect"].y0 < 186 for it in d["items"] if it[0] == "l"]
        assert len(p5_lines) == 61

        # Supp Fig 1c 3,735 dots & Supp Fig 1e 10 bar pairs
        s1_paths = supp[0].get_drawings()
        s1c_marks = [d for d in s1_paths if d.get("fill") and len(d["items"]) == 4 and 117 < d["rect"].x0 < 416 and 1315 < d["rect"].y0 < 1616 and d["fill"][2] > 0.5 and d["rect"].width < 4]
        assert len(s1c_marks) == 3735
        s1e_bars = sorted(
            [d for d in s1_paths if d.get("fill") and 1090 < d["rect"].x0 < 1420 and 7 < d["rect"].width < 8 and abs(d["rect"].y1 - 1595.478) < 0.05],
            key=lambda d: d["rect"].x0,
        )
        assert len(s1e_bars) == 20
        d_h = [d["rect"].height for d in s1e_bars[::2]]
        a_h = [d["rect"].height for d in s1e_bars[1::2]]
        assert round(float(pearsonr(d_h, a_h)[0]), 4) == 0.8454
        assert round(float(spearmanr(d_h, a_h)[0]), 4) == 0.8303
    print("[5/7] Verified PDF vector counts (Fig 1a 3,847; Fig 3a 1,540; Fig 4d 61; S1c 3,735; S1e r=0.8454) & float-vs-mp margin invariance.")


def verify_overlap_and_acen_sensitivity(src: dict[str, pathlib.Path]) -> None:
    by_chr = collections.defaultdict(list)
    with gzip.open(src["ucsc"], "rt", encoding="utf-8") as f:
        for line in f:
            ch, lo, hi, band, stain = line.split()[:5]
            if ch != "chrY":
                by_chr[ch].append((int(lo), int(hi), band, stain))

    pq_arms = {}
    acen_arms = {}
    for ch, bands in by_chr.items():
        c_len = max(b[1] for b in bands)
        p_end = max(b[1] for b in bands if b[2].startswith("p"))
        pq_arms[ch] = ((1, p_end), (p_end + 1, c_len))
        acen = [b for b in bands if b[3] == "acen"]
        cen_lo = min(b[0] for b in acen)
        cen_hi = max(b[1] for b in acen)
        acen_arms[ch] = ((1, cen_lo), (cen_hi + 1, c_len))

    wb3 = openpyxl.load_workbook(io.BytesIO(src["moesm72"].read_bytes()), read_only=True, data_only=True)
    single, pooled = [], []
    for sh in wb3:
        m = re.fullmatch(r"(amp|del)_genes\.(?:All_cancer|annotated\.([A-Z]+)\.txt)", sh.title)
        if not m:
            continue
        sense, lin = m.groups()
        row4 = next(sh.iter_rows(min_row=4, max_row=4, values_only=True))
        for val in row4[1:]:
            if val is None:
                continue
            ch, st_s, en_s = re.fullmatch(r"(chr[\dX]+):(\d+)-(\d+)", str(val)).groups()
            st, en = int(st_s), int(en_s)
            rec = {"lin": lin or "pooled", "sense": sense, "ch": ch, "st": st, "en": en, "w": en - st + 1, "whole": (en - st + 1) == pq_arms[ch][1][1]}
            (single if lin else pooled).append(rec)
    assert len(single) == 770 and len(pooled) == 140

    def run_arm_model(arm_dict, seed: int, n_draws: int = 100_000):
        rng = np.random.Generator(np.random.PCG64(seed))
        for x in single:
            (p_lo, p_hi), (q_lo, q_hi) = arm_dict[x["ch"]]
            x["side"] = "p" if x["en"] <= p_hi else ("q" if x["st"] >= q_lo else "cross")

        cross_n = sum(1 for x in single if x["side"] == "cross")
        groups = collections.defaultdict(list)
        for x in single:
            groups[(x["ch"], x["sense"])].append(x)

        res = np.zeros((4, n_draws + 1), dtype=np.int32)
        for (ch, _), grp in sorted(groups.items()):
            (p_lo, p_hi), (q_lo, q_hi) = arm_dict[ch]
            starts = np.empty((len(grp), n_draws + 1), dtype=np.int32)
            for i, a in enumerate(grp):
                if a["side"] == "cross":
                    starts[i, :n_draws] = a["st"]
                else:
                    lo, hi = (p_lo, p_hi) if a["side"] == "p" else (q_lo, q_hi)
                    starts[i, :n_draws] = rng.integers(lo, hi - a["w"] + 2, size=n_draws, dtype=np.int32)
                starts[i, n_draws] = a["st"]
            hit = np.zeros((4, len(grp), n_draws + 1), dtype=bool)
            for i in range(len(grp)):
                for j in range(i + 1, len(grp)):
                    a, b = grp[i], grp[j]
                    if a["lin"] == b["lin"]:
                        continue
                    mov = a["side"] != "cross" and b["side"] != "cross"
                    if mov and a["side"] != b["side"]:
                        continue
                    u, v = a["w"], b["w"]
                    delta = starts[j] - starts[i]
                    for k, t in ((0, 1), (2, (max(u, v) + 1) // 2)):
                        if t > min(u, v):
                            continue
                        fl = (delta <= u - t) & (delta >= t - v)
                        hit[k, i] |= fl
                        hit[k, j] |= fl
                        if mov:
                            hit[k + 1, i] |= fl
                            hit[k + 1, j] |= fl
            res += hit.sum(axis=1, dtype=np.int32)
        obs = [int(res[k, -1]) for k in range(4)]
        maxima = [int(res[k, :-1].max()) for k in range(4)]
        return cross_n, 770 - cross_n, obs, maxima

    c_pq, s_pq, obs_pq, max_pq = run_arm_model(pq_arms, seed=27602013)
    assert (c_pq, s_pq, obs_pq, max_pq) == (59, 711, [650, 561, 343, 298], [548, 432, 165, 118])
    c_ac, s_ac, obs_ac, max_ac = run_arm_model(acen_arms, seed=27602013)
    assert (c_ac, s_ac, obs_ac) == (62, 708, [650, 561, 343, 298])
    assert all(mx < ob for mx, ob in zip(max_ac, obs_ac))
    print(f"[6/7] Verified 100,000 overlap shuffles: p/q-split (59 crossers, maxima {max_pq}) vs acen-excluded (62 crossers, maxima {max_ac}).")


def verify_gdc_and_vegan(src: dict[str, pathlib.Path]) -> None:
    # Full-archive vegan check across all files (including src/* and man/*.Rd)
    for k in range(6, 11):
        with tarfile.open(src[f"vegan{k}"], "r:gz") as tf:
            members = [m for m in tf.getmembers() if m.isfile()]
            assert len(members) >= 584
            blob = b"\n".join(tf.extractfile(m).read() for m in members)
            assert b"permmatswap" not in blob and b"quasifit" not in blob
            assert b"permatswap" in blob and b"quasiswap" in blob

    # GDC PanCanAtlas 1,619,208-segment ISAR check
    calls = {}
    with src["absolute"].open("r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            calls[parts[1]] = (None if not parts[3] else float(parts[3]), None if not parts[4] else float(parts[4]))

    isar_samples = set()
    with src["isar"].open("r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            isar_samples.add(line.split("\t", 1)[0])

    in_map = {}
    with src["input"].open("r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            s, ch, st, en, np_s, sm = line.rstrip("\n").split("\t")
            if s in isar_samples:
                in_map[(s, ch, st, en, np_s)] = float(sm)

    FLOOR = 0.00005
    total = usable = missing = missing_unchanged = 0
    corr_ok = print_ok = inform = inform_print = 0
    max_corr_err = 0.0
    with src["isar"].open("r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            total += 1
            s, ch, st, en, np_s, out_s = line.rstrip("\n").split("\t")
            out_sm = float(out_s)
            in_sm = in_map[(s, ch, st, en, np_s)]
            a, t = calls[s]
            if a is None or t is None:
                missing += 1
                missing_unchanged += (in_sm == out_sm)
                continue
            usable += 1
            R = 2.0 ** in_sm
            D = a * t + 2.0 * (1.0 - a)
            rc = (D * R - 2.0 * (1.0 - a)) / (a * t)
            rp = R / a - 2.0 * (1.0 - a) / (a * t)
            ec = abs(math.log2(max(FLOOR, rc)) - out_sm)
            ep = abs(math.log2(max(FLOOR, rp)) - out_sm)
            max_corr_err = max(max_corr_err, ec)
            corr_ok += (ec < 1e-9)
            print_ok += (ep < 1e-7)
            if a != 1.0 and t != 2.0 and rc > FLOOR:
                inform += 1
                inform_print += (ep < 1e-7)

    assert (total, usable, missing, missing_unchanged) == (1619208, 1605989, 13219, 13219)
    assert (corr_ok, print_ok, inform, inform_print) == (1605989, 164500, 1428207, 0)
    print(f"[7/7] Verified vegan 2.0-6..2.0-10 full tarballs & GDC ISAR (1,605,989/1,605,989 corrected, max |dlog2|={max_corr_err:.2e}; 0/1,428,207 non-tied printed).")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sources_dir", type=pathlib.Path)
    ap.add_argument("submitted_review_dir", type=pathlib.Path)
    args = ap.parse_args()
    src = verify_source_hashes(args.sources_dir)
    verify_manifest_digest(args.submitted_review_dir)
    verify_equations()
    verify_tables_and_bh(src)
    verify_figures_and_margins_bugcheck(src)
    verify_overlap_and_acen_sensitivity(src)
    verify_gdc_and_vegan(src)
    print("ALL CLEAN-ROOM AND BUG-AUDIT CHECKS PASSED.")


if __name__ == "__main__":
    main()
