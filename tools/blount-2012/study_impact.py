"""Recompute the 2024 paper's descriptive results from the five published files.

Usage: python study_impact.py INPUT_DIR OUTPUT_DIR
See study_impact.md for downloads and the limits of these sensitivity tests.
"""
import csv
import hashlib
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import openpyxl
import pandas as pd
import pymupdf as pdf

Z, C = "ZDB564", "CZB154"
SAMPLES = ("ZDB25", Z, C)
FILES = {
    "main.pdf": "6e45cf05099d82ed6474529bdf873da502b26c01848b20706dd33f4fdef943f0",
    "s004.pdf": "1a7d527aff9ddba7925ae558c64ff88dffb9d2568d22ce60bd44f3f972b32c89",
    "s001.xlsx": "6822a506feb1af0b79021a08e125e4f2005114d6803e2a8528c98911e70684c1",
    "2C_data.csv": "db837ddd6a05a1587ed0abf9c4086766b902bf0bd3e399139a206cc60ecd259f",
    "Fig_8.zip": "57d6ca7a6d8624f73b9934da6ab1627bf988c26d48510b201272ac17b0bedb3e",
}


def export(out, name, rows):
    pd.DataFrame(rows).to_csv(out / f"blount-2012-impact-{name}.csv", index=False,
                              float_format="%.8f", lineterminator="\n")


def scenarios(s):
    a, b, d = [f"{s}_{r}" for r in "123"]
    other = C if s == Z else Z
    return {"original": [a, b, d], "exchange_2": [a, other + "_2", d],
            "omit_2": [a, d], "omit_1": [b, d], "omit_3": [a, b]}


def windows(src, out):
    df = pd.read_csv(src / "2C_data.csv")
    df["lib"] = df.strain + "_" + df.replicate.str.removeprefix("BiolRep")
    w = df.pivot(index="target_id", columns="lib", values="tpm")
    assert w.shape == (20050, 50) and w.notna().all().all()
    keys = ["annot_status", "upstream_status", "readthrough_status"]
    labels = df.set_index("target_id")[keys].reset_index().drop_duplicates()
    assert len(labels) == len(w)
    lab = labels.set_index("target_id").loc[w.index]
    ann = lab.annot_status == "annot"
    anti = lab.annot_status == "antisense"
    inter = lab.annot_status == "intergenic"
    iso = (lab.readthrough_status == "nonreadthrough") & (lab.upstream_status == "nonreadthrough")
    masks = {"all": True, "annot": ann, "non_genic": ~ann, "antisense": anti,
             "intergenic": inter, "isolated": iso, "iso_anti": iso & anti, "iso_inter": iso & inter}

    def counts(cols):
        high = w[cols].max(axis=1)
        return {f"{key}_gt{k}": int(((high > k) & mask).sum())
                for key, mask in masks.items() for k in (1, 5)}

    book = openpyxl.load_workbook(src / "s001.xlsx", read_only=True, data_only=True)
    rows = []
    for i, row in enumerate(book["TS_RNA-seq"].iter_rows(
            min_row=5, max_row=17, max_col=18, values_only=True), 5):
        s = "REL6061" if row[1] == "REL606" else str(row[1])
        cols = list(w.columns[w.columns.str.startswith(s + "_")])
        result = counts(cols)
        assert tuple(result.values()) == row[2:], (i, s, result)
        mean = (w.loc[~ann, cols] > 5).sum().mean()
        rows.append(dict(sample=s, scenario="original", S1_row=i, n=len(cols),
                         mean_per_library_non_genic_gt5=mean, **result))
    book.close()
    assert len(rows) == 13
    print("S1 File reproduced 13 x 16 cells")
    for s in (Z, C):
        for mode, cols in scenarios(s).items():
            if mode == "original" and s == C:
                continue
            rows.append(dict(sample=s, scenario=mode, S1_row="", n=len(cols),
                             mean_per_library_non_genic_gt5=(w.loc[~ann, cols] > 5).sum().mean(),
                             **counts(cols)))
    export(out, "windows", rows)

    lib = scenarios(Z)["original"] + scenarios(C)["original"]
    v = w[lib]
    old = Path(__file__).resolve().parents[2] / "src/static/blount-2012-zdb564-rna.csv"
    raw = pd.read_csv(old).query("sample in ['ZDB564', 'CZB154']")
    raw.index = raw["sample"] + "_" + raw.replicate.astype(str)
    totals = df.groupby("lib").est_counts.sum().loc[lib]
    print("Six library size ranks agree:", totals.rank().equals(raw.loc[lib, "pairs"].rank()))
    logged = np.log2(1 + v)
    fits = []
    for scale, u in [("log2_1plus_TPM", logged), ("TPM", v), ("TPM_rank", v.rank()),
                     ("annotated_log2_1plus_TPM", logged[ann])]:
        for s in (Z, C):
            x = u[s + "_2"]
            fits.append(dict(scale=scale, n=len(u), sample=s + "_2",
                             **{f"corr_{t}_13": x.corr(u[[t + "_1", t + "_3"]].mean(axis=1))
                                for t in (Z, C)}))
    export(out, "profiles", fits)

    def dispersion(cols):
        return logged[cols].var(axis=1, ddof=1).mean()

    a, b = scenarios(Z)["original"], scenarios(C)["original"]
    groups = [("original", a, b), ("omit_2", a[::2], b[::2])]
    for x in a:
        for y in b:
            groups.append((f"exchange_{x}_{y}", [y if t == x else t for t in a],
                           [x if t == y else t for t in b]))
    rows = []
    for mode, left, right in groups:
        vz, vc = dispersion(left), dispersion(right)
        rows.append(dict(scenario=mode, ZDB564=vz, CZB154=vc, mean=(vz + vc) / 2))
    export(out, "variance", rows)


# S4 panel order read from the printed labels. Each index points to ZDB25.
# Count vector paths starting at zero, skipping boxes labelled deleted.
REGIONS = [
    ("4415710", 12, 20), ("3015771", 27, 20), ("4110237", 43, 10),
    ("2446984", 59, 10), ("347057", 75, 10), ("1101970", 91, 10),
    ("1462266", 106, 20), ("1776434", 121, 100),
]


def supplement(path):
    plots = []
    with pdf.open(path) as doc:
        for page in doc:
            paths = page.get_drawings()
            for i, curve in enumerate(paths):
                if len(curve["items"]) != 198:
                    continue
                prev = paths[i - 597:i]  # 398 circles and 199 vertical ranges
                bars = [[d["rect"].y1, d["rect"].y0] for d in prev if len(d["items"]) == 1]
                grid = [d["rect"].y0 for d in paths[max(i-615, 0):i-597]
                        if d["rect"].width > 240 and d["rect"].height < 1]
                avg = [curve["items"][0][1].y] + [p[2].y for p in curve["items"]]
                assert len(bars) == len(avg) == 199
                plots.append((grid, np.asarray(bars), np.array(avg)))
    assert len(plots) == 133
    return plots


def triplets(plot, step):
    grid, limits, mean = plot
    major = grid[-(5 if step == 100 else 4):]
    unit = np.ptp(major) / (len(major) - 1) / step
    ends = (max(major) - limits) / unit
    total = 3 * (max(major) - mean) / unit
    x = np.column_stack([ends[:, 0], total - ends.sum(axis=1), ends[:, 1]])
    t = np.rint(x).astype(int)
    assert abs(t-x).max() < .06 and t.min() >= 0 and np.diff(t, axis=1).min() >= 0
    return t


def endpoints(path):
    """Upper and lower dots in the last left-hand plot of each Fig 8 row."""
    dots = []
    with pdf.open(path) as doc:
        for d in doc[12].get_drawings():
            f, r = d["fill"], d["rect"]
            if (len(d["items"]) == 4 and f and round(f[0], 2) == .97
                    and round(f[1], 2) == .64 and 357 < (r.x0 + r.x1)/2 < 416):
                dots.append([(r.x0 + r.x1)/2, (r.y0 + r.y1)/2])
    points = np.asarray(dots)
    for letter, center in zip("ABC", [450, 540, 625]):
        q = points[(points[:, 1] > center - 50) & (points[:, 1] < center + 20)]
        ids = np.rint((q[:, 0] - q[:, 0].min()) * 198 / np.ptp(q[:, 0])).astype(int)
        assert set(ids) == set(range(199))
        y = [-q[ids == i, 1] for i in range(199)]
        yield letter, np.array([[v.min(), v.max()] for v in y])


def archive(path):
    tables = {}
    with ZipFile(path) as z:
        for item in z.infolist():
            if item.is_dir() or "__" in item.filename or Path(item.filename).name.startswith("."):
                continue
            label = Path(item.filename).name.split("_")
            if not item.file_size:
                continue
            with z.open(item) as f:
                rows = pd.read_csv(f, sep="\t")
            # The ancestor files include both REL6061 and REL6062.
            t = rows.pivot(index="position", columns=["line", "replicate"], values="count")
            assert list(t.index) == list(range(1, 200))
            if label[-1] in SAMPLES:
                assert list(t.columns.get_level_values("replicate")) == ["BiolRep1", "BiolRep2", "BiolRep3"]
            tables[label[1], label[-1]] = t.to_numpy()
    assert len(tables) == 47
    return tables


def figures(src, out):
    plots = supplement(src / "s004.pdf")
    main = dict(endpoints(src / "main.pdf"))
    source = archive(src / "Fig_8.zip")
    rows, match = [], []
    checked = 0
    for region, start, step in REGIONS:
        values = {}
        for offset, sample in enumerate(SAMPLES):
            t = triplets(plots[start + offset], step)
            values[sample] = t
            if (region, sample) in source:
                assert np.array_equal(t, np.sort(source[region, sample], axis=1))
                checked += t.size
        if start in (27, 43, 12):
            letter = {27: "A", 43: "B", 12: "C"}[start]
            y = main[letter].ravel()
            # Four 31,500 isolates and the later CZB154. ZDB200 lacks region A.
            for sample, index in zip(("ZDB199", "ZDB200", *SAMPLES),
                                     [start-2, start-1, start, start+1, start+2]):
                if letter == "A":
                    if sample == "ZDB200":
                        continue
                    if sample == "ZDB199":
                        index = start-1
                x = triplets(plots[index], step)[:, [0, 2]].ravel()
                if np.ptp(x):
                    r = np.corrcoef(x, y)[0, 1]
                    assert (r > .99999) == (sample == "ZDB25")
                else:
                    r = None  # A flat line cannot reproduce varying endpoints
                match.append(dict(panel=letter, region=region, sample=sample, endpoints=len(y),
                                  correlation=r, max_count=int(x.max())))
        for sample, other in [(Z, C), (C, Z)]:
            # Only totals over plotted positions, never independent read counts.
            a, b = values[sample].sum(axis=0), values[other].sum(axis=0)
            lo, hi = a.sum()-a[2], a.sum()-a[0]
            row = dict(region=region, sample=sample, sum_3=a.sum(),
                       omit_2_lower=lo, omit_2_upper=hi, exchange_2_lower=lo+b[0],
                       exchange_2_upper=hi+b[2], omit_2_exact="", exchange_2_exact="")
            if (region, sample) in source:
                x, y = source[region, sample], source[region, other]
                keep = x[:, [0, 2]].sum()
                swap = keep + y[:, 1].sum()
                assert lo <= keep <= hi and lo+b[0] <= swap <= hi+b[2]
                row.update(omit_2_exact=keep, exchange_2_exact=swap)
            rows.append(row)
    assert checked == 5373
    print("S4 vs Fig_8.zip, matched sorted entries:", checked)
    export(out, "figure8", sorted(match, key=lambda r: r["panel"]))
    export(out, "coverage", rows)


if __name__ == "__main__":
    src, out = map(Path, sys.argv[1:])
    for name, digest in FILES.items():
        if hashlib.sha256((src / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected edition of {name}")
    out.mkdir(exist_ok=True, parents=True)
    windows(src, out)
    figures(src, out)
