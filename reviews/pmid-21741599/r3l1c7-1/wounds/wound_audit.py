"""Compare published tumor and repair transcriptomes using deposited summaries.

Python 3.10+, NumPy, SciPy, pandas and xlrd. See wound_methods.md for scope.
No network calls. Inputs are local GEO files and the published Table S2.
"""

import argparse
import hashlib
import json
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import xlrd
from scipy.spatial.distance import cdist

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
PATHS = {
    "GSE23006.gz": "series/GSE23nnn/GSE23006/matrix/GSE23006_series_matrix.txt.gz",
    "GSE113081.gz": "series/GSE113nnn/GSE113081/suppl/GSE113081_mus_per_se_genes_counts_matrix.txt.gz",
    "GSE273056.gz": "series/GSE273nnn/GSE273056/suppl/GSE273056_Raw_gene_counts_matrix.txt.gz",
    "GSE76144.gz": "series/GSE76nnn/GSE76144/matrix/GSE76144_series_matrix.txt.gz",
    "GPL8321_ann.gz": "platforms/GPL8nnn/GPL8321/annot/GPL8321.annot.gz",
    "GPL1261_ann.gz": "platforms/GPL1nnn/GPL1261/annot/GPL1261.annot.gz",
    "GPL6246_ann.gz": "platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz",
    "matrix.gz": "series/GSE29nnn/GSE29074/matrix/GSE29074_series_matrix.txt.gz",
}
GENES = "Acp5 Fscn1 Hoxa1 Hsf1 Ndc80 Vsig4 Hgf Krt16 Krt6a".split()
PRIMARY = ["GSE23006", "GSE113081", "GSE273056"]


def geo_matrix(file):
    with gzip.open(file, "rt", encoding="utf8") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
        data = pd.read_csv(f, sep="\t", comment="!", index_col=0)
    data.index = data.index.astype(str)
    assert data.index.is_unique and data.columns.is_unique
    assert np.isfinite(data.to_numpy()).all()
    return data


def annotation(path, include_controls=False):
    names = {}
    with gzip.open(path, "rt", encoding="utf8", errors="replace") as f:
        for line in f:
            if line.startswith("ID\t"):
                assert line.split("\t")[2] == "Gene symbol"
                break
        for line in f:
            columns = line.split("\t", 3)
            if len(columns) < 3:
                continue
            probe, _, symbol = columns[:3]
            if not include_controls and probe.startswith("AFFX-"):
                continue
            if symbol and "/" not in symbol:
                names[probe] = symbol
    return names


def collapse(frame, labels):
    return frame.groupby(frame.index.map(labels)).median()


def counts(path, include_ercc=False):
    raw = pd.read_csv(path, sep="\t", index_col=0, keep_default_na=False)
    if "113081" in path.name:
        if not include_ercc:
            raw = raw[~raw.index.str.startswith("ERCC-")].copy()
        raw.index = raw.index.str.split("_", n=1).str[-1]
    assert (raw >= 0).all().all() and (raw.sum() > 0).all()
    total = raw.groupby(level=0).sum()
    cpm = 1e6 * total / total.sum()
    return np.log2(cpm.loc[(cpm >= 1).sum(axis=1) >= 3] + 0.5)


def contrast(frame, exposed, baseline):
    return frame[exposed].mean(axis=1) - frame[baseline].mean(axis=1)


def sample_groups(skin, mus, late, intact):
    # Group by GEO samples or exact count-file column prefixes.
    assert list(skin.columns) == [f"GSM{j}" for j in range(567618, 567666)]
    assert list(intact.columns) == [f"GSM{j}" for j in range(1974999, 1975005)]
    groups = {
        "GSE23006": {
            h: list(skin.columns[i * 6 + 3 : i * 6 + 6])
            for i, h in enumerate((0, 6, 12, 24, 72, 120, 168, 240))
        },
        "GSE113081": {
            24 * d: [x for x in mus.columns if x.startswith(f"musDay{d}_")]
            for d in (0, 7, 14)
        },
        "GSE273056": {
            24 * d: [x for x in late.columns if x.startswith(f"Day{d}-")]
            for d in (0, 3, 5, 7, 10, 12, 14)
        },
        "GSE76144": {
            0: list(intact.columns[4:]),
            24: list(intact.columns[:2]),
            96: list(intact.columns[2:4]),
        },
    }
    assert [[len(g) for g in series.values()] for series in groups.values()] == [
        [3] * 8,
        [3, 4, 4],
        [4] * 7,
        [2] * 3,
    ]
    return groups


def s2_symbols(file):
    sheet = xlrd.open_workbook(str(file)).sheet_by_index(0)
    assert sheet.name.strip() == "Table S2"

    def section(start, end):
        names = {sheet.cell_value(i, 1).strip().upper() for i in range(start - 1, end)}
        assert len(names) == end - start + 1
        return names

    return section(78, 372), section(6, 70)


def mgi_symbols(file, mgi):
    """Map the human Entrez IDs through shared mouse-human MGI homology classes."""
    sheet = xlrd.open_workbook(str(file)).sheet_by_index(0)
    classes = pd.read_csv(
        mgi, sep="\t", dtype=str, usecols=[0, 2, 3, 4], keep_default_na=False
    )
    classes.columns = ["group", "taxon", "symbol", "id"]

    def section(start, end):
        ids = {str(int(sheet.cell_value(i, 0))) for i in range(start - 1, end)}
        keys = classes.loc[(classes.taxon == "9606") & classes.id.isin(ids), "group"]
        mouse = classes.loc[
            (classes.taxon == "10090") & classes.group.isin(keys), "symbol"
        ]
        return set(mouse.str.upper())

    return section(78, 372), section(6, 70)


def shared(data, groups, model):
    d7 = {key: contrast(data[key], groups[key][168], groups[key][0]) for key in PRIMARY}
    return pd.DataFrame(dict(tumor=model, **d7)).dropna().sort_index()


def day7_summary(common, up, down, average):
    flags = common.index.str.upper()
    selected = flags.isin(up)
    other = ~flags.isin(up | down)
    features = pd.DataFrame(
        {"mean": average.reindex(common.index), "difference": common.tumor}
    )
    z = (features - features.mean()) / features.std(ddof=0)
    distance = cdist(z[selected], z[other])
    # Ten distinct neighbors within a set. Ties follow sorted symbols.
    ix = np.argsort(distance, axis=1, kind="stable")[:, :10]
    matches = np.where(other)[0][ix]
    result = dict(
        common_genes=len(common),
        s2_higher=int(selected.sum()),
        s2_lower=int(flags.isin(down).sum()),
        distinct_matched=int(np.unique(matches).size),
        matched_slots=int(matches.size),
        highest_reuse=int(np.bincount(matches.ravel()).max()),
        standardized_mean_gap=(
            z[selected].mean() - z.to_numpy()[matches].mean(axis=(0, 1))
        )
        .round(5)
        .to_dict(),
        correlation=common.corr("spearman").round(7).to_dict(),
    )
    for limit in (0, 0.5):
        above = (common[PRIMARY] > limit).all(axis=1).to_numpy()
        result[f"all_three_above_{limit}"] = {
            name: dict(
                hits=int(values.sum()),
                total=values.size,
                fraction=round(values.mean(), 7),
            )
            for name, values in [
                ("selected", above[selected]),
                ("outside_higher", above[~selected]),
                ("matched", above[matches]),
                ("matched_unique", above[np.unique(matches)]),
            ]
        }
    return result


def tumor_scores(common, tumors):
    # Higher rank means larger wound increase. Use no tumor data in ranking.
    ranks = common[PRIMARY].rank().mean(axis=1)
    out = []
    for n in [50, 100, 250, 500, 1000]:
        score = (
            tumors.loc[ranks.nlargest(n).index].mean()
            - tumors.loc[ranks.nsmallest(n).index].mean()
        )
        out.append(
            dict(
                genes_each_end=n,
                iMet_minus_iHRAS=score.iloc[:6].mean() - score.iloc[6:].mean(),
                iMet_mean=score.iloc[:6].mean(),
                iHRAS_mean=score.iloc[6:].mean(),
            )
        )
    return pd.DataFrame(out)


def time_series(data, groups, model):
    out = []
    for name, days in groups.items():
        for h, exposed in days.items():
            if h == 0:
                continue
            values = contrast(data[name], exposed, days[0])
            pair = pd.DataFrame({"tumor": model, "change": values}).dropna()
            out.append(
                dict(
                    series=name,
                    hours=h,
                    baseline_n=len(days[0]),
                    later_n=len(exposed),
                    common_genes=len(pair),
                    rho=pair.tumor.corr(pair.change, method="spearman"),
                    **values.reindex(GENES).to_dict(),
                )
            )
    assert len(out) == 17
    return pd.DataFrame(out)


def focal_values(data, groups, common, tumors):
    details = []
    for study in common.columns:
        if study == "tumor":
            x = tumors
            exposed = list(x.columns[:6])
            baseline = list(x.columns[6:])
        else:
            x = data[study]
            exposed = groups[study][168]
            baseline = groups[study][0]
        rank = common[study].rank(pct=True) * 100
        x = x.loc[GENES]
        loo = pd.DataFrame(
            {
                s: contrast(
                    x, [v for v in exposed if v != s], [v for v in baseline if v != s]
                )
                for s in exposed + baseline
            }
        )
        for gene in GENES:
            details.append(
                dict(
                    symbol=gene,
                    series=study,
                    baseline_mean=x.loc[gene, baseline].mean(),
                    comparison_mean=x.loc[gene, exposed].mean(),
                    difference=common.at[gene, study],
                    percentile=rank[gene],
                    leave_one_out_min=loo.loc[gene].min(),
                    leave_one_out_max=loo.loc[gene].max(),
                )
            )
    return pd.DataFrame(details)


def robust_directions(data, groups, common, up):
    """Minimum change over every single sample omission, keeping filters fixed."""
    lower = {}
    for key in PRIMARY:
        x = data[key].loc[common.index]
        a, b = groups[key][168], groups[key][0]
        lower[key] = pd.concat(
            [
                contrast(x, [i for i in a if i != s], [i for i in b if i != s])
                for s in a + b
            ],
            axis=1,
        ).min(axis=1)
    selected = common.index.str.upper().isin(up)
    result = {}
    for cutoff in (0, 0.5):
        flags = (pd.DataFrame(lower) > cutoff).all(axis=1)
        result[str(cutoff)] = dict(
            selected=int(flags[selected].sum()),
            outside_higher=int(flags[~selected].sum()),
            focal_genes=[gene for gene in GENES if flags[gene]],
        )
    return result


def run(inputs, matrix, s2, out, mgi=None):
    paths = {n: inputs / n for n in PATHS}
    paths["matrix.gz"] = matrix
    model_raw = geo_matrix(matrix).iloc[:, 4:]
    assert list(model_raw.columns) == [f"GSM{i}" for i in range(720430, 720442)]
    chip = annotation(paths["GPL8321_ann.gz"])
    tumors = collapse(model_raw, chip)
    model = contrast(tumors, tumors.columns[:6], tumors.columns[6:])
    skin_raw = geo_matrix(paths["GSE23006.gz"])
    # Use the same probe IDs as the tumor chips for the main skin array contrast.
    skin = collapse(skin_raw.loc[skin_raw.index.intersection(model_raw.index)], chip)
    mus = counts(paths["GSE113081.gz"])
    late = counts(paths["GSE273056.gz"])
    intact = collapse(
        geo_matrix(paths["GSE76144.gz"]), annotation(paths["GPL6246_ann.gz"])
    )
    data = dict(zip(PRIMARY + ["GSE76144"], [skin, mus, late, intact]))
    groups = sample_groups(skin, mus, late, intact)
    up, down = s2_symbols(s2)
    result = shared(data, groups, model)
    broad = time_series(data, groups, model)
    scores = tumor_scores(result, tumors)
    focus = focal_values(data, groups, result, tumors)
    alternatives = {
        "shared_probes": data,
        "full_skin_array": dict(
            data, GSE23006=collapse(skin_raw, annotation(paths["GPL1261_ann.gz"]))
        ),
        "include_spike_ins_in_library_size": dict(
            data, GSE113081=counts(paths["GSE113081.gz"], True)
        ),
    }
    summary = {
        key: day7_summary(shared(frame, groups, model), up, down, tumors.mean(axis=1))
        for key, frame in alternatives.items()
    }
    summary["robust_to_one_omission_in_each_skin_study"] = robust_directions(
        data, groups, result, up
    )
    summary["pairwise_range_17"] = [broad.rho.min(), broad.rho.max()]
    summary["reused_baselines"] = groups
    summary["input_files"] = {
        n: dict(url=BASE + PATHS[n], sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        for n, p in paths.items()
    }
    summary["input_files"]["table_s2"] = dict(
        url="https://doi.org/10.1016/j.ccr.2011.05.025",
        sha256=hashlib.sha256(s2.read_bytes()).hexdigest(),
    )
    if mgi is not None:
        up2, down2 = mgi_symbols(s2, mgi)
        summary["MGI_homology_classes"] = day7_summary(
            result, up2, down2, tumors.mean(axis=1)
        )
        summary["input_files"]["mgi.txt"] = dict(
            url="https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",
            sha256=hashlib.sha256(mgi.read_bytes()).hexdigest(),
        )
    out.mkdir(exist_ok=True, parents=True)
    for key, df in [
        ("wound_focal", focus),
        ("wound_timepoints", broad),
        ("wound_scores", scores),
    ]:
        df.to_csv(
            out / (key + ".csv"), index=False, float_format="%.8g", lineterminator="\n"
        )
    (out / "wound_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "inputs", type=Path, help="Directory of seven wound and platform downloads"
    )
    parser.add_argument(
        "matrix", type=Path, help="GSE29074 series matrix, gzip compressed"
    )
    parser.add_argument(
        "s2", type=Path, help="Scott et al. Table S2 in original XLS format"
    )
    parser.add_argument("--out", type=Path, default=Path("."))
    parser.add_argument(
        "--mgi", type=Path, help="Optional MGI HOM_MouseHumanSequence.rpt"
    )
    args = parser.parse_args()
    run(args.inputs, args.matrix, args.s2, args.out, args.mgi)
