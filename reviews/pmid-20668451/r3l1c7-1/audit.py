"""Kan et al. Rebuild the workbook scores and test the analysis choices. See README.md."""

from collections import Counter, defaultdict
import csv, json, sys, hashlib, gzip, math
from pathlib import Path
from itertools import combinations
import numpy as np
import xlrd
from scipy.special import gammaincinv
from scipy.stats import poisson, binom, false_discovery_control, t as student, norm

book, out = map(Path, sys.argv[1:3])
out.mkdir(parents=True, exist_ok=True)
w = xlrd.open_workbook(book)


def sheet(i, first=3, last=None):
    s = w.sheet_by_index(i)
    return {j: s.row_values(j - 1) for j in range(first, (last or s.nrows) + 1)}


def save(name, rows):
    with (out / (name + ".csv")).open("w", encoding="utf8", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def numeric(v):
    return isinstance(v, (float, int))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


result = dict(workbook=digest(book))


def report():
    (out / "summary.json").write_text(
        json.dumps(
            result,
            indent=2,
            sort_keys=True,
            ensure_ascii=False,
            default=lambda x: x.item(),
            allow_nan=False,
        )
        + "\n",
        encoding="utf8",
        newline="\n",
    )


s1 = sheet(1)
s2 = sheet(2)
s3 = sheet(3)
s4a = sheet(4)
s4b = sheet(5)
s4c = sheet(6, 3, 808)
s5 = sheet(8, 3, 17693)
s6a = sheet(9, 29, 78)
s6b = sheet(10)
s6c = sheet(11)
s7a = sheet(12)
s7b = sheet(13, 4)
s8 = sheet(14)
s9 = sheet(15)
s10a = sheet(16)
s10b = sheet(17)


def groups(s):
    yield s
    if " (" in s:
        yield s.split(" (")[0]
    yield "Total"


sq = "Lung Cancer (Carcinoma Squamous Cell)"
ad = "Lung Cancer (Adenocarcinoma)"
sm = "Lung Cancer (Carcinoma Small Cell)"
cases = {r[0]: r for r in s1.values()}
cohort = defaultdict(set)
for c, r in cases.items():
    for d in groups(r[1]):
        cohort[d].add(c)
cgh = {c for c, r in cases.items() if r[7] == "Y"}
panel = {r[1] for r in s2.values()}
obs = defaultdict(list)
ind = Counter()
sites = defaultdict(list)
for row, r in s3.items():
    assert cases[r[14]][1] == r[15]
    if r[3] != "protein-altering":
        continue
    ind[r[14]] += 1
    for d in groups(r[15]):
        obs[r[1], d].append(r[14])
        sites[r[1], d].append(r[12])
rids = list(s5)
G = np.array([v[1] for v in s5.values()])
D = np.array([v[2] for v in s5.values()])
K = np.array([v[5] for v in s5.values()], dtype=int)
P = np.array([v[12] for v in s5.values()])
S = np.array([v[16] for v in s5.values()])
A = K > 0
idx = defaultdict(list)
freq = []
exceptions = []
for j, (i, r) in enumerate(s5.items()):
    g, d = r[1:3]
    idx[g].append(j)
    v = obs[g, d]
    assert 0 < r[3] <= len(cohort[d]), i
    if len(cohort[d]) != r[3]:
        exceptions.append(
            dict(
                row=i,
                gene=g,
                group=d,
                nominal=len(cohort[d]),
                denominator=int(r[3]),
                events=int(r[5]),
            )
        )
    assert (len(v), len(set(v))) == (r[5], r[6]), i
    if abs(len(set(v)) / r[3] - r[9]) > 0.00000501:
        freq.append(
            dict(
                s5_row=i,
                gene=g,
                group=d,
                samples=int(r[3]),
                hit_tumors=len(set(v)),
                listed=r[9],
                recount=len(set(v)) / r[3],
                p=r[12],
                score=r[16],
            )
        )
assert set(zip(G, D)) >= set(k for k, v in obs.items() if v)
assert len(set(zip(G, D))) == len(s5)
save("frequency_checks", freq)
save("reduced_denominators", exceptions)
result["events"] = dict(
    samples=len(cases),
    panel=len(panel),
    types=Counter(r[3] for r in s3.values()),
    affected=len(ind),
    S1_total=sum(r[4] for r in cases.values()),
    S1_conflicts=[
        dict(S1_row=i, listed=r[4], events=ind[r[0]])
        for i, r in s1.items()
        if ind[r[0]] != r[4]
    ],
    S5_genes=len(idx),
    panel_only=sorted(panel - idx.keys()),
    S5_only=sorted(idx.keys() - panel),
    frequency_conflicts=len(freq),
    CGH_flags=len(cgh),
    measured_rows=len(P),
    zero_hit_rows=int(sum(~A)),
    zero_hit_min_N=min(r[3] for r in s5.values() if r[5] == 0),
    zero_tail_rows=sum(P == 0),
)


def bh(p, m=None):
    # Calculate via reverse cumulative minima. Test separately against SciPy.
    order = np.argsort(p, kind="stable")
    size = len(p) if m is None else m
    adjusted = np.empty(len(p))
    z = p[order] * size / np.arange(1, len(p) + 1)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(z[::-1])[::-1])
    padded = np.r_[p, np.ones(size - len(p))]
    assert np.allclose(
        adjusted, false_discovery_control(padded)[: len(p)], rtol=1e-12, atol=1e-15
    )
    return adjusted


def scores(q):
    return np.round(-np.log10(np.maximum(q, 1e-16)), 2)


def conditional(p, k):
    # For k=1 the selected test is identically 1. Use the limit at p=0 and k>1.
    lam = gammaincinv(k, p)
    assert np.allclose(poisson.sf(k - 1, lam), p, rtol=1e-8, atol=1e-14)
    z = np.divide(p, -np.expm1(-lam), out=np.zeros_like(p), where=lam > 0)
    z[k == 1] = 1
    return np.minimum(z, 1)


def put(v):
    x = np.ones(len(P))
    x[A] = v
    return x


grid = len(idx) * len(set(D))
small = put(bh(P[A]))
full = bh(P)
pad = bh(P, grid)
cp = put(conditional(P[A], K[A]))
cond = put(bh(cp[A]))
published = S >= 1
assert np.array_equal(scores(small), S)
assert (P[~A] == 1).all() and (S[~A] == 0).all()
assert set(G[published]) == {r[1] for r in s5.values() if r[18] == "Y"}


def tally(mask):
    return dict(rows=int(mask.sum()), genes=len(set(G[mask])))


decisions = dict(
    display=published,
    unrounded=small <= 0.1,
    all_printed=full <= 0.1,
    padded=pad <= 0.1,
    conditional=cond <= 0.1,
)
summary = {k: tally(v) for k, v in decisions.items()}
names = sorted(idx)
gene_p = np.array([min(1, min(P[idx[g]]) * len(set(D))) for g in names])
gene_q = dict(zip(names, bh(gene_p)))
summary["gene_Bonferroni_BH"] = sum(v <= 0.1 for v in gene_q.values())
for e in [1e-9]:
    p2 = np.where(P == 0, e, P)
    summary["flags_changed_replacing_zero"] = {
        "full": int(sum((bh(p2) <= 0.1) != (full <= 0.1))),
        "conditional": int(
            sum((bh(conditional(p2[A], K[A])) <= 0.1) != (cond[A] <= 0.1))
        ),
    }
summary.update(
    multiplier=len(P) / int(A.sum()),
    grid=grid,
    threshold=0.1,
    all_null_example=1 - 0.995**1470,
    rounding_only_genes=sorted(set(G[published]) - set(G[small <= 0.1])),
    passed_full=sorted(set(G[full <= 0.1])),
    passed_conditional=sorted(set(G[cond <= 0.1])),
    passed_gene=sorted(g for g, v in gene_q.items() if v <= 0.1),
)
result["BH"] = summary
gene_records = []
for g in sorted(set(G[published])):
    ii = idx[g]
    j = min(ii, key=lambda j: P[j])
    gene_records.append(
        dict(
            gene=g,
            best_p_row=rids[j],
            group=D[j],
            events=K[j],
            N=int(s5[rids[j]][3]),
            raw=P[j],
            published=S[j],
            positive_BH=small[j],
            all_BH=full[j],
            min_conditional_BH=min(cond[ii]),
            gene_BH=gene_q[g],
            rounding_only=int(min(small[ii]) > 0.1),
            survives_all=int(min(full[ii]) <= 0.1),
        )
    )
save("flagged_genes", gene_records)


def all_rows():
    rows = []
    for j, i in enumerate(rids):
        rows.append(
            dict(
                s5_row=i,
                gene=G[j],
                group=D[j],
                p=P[j],
                q_positive=small[j],
                q_all=full[j],
                p_conditional=cp[j] if A[j] else "",
                q_conditional=cond[j] if A[j] else "",
                q_padded=pad[j],
                score=S[j],
            )
        )
    save("all_rows", rows)


if "--all" in sys.argv:
    all_rows()
outgroup = []
for d in sorted(set(D)):
    b = D == d
    outgroup.append(
        dict(
            group=d,
            n_tumors=len(cohort[d]),
            CGH_label=len(cohort[d] & cgh),
            rows=sum(b),
            positive=sum(b & A),
            **{k: sum(v & b) for k, v in decisions.items()},
            separate_group_BH=sum(bh(P[b]) <= 0.1),
            within_group_1470=sum(bh(P[b], len(idx)) <= 0.1),
        )
    )
save("families", outgroup)
result["BH"]["single_hits"] = {k: tally(v & (K == 1)) for k, v in decisions.items()}
result["BH"]["all_single_genes"] = sorted(
    g for g in set(G[published]) if all(K[j] == 1 for j in idx[g] if published[j])
)
result["BH"]["IL1A"] = dict(
    rank=1 + int(sum(P < s5[16194][12])),
    q_pos=small[16194 - 3],
    q_all=full[16194 - 3],
    p_cond=cp[16194 - 3],
)


# Audit the other 35 separately from the mutation-only tests.
published_genes = set(G[published])
hits = {r[1] for r in s5.values() if r[19] == "Y"}
additional = hits - published_genes
C = np.array([r[17] if numeric(r[17]) else -1 for r in s5.values()])
eligible = C >= 0


def qualifying(cut=0.7, mutation=S, combined=C, same=False):
    if same:
        return set(G[(mutation >= cut) & (combined >= 1)])
    return set(G[(mutation >= cut) & (combined >= 0)]) & set(G[combined >= 1])


assert qualifying() - published_genes == additional
strata = []
for g in sorted(additional):
    js = [j for j in idx[g] if eligible[j]]
    best = max(js, key=lambda j: S[j])
    joint = max(js, key=lambda j: C[j])
    strata.append(
        dict(
            gene=g,
            mutation_max=S[best],
            example_mutation_group=D[best],
            mutation_row=rids[best],
            combined_max=C[joint],
            example_combined_group=D[joint],
            combined_row=rids[joint],
            same_group=int(any(S[j] >= 0.7 and C[j] >= 1 for j in js)),
            any_combined_pass_with_hit=int(any(K[j] > 0 and C[j] >= 1 for j in js)),
            best_full_mutation_q=min(full[js]),
            survives_full_mutation_gate=int(min(full[js]) <= 10 ** (-0.7)),
        )
    )
save("additional_35", strata)
result["selection35"] = dict(
    N=len(additional),
    any_combined_score_at_least_one=len(set(G[C >= 1])),
    mutation_threshold_grid={
        str(c): len(qualifying(c) - published_genes) for c in [0.69, 0.70, 0.71]
    },
    both_same_group=len(qualifying(same=True) & additional),
    no_combined_pass_has_hit=sorted(additional - set(G[(K > 0) & (C >= 1)])),
    full_gate_only=sum(z["survives_full_mutation_gate"] for z in strata),
    missing_combined_groups=sorted(set(D[~eligible])),
    combined_zeros=int(sum(C == 0)),
)
# Compare equal inputs within groups. Five decimals cannot explain different answers for identical inputs.
bg = {r[0]: r[1:] for r in s10b.values()}
copychecks = []
examples = []
for label, j in [("gain", 0), ("loss", 1), ("either", 2)]:
    ids = [
        i
        for i, r in s5.items()
        if r[2] in bg
        and r[4] > 0
        and numeric(r[7])
        and numeric(r[8])
        and numeric(r[13 + j])
    ]
    values = [s5[i] for i in ids]
    ks = [int(r[j + 7] if j < 2 else r[7] + r[8]) for r in values]
    ns = [int(r[4]) for r in values]
    assert all(0 <= k <= n for k, n in zip(ks, ns))
    rates = [bg[r[2]][1 + j] for r in values]
    est = binom.sf(np.asarray(ks) - 1, ns, rates)
    printed = np.array([r[13 + j] for r in values])
    gr = defaultdict(set)
    for i, r, n, k, p, y, rate in zip(ids, values, ns, ks, printed, est, rates):
        gr[r[2], n, k].add(p)
        if r[2] == "Breast Cancer" and r[7] == 5 and r[8] == 2:
            examples.append(
                dict(
                    column=label,
                    row=i,
                    gene=r[1],
                    N=n,
                    gains=5,
                    losses=2,
                    S10b_rate=rate,
                    S5_printed=p,
                    binomial=y,
                )
            )
    err = abs(printed - est) > 0.00000501
    copychecks.append(
        dict(
            test=label,
            N=len(ids),
            nonzero_counts=sum(v > 0 for v in ks),
            different=int(err.sum()),
            input_groups=len(gr),
            groups_with_more_than_one_result=sum(len(z) > 1 for z in gr.values()),
        )
    )
result["copy"] = copychecks
save("matched_copy_inputs", examples)


# Supplementary S4a has one row per annotation. S4c lists predictions and pathways by gene.
def votes(r):
    return [int(r[k] in ("Y", 1)) for k in range(11, 16)]


assert len({r[1] for r in s4c.values()}) == len(s4c)
rows4 = defaultdict(list)
unique = {}
for i, r in s4a.items():
    assert sum(votes(r)) == r[16] and (r[2] == "Y") == (r[1] in published_genes)
    key = r[1], r[3], r[4]
    rows4[r[1]].append(r)
    unique.setdefault(key, []).append(r)
assert all(len(set(v[16] >= 3 for v in rs)) == 1 for rs in unique.values())
checks = []
columns = Counter()


def pattern(t):
    return [int(t[16] >= 1), int(t[16] >= 3), int(t[16] == 5)] + votes(t)


for i, r in s4c.items():
    g = r[1]
    rows = rows4[g]
    n = max(1, len(r[17].split(",")))
    var = [v[0] for k, v in unique.items() if k[0] == g]
    assert len(var) == r[8]
    m = sum(q[16] >= 3 for q in var)
    printed = int(r[10])
    raw = np.array([pattern(t) for t in rows]).sum(0)
    for col, x in enumerate(raw):
        if n * x == r[9 + col]:
            columns[w.sheet_by_index(6).cell_value(1, 9 + col)] += 1
    checks.append(
        dict(
            row=i,
            gene=g,
            listed_paths=len(r[17].split(",")) if r[17] else 0,
            variants=len(var),
            annotations=len(rows),
            unique_majority=m,
            printed_majority=printed,
            unique_times_paths=m * n,
            annotations_times_paths=int(raw[1]) * n,
            S4c_mut_flag=r[2],
            S5_mut_flag="Y" if g in published_genes else "N",
            S4c_alt_flag=r[3],
            S5_alt_flag="Y" if g in hits else "N",
        )
    )
save("prediction_counts", checks)
m4 = [x for x in checks if x["listed_paths"] > 1 and x["unique_majority"] > 0]
result["predictions"] = dict(
    annotations=len(s4a),
    variants=len(unique),
    exact_annotation_rule=columns,
    unique_majority=sum(q["unique_majority"] for q in checks),
    printed_majority=sum(q["printed_majority"] for q in checks),
    more_calls_than_variants=sum(z["printed_majority"] > z["variants"] for z in checks),
    multi_path_positive=len(m4),
    multi_path_match=sum(z["unique_times_paths"] == z["printed_majority"] for z in m4),
    exceptions_unique=[
        z["gene"] for z in checks if z["unique_times_paths"] != z["printed_majority"]
    ],
    S5_mut_differences=[
        z["gene"] for z in checks if z["S4c_mut_flag"] != z["S5_mut_flag"]
    ],
    S5_mut_differences_has_paths=[
        z["gene"]
        for z in checks
        if z["S4c_mut_flag"] != z["S5_mut_flag"] and z["listed_paths"]
    ],
    S5_alt_differences=[
        z["gene"] for z in checks if z["S4c_alt_flag"] != z["S5_alt_flag"]
    ],
)


# Check pathway numerators against events and distinct samples. Do not substitute CGH labels for membership.
classes = {
    name.replace("Cell Cycle", "CELL_CYCLE").replace("DUBS", "DUBs"): {
        q[1] for q in s2.values() if q[k] == 1
    }
    for k, name in enumerate(w.sheet_by_index(2).row_values(1))
    if k >= 3
}
paths = []
other = []
p7b = {}
for row, r in s7b.items():
    p7b[r[0].strip().replace("All Cancers", "Total")] = r
for i, r in s7a.items():
    path, d = r[:2]
    entry = dict(
        row=i,
        pathway=path,
        group=d,
        printed_numerator=int(r[4]),
        denominator=int(r[3]),
        printed_rate=r[8],
        above_one=int(r[8] > 1),
    )
    assert abs(r[4] / r[3] - r[8]) < 0.00000501
    if path in classes:
        members = classes[path]
        events = [c for g in members for c in obs[g, d]]
        entry.update(
            panel_members=len(members),
            listed_genes=int(r[2]),
            events=len(events),
            tumors=len(set(events)),
            N=len(cohort[d]),
            tumor_fraction=len(set(events)) / len(cohort[d]),
            S1_flagged_hits=len(set(events) & cgh),
            S1_flagged=len(cohort[d] & cgh),
        )
        paths.append(entry)
    else:
        other.append(entry)
save("pathways", paths)
result["S7"] = dict(
    rows=len(s7a),
    above_one=sum(x[8] > 1 for x in s7a.values()),
    denominators_match_S10b=sum(bg[x[1]][0] == x[3] for x in s7a.values()),
    testable=len(paths),
    match_event=sum(e["events"] == e["printed_numerator"] for e in paths),
    match_distinct=sum(e["tumors"] == e["printed_numerator"] for e in paths),
    gene_count_differences=[
        e["row"] for e in paths if e["listed_genes"] != e["panel_members"]
    ],
    other_only=sorted(set(e["pathway"] for e in other)),
    GPCR_S7b={d: dict(n=r[1], percent=r[2]) for d, r in p7b.items()},
)
class_summary = []
for i, r in s4b.items():
    if r[0] not in classes:
        continue
    v = [q for q in s4a.values() if q[1] in classes[r[0]]]
    z = (
        [len(classes[r[0]]), len(set(q[1] for q in v)), len(v)]
        + [sum(votes(q)[j] for q in v) for j in range(5)]
        + [sum(q[16] >= cut for q in v) for cut in [1, 3, 5]]
    )
    class_summary.append(
        dict(
            row=i,
            pathway=r[0],
            listed_majority=r[10],
            row_majority=z[-2],
            mismatching_columns=" ".join(
                str(i + 2) for i, (a, b) in enumerate(zip(z, r[1:])) if a != b
            ),
        )
    )
save("S4b", class_summary)
# Follow-up screen and links across other sheets.
new = {r[1] for r in s6a.values()}
assert not new & set(cases) and {r[13] for r in s6b.values()} <= new
rec = []
for i, r in s6c.items():
    g = r[2]
    v = set(obs[g, sq])
    u = {q[13] for q in s6b.values() if q[1] == g}
    freq = [
        len(v) / len(cohort[sq]),
        len(u) / len(new),
        (len(v) + len(u)) / (len(cohort[sq]) + len(new)),
    ]
    j = next(j for j in idx[g] if D[j] == sq)
    rec.append(
        dict(
            row=i,
            gene=g,
            original_score=S[j],
            original_pass=int(published[j]),
            all_pass=int(full[j] <= 0.10),
            original_hit_tumors=len(v),
            new_hit_tumors=len(u),
            original_events=len(obs[g, sq]),
            new_events=sum(q[1] == g for q in s6b.values()),
            shared_protein_labels=" ".join(
                sorted(set(sites[g, sq]) & {q[10] for q in s6b.values() if q[1] == g})
            ),
            matching_columns=sum(abs(a - b) < 0.00050001 for a, b in zip(freq, r[3:])),
        )
    )
save("followup", rec)
result["followup"] = dict(
    new_tumors=len(new),
    id_overlap=len(new & set(cases)),
    events=len(s6b),
    matching=sum(r["matching_columns"] for r in rec),
    new_positives=sum(r["new_hit_tumors"] > 0 for r in rec),
    groups={
        x: {
            "tested": sum(r["original_pass"] == x for r in rec),
            "recurs": sum(
                r["original_pass"] == x and r["new_hit_tumors"] > 0 for r in rec
            ),
        }
        for x in [0, 1]
    },
    AGTRL1_new=[r[10] for r in s6b.values() if r[1] == "AGTRL1"],
    AGTRL1_old=sites["AGTRL1", sq],
    new_genes_match=sorted(q[2] for q in sheet(9, 5, 22).values())
    == sorted(r["gene"] for r in rec),
)
result["S8"] = {
    "samples_matched": sum(
        len({x[14] for x in s3.values() if (x[1], x[11]) == (r[1], r[2])}) == r[5]
        for r in s8.values()
        if numeric(r[0])
    ),
    "rows": sum(numeric(r[0]) for r in s8.values()),
}
lookup = {(r[1], r[2]): r for r in s5.values()}
result["S9"] = dict(
    rows=len(s9),
    match_count=sum(lookup[q[1], q[2]][5] == q[3] for q in s9.values()),
    match_score=sum(lookup[q[1], q[2]][16] == q[4] for q in s9.values()),
    flagged=sum(q[8] == "Y" for q in s9.values()),
)
result["S10a"] = dict(
    groups=len(s10a),
    contexts=len(next(iter(s10a.values()))) - 1,
    all_S5_groups_covered={r[0] for r in s10a.values()} == set(D),
)

outside = [r for r in s9.values() if r[7] == "N"]
q_by_pair = dict(zip(zip(G, D), full))
result["S9"].update(
    outside=len(outside),
    outside_genes=len({r[1] for r in outside}),
    outside_pass=sorted(r[1] for r in outside if r[4] >= 1),
    outside_pass_all=sorted(r[1] for r in outside if q_by_pair[r[1], r[2]] <= 0.1),
)
assert all(r[2] == ad for r in outside)


# Cross-check group denominators against the public GEO header, not signal values.
geo_path = Path(sys.argv[3])
geo = set()
with gzip.open(geo_path, "rt", encoding="utf8") as f:
    for line in f:
        if line.startswith("!Sample_characteristics_ch1") and '"sourceID: ' in line:
            fields = next(csv.reader([line], delimiter="\t"))[1:]
            geo = {int(z.removeprefix("sourceID: ")) for z in fields}
            break
assert geo and len(geo) == len(fields)
gpcr = classes["GPCR"]
joins = []
for d in bg:
    matched = cohort[d] & geo
    events = [c for g in gpcr for c in obs[g, d] if c in matched]
    joins.append(
        dict(
            group=d,
            S1_tumors=len(cohort[d]),
            S1_array_flags=len(cohort[d] & cgh),
            GEO_matches=len(matched),
            S7b_N=p7b[d][1],
            events_in_matches=len(events),
            hit_tumors=len(set(events)),
            GEO_percent=100 * len(set(events)) / len(matched) if matched else "",
            S7b_percent=p7b[d][2],
        )
    )
save("geo_overlap", joins)
result["GEO"] = dict(
    sha256=digest(geo_path),
    source_IDs=len(geo),
    overlap=len(geo & cases.keys()),
    overlap_unflagged=len((geo & cases.keys()) - cgh),
    adeno_rows=[
        dict(S1=i, match=r[0] in geo, events=sum(obs[g, ad].count(r[0]) for g in gpcr))
        for i, r in s1.items()
        if r[0] in cohort[ad] & cgh
    ],
)
# Test the exact rank-sum fallback in the 2016 registered report. No biological raw observations are inferred.
rank = Counter(sum(z) - 6 for z in combinations(range(1, 7), 3))
tails = [
    min(
        1,
        2
        * min(
            sum(v for j, v in rank.items() if j <= u),
            sum(v for j, v in rank.items() if j >= u),
        )
        / sum(rank.values()),
    )
    for u in rank
]
result["replication"] = dict(
    U_counts={str(k): v for k, v in rank.items()},
    min_two_sided=min(tails),
    n_rejecting_U=sum(p <= 0.05 for p in tails),
    min_one_sided=1 / sum(rank.values()),
    gaussian_no_cc=2 * norm.sf(4.5 / math.sqrt(5.25)),
    gaussian_with_cc=2 * norm.sf(4 / math.sqrt(5.25)),
    t_rounded=5.29,
    p_from_t=2 * student.sf(5.29, 4),
    original_mean_ratio=201.5 / 113.5,
    gene_status={
        g: dict(
            peak_mutation_score=max(S[idx[g]]),
            mut_flag=g in published_genes,
            combined_flag=g in hits,
        )
        for g in ["GNAO1", "MAP2K4"]
    },
    GNAO1_R243H_S3=[i for i, r in s3.items() if r[1] == "GNAO1" and r[12] == "243R>H"],
)
# Distinct representations of a functional prediction should not be conflated.
weighted = []
for col, gs in [
    ("mutation", published_genes),
    ("alteration", hits),
    ("all_printed", set(G[full <= 0.1])),
]:
    for pos in [False, True]:
        vs = [v[0] for k, v in unique.items() if (k[0] in gs) == pos]
        for weight in [False, True]:

            def wt(q):
                return int(q[5]) if weight else 1

            weighted.append(
                dict(
                    list=col,
                    significant=int(pos),
                    unit="S4a sample_count" if weight else "distinct variant",
                    n=sum(wt(q) for q in vs),
                    majority_positive=sum(wt(q) for q in vs if q[16] >= 3),
                )
            )
save("majority_sensitivity", weighted)

# Derive checks from the printed data without claiming access to historical code.
assert result["BH"]["display"] == {"rows": 149, "genes": 77}
assert result["selection35"]["N"] == 35
assert result["S7"]["denominators_match_S10b"] == 242
assert result["S7"]["match_event"] == result["S7"]["testable"] == 231
assert result["followup"]["matching"] == 54 and result["S10a"]["all_S5_groups_covered"]
report()

# Stress one gene at a time, without claiming that its actual rate is higher.
# Each scenario replaces only that gene's tails and reruns BH on the printed family.
sensitivity = []
for gene in sorted(set(G[full <= 0.1])):
    loc = np.array(idx[gene])
    use = loc[A[loc]]
    if any(P[use] == 0):
        sensitivity.append(
            dict(
                gene=gene,
                scale=1,
                minimum_q=min(full[loc]),
                passes=int(min(full[loc]) <= 0.1),
                note="Zero tail in S5. Rate scaling omitted.",
            )
        )
        continue
    mu = gammaincinv(K[use], P[use])
    assert np.all(np.isfinite(mu))
    for factor in (1, 1.1, 1.25, 1.5, 2, 3, 4):
        changed = P.copy()
        changed[use] = poisson.sf(K[use] - 1, mu * factor)
        gene_min = min(bh(changed)[loc])
        if factor == 1:
            assert math.isclose(gene_min, min(full[loc]), rel_tol=1e-9)
        sensitivity.append(
            dict(
                gene=gene,
                scale=factor,
                minimum_q=gene_min,
                passes=int(gene_min <= 0.1),
                note="",
            )
        )
save("rate_sensitivity", sensitivity)
