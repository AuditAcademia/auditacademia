"""Reconcile published specimen labels, event lists, burdens and validations."""

import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import openpyxl
from scipy.stats import binomtest, fisher_exact

from audit import inputs, save, workbook

out = Path(sys.argv[3])
book = openpyxl.load_workbook(workbook(sys.argv[1]), read_only=True, data_only=True)
file = inputs(
    sys.argv[2], "8de11e3573dda36db0c97d435e33d2aa773a536e6dc75091b9e587036a8e7841"
)


def table(s, first=6):
    return list(book["TABLE S" + s].iter_rows(min_row=first, values_only=True))


clinical = {r[0]: r[4] for r in table("1A")}
groups = {
    r[0]: ("Culture" if r[3].startswith("Cells:") else r[4])
    for r in table("1B")
    if r[1] == "Tumor"
}
aliases = {
    "MEL-JWCI-14": "JWCI-WGS-14",
    "MEL-JWCI-27": "JWCI-WGS-27",
    "Mel-BRAFi-03": "Mel.BRAFi.03",
    "Mel_BRAFi_02_PRE": "Mel.BRAFi.02",
}
s2 = table("2", 11)
mapping = {
    x: x if x in groups else aliases.get(x, x.removeprefix("MEL-")) for x in s2[0][1:]
}
assert len(mapping) == 121 and set(mapping.values()) == set(groups) == set(clinical)


def key(r):
    return (r[13].removesuffix("-Tumor"), str(r[2]), int(r[3]), int(r[4]), r[8], r[10])


reviewed = {key(r): i for i, r in enumerate(table("4B", 7), 7)}
assays = {
    (r[0], str(r[2]), r[3], r[4], r[10], r[14]): (i, r)
    for i, r in enumerate(table("6", 7), 7)
}
assert len(reviewed) == 378 and len(assays) == 310
s11 = {r[0]: r for r in table("11")[:653]}
lof = {"Nonsense_Mutation", "Frame_Shift_Ins", "Frame_Shift_Del", "Splice_Site"}
coding = lof | {
    "In_Frame_Ins",
    "In_Frame_Del",
    "Missense_Mutation",
    "Silent",
    "Nonstop_Mutation",
    "Translation_Start_Site",
}
hot = {"RAC1": "p.P29S", "STK19": "p.D89N", "PPP6C": "p.R264C"}
by_sample = defaultdict(Counter)
direct = defaultdict(set)
single = defaultdict(set)
direct_total = defaultdict(Counter)
tp53 = defaultdict(set)
track = []
bygroup = defaultdict(Counter)
hot_samples = []
seen = set()
checked = set()
sexons = Counter()
nf1 = set()
nflof = set()
braf = set()
nras = set()
vafs = []
counts = Counter()
codons = {}
with file.open(encoding="utf-8") as handle:
    rows = csv.reader(handle, delimiter="\t")
    assert next(rows)[0].startswith("## Oncotator")
    assert next(rows)[23] == "Protein_Change"
    for i, r in enumerate(rows, 3):
        g, cl, typ, tx, aa = r[0], r[6], r[7], r[17], r[23]
        k = key(r)
        sid = k[0]
        label = mapping[sid]
        group = groups[label]
        row = by_sample[sid]
        indel = typ in ("INS", "DEL")
        a6, assay = assays.get(k, ("", None))
        som = assay[-1] if assay else ""
        counts["S4A_platform_" + r[15]] += 1
        if assay:
            assert k not in seen and assay[1] == g and assay[-2] == "YES"
            assert som == "YES" or assay[12:14] == ("NA", "NA")
            seen.add(k)
            counts["somatic_" + som] += 1
            vafs.append(float(r[25]))
            counts["S6_" + cl] += 1
        if k in reviewed:
            assert k not in checked and indel
            checked.add(k)
        if cl in coding:
            if indel:
                row["indels"] += 1
            else:
                row["subs"] += 1
                row["non"] += int(cl != "Silent")
                row["below"] += int(float(r[25]) < 0.2)
                if typ == "SNP":
                    row["snp"] += 1
                    row["ct"] += int((k[4], k[5]) in [("C", "T"), ("G", "A")])
                if (k[4], k[5]) in [("CC", "TT"), ("GG", "AA")]:
                    row["cc"] += 1
        if indel and k not in reviewed:
            continue
        if cl in coding - {"Silent"}:
            sexons[g] += 1
            if g == "NF1":
                nf1.add(sid)
                if cl in lof:
                    nflof.add(sid)
            if g == "BRAF" and aa in {"p.V600E", "p.V600K", "p.V600R", "p.K601E"}:
                braf.add(sid)
            if g == "NRAS" and aa in {"p.Q61R", "p.Q61K", "p.Q61L", "p.G12D"}:
                nras.add(sid)
        same = g in s11 and s11[g][1] == tx
        if same:
            direct_total[g][typ] += 1
            if cl in lof:
                direct[g].add(sid)
                if typ == "SNP":
                    single[g].add(sid)
        if g == "TP53" and cl in lof:
            tp53[typ].add(sid)
        highlight = hot.get(g) == aa
        if highlight:
            hot_samples.append(sid)
            bygroup[group][g] += 1
            counts["primary_" + str(clinical[label])] += 1
            assert typ == "SNP" and (r[8], r[10]) in [("C", "T"), ("G", "A")]
            codons.setdefault(g, set()).add(tuple(r[22].split(")")[-1].split(">")))
        if (
            (same and cl in lof and g in ["CDKN2A", "ARID2"])
            or highlight
            or g == "STK19"
        ):
            track.append(
                [
                    g,
                    i,
                    label,
                    group,
                    k[1],
                    k[2],
                    typ,
                    cl,
                    aa,
                    tx,
                    reviewed.get(k, ""),
                    a6,
                    som,
                    int("uc011dow.1" in r[24]) if g == "STK19" else "",
                ]
            )
assert i == 239286 and seen == set(assays) and checked == set(reviewed)
assert min(vafs) >= 0.2 and len({x[0] for x in seen}) == 107
assert by_sample.keys() == mapping.keys()
save(
    out,
    "events",
    "gene S4A_line S1_code material chr start type class protein main_transcript S4B_row S6_row S6_somatic STK19_S5_in_alt",
    sorted(track),
)
check = []
for i, (g, r) in enumerate(s11.items(), 6):
    if len(direct[g]) > r[6] or g == "ARID2":
        check.append(
            [
                g,
                i,
                r[1],
                sum(direct_total[g].values()),
                direct_total[g]["SNP"],
                r[4],
                len(direct[g]),
                len(single[g]),
                r[6],
            ]
        )
save(
    out,
    "burdens",
    "gene row transcript S4_records S4_SNP S11_total S4_LoF_samples SNP_LoF S11_LoF",
    check,
)
for g in ["CDKN2A", "ARID2", "STK19"]:
    print(g, Counter((x[6], x[7], x[12]) for x in track if x[0] == g))
print(
    "TP53 across primary transcript labels",
    len(set.union(*tp53.values())),
    len(tp53["SNP"]),
)
for r in table("4B", 7):
    counts["S4B_platform_" + r[15]] += 1
save(
    out,
    "validation",
    "measure count",
    sorted(
        list(counts.items())
        + [
            ("distinct_assays", len(assays)),
            ("sample_pairs", len({x[0] for x in seen})),
            ("min_allele_fraction", min(vafs)),
        ]
    ),
)
print(
    "S6",
    counts,
    "min fraction",
    min(vafs),
    "S12",
    len(braf),
    len(nras),
    len(braf & nras),
)
print("S11 gaps", len(check) - 1, check[:2])


def summarize(group, samples):
    rows = [by_sample[s] for s in samples]
    ALL = sum(rows, Counter())
    snv = [100 * x["ct"] / x["snp"] for x in rows]
    all_sub = [100 * x["ct"] / x["subs"] for x in rows]
    hotcounts = sum(bygroup.values(), Counter()) if group == "All" else bygroup[group]
    return [
        group,
        len(rows),
        *(hotcounts[g] for g in hot),
        ALL["ct"],
        ALL["subs"],
        ALL["cc"],
        sum(x["cc"] > 0 for x in rows),
        ALL["indels"],
        ALL["below"],
        round(median(snv), 4),
        round(median(all_sub), 4),
    ]


for j, s in enumerate(s2[0][1:], 1):
    row = by_sample[s]
    observed = [row["subs"], row["non"], row["indels"], 100 * row["ct"] // row["subs"]]
    assert observed == [s2[m][j] for m in (7, 8, 9, 10)], (
        s,
        observed,
        [s2[m][j] for m in (7, 8, 9, 10)],
    )
assert len(set(hot_samples)) == len(hot_samples) == 14
summary = [
    summarize(group, [s for s, name in mapping.items() if groups[name] == group])
    for group in sorted(set(groups.values()))
]
summary.append(summarize("All", list(mapping)))
save(
    out,
    "materials",
    "source samples RAC1_P29S PPP6C_R264C STK19_D89N CT_or_GA exon_subs doublets samples_doublet exon_indels subs_below_20pct median_snp_pct median_all_sub_pct",
    summary,
)
print(summary, "illustrative probability", math.comb(106, 14) / math.comb(121, 14))
print(
    "silent",
    sum(x["subs"] - x["non"] for x in by_sample.values()),
    "BRAF",
    sexons["BRAF"],
)
assert sexons["BRAF"] == 80
# Enumerate one-base neighbors using the standard nuclear code.
targets = {
    "RAC1": {"TCT", "TCC", "TCA", "TCG", "AGT", "AGC"},
    "PPP6C": {"TGT", "TGC"},
    "STK19": {"AAT", "AAC"},
}
routes = []
for g, targets_g in targets.items():
    ((ref, alt),) = codons[g]
    neighbors = {
        ref[:j] + x + ref[j + 1 :] for j in range(3) for x in "ACGT" if x != ref[j]
    }
    assert len(neighbors) == 9 and neighbors & targets_g == {alt}
    routes.append([g, hot[g], ref, alt, len(neighbors), len(neighbors & targets_g)])
save(out, "routes", "gene label codon observed neighbors matching", routes)
s8 = [r for r in table("8", 11) if r[1]]
s10 = table("10", 8)
patients = defaultdict(set)
tumors = defaultdict(list)
for i, r in enumerate(s10, 8):
    patients[r[0]].add(r[10])
    tumors[r[:9]].append((i, r[10], r[12]))
conflicts = [(k, v) for k, v in tumors.items() if len({r[1] for r in v}) > 1]
assert len(conflicts) == 1
print(
    "S10",
    len(s10),
    len({r[2] for r in s10}),
    len(patients),
    len(s10) - len(set(s10)),
    conflicts,
)
print("Patient IDs with both", sorted(x for x, v in patients.items() if len(v) > 1))
save(
    out,
    "discordance",
    "patient tumor sample chr position row tumor_call somatic",
    [
        [k[0], k[1], k[2], k[4], k[5], i, call, status]
        for k, values in conflicts
        for i, call, status in values
    ],
)
extension = []
for g, aa in hot.items():
    data = [r for r in s8 if r[1] == g]
    assert len({r[0] for r in data}) == len(data)
    pos = [r for r in data if r[11] == "Yes"]
    assert all(r[13] == aa for r in pos)
    if g == "STK19":
        assert all(r[8] == r[10] == "G/A" and r[7] == r[9] == "NA" for r in pos)
    discovery = [r for r in track if r[0] == g and r[8] == aa]
    overlap = sorted({r[0] for r in data} & set(groups))
    assert not {r[0] for r in pos} & set(overlap)
    extension.append(
        [
            g,
            aa,
            len(discovery),
            sum(bool(x[11]) for x in discovery),
            sum(x[12] == "YES" for x in discovery),
            len(data),
            len(pos),
            sum(r[12] == "Yes" for r in pos),
            sum(r[12] == "Unknown" for r in pos),
            "/".join(overlap),
        ]
    )
save(
    out,
    "extension",
    "gene effect discovery S6_tested S6_somatic S8_total S8_positive S8_somatic S8_unknown S8_reference_S1_labels",
    extension,
)
assert all(r[12] == "Unknown" and r[9] == "NA" for r in s10 if r[11] == "Yes")
assert {r[0] for r in s10 if r[11] == "Yes"} == {
    k for k, v in patients.items() if "C/T" in v
}
base = extension[0]
assert base[0] == "RAC1"
num = base[2] + base[6] + sum("C/T" in v for v in patients.values())
den = len(groups) + base[5] + len(patients)
save(
    out,
    "prevalence",
    "rule positive denominator pct",
    [
        [name, n, d, round(100 * n / d, 4)]
        for name, n, d in (
            ("any_positive", num, den),
            ("exclude_123", num - 1, den - 1),
            ("reference_123", num - 1, den),
        )
    ],
)
print(extension, num, den)

# Recreate the S12 partition before testing p. 258. Do not use all BRAF / NRAS calls.
mut = braf | nras
assert len(mut) == 100 and not braf & nras
groups2 = []
for desc, case, m, n in [
    ("NF1_LoF", nflof, 21, 100),
    ("NF1_any_nonsilent", nf1, 21, 100),
    ("PTEN_as_printed", None, 73, 27),
]:
    x, y = (len(case - mut), len(case & mut)) if case is not None else (32, 1)
    contingency = [[x, m - x], [y, n - y]]
    f1 = fisher_exact(contingency, alternative="greater").pvalue
    f2 = fisher_exact(contingency).pvalue
    groups2.append(
        [
            desc,
            x,
            m,
            y,
            n,
            round(100 * x / m, 4),
            round(100 * y / n, 4),
            round(f1, 12),
            round(f2, 12),
        ]
    )
print(groups2)
save(
    out,
    "subgroups",
    "contrast count_1 total_1 count_2 total_2 percent_1 percent_2 Fisher_greater Fisher_two_sided",
    groups2,
)
print(
    "Descriptive RAC1 Wilson interval",
    binomtest(num, den).proportion_ci(method="wilson"),
)
# Clinical fields only as aggregates.
s1 = table("1A")
ages = [r[3] for r in s1 if isinstance(r[3], (float, int))]
print(
    "sex and age at procurement",
    Counter(r[1] for r in s1),
    len(ages),
    min(ages),
    median(ages),
    max(ages),
)
print(
    "S2 mean depth, callable range",
    sum(s2[3][1:]) / 121,
    min(s2[6][1:]),
    max(s2[6][1:]),
)
