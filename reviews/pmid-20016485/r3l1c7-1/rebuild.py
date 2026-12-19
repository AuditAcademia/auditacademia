"""Offline statistical checks of Pleasance et al. (2010). See README.md."""

from collections import Counter, defaultdict
from pathlib import Path
import csv, sys, re, hashlib, json, gzip
import numpy as np
import xlrd
from Bio import SeqIO
from Bio.Seq import Seq
from scipy.stats import fisher_exact, binomtest

data, reference, out = map(Path, sys.argv[1:4])
out.mkdir(exist_ok=True, parents=True)


def digest(f):
    h = hashlib.sha256()
    with f.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def save(name, records):
    with (out / name).open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def fetch(n):
    f = data / f"pub{n}.xls"
    if not f.exists():
        (f,) = data.glob(f"*nature08658_MOESM{293 + n}_ESM.xls")
    hashes[f"S{n}"] = digest(f)
    (ws,) = [sheet for sheet in xlrd.open_workbook(f).sheets() if sheet.nrows]
    return {i + 1: ws.row_values(i) for i in range(1, ws.nrows)}


def chrom(c):
    return "X" if c in (23, "X") else str(int(c))


def frac(a, b):
    return dict(events=int(a), n=int(b), percent=round(100 * a / b, 6)) if b else None


def fisher(k, n, j, m):
    return float(fisher_exact([[k, n - k], [j, m - j]], alternative="two-sided").pvalue)


def rc(x):
    return x.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def key(r):
    return chrom(r[0]), int(r[1]), r[2], r[3]


hashes = {}
s1, s2, s3, s4, s5, s6 = [fetch(i) for i in range(1, 7)]
files = ["hg18.2bit", "ens52.gtf.gz"]
for f in files:
    hashes[f] = digest(reference / f)
summary = {"input_sha256": hashes}
print("files checked", flush=True)
nuc = "ACGT"
chs = [str(i + 1) for i in range(22)] + ["X"]
ref = SeqIO.parse(str(reference / files[0]), "twobit")
wanted = {r[7] for r in s4.values() if r[8] != ""}
loci = defaultdict(list)
coding = defaultdict(list)
gene_names = {}
other = defaultdict(set)
with gzip.open(reference / files[1], "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        c, source, kind, a, b, _, strand, phase, attr = line.rstrip().split("\t")
        if source != "protein_coding" and kind != "CDS":
            continue
        gene, tx = re.search(
            r'gene_id "([^"]+)"; transcript_id "([^"]+)"', attr
        ).groups()
        if kind == "exon":
            other[c].add(gene)
        if c not in chs:
            continue
        if kind == "exon":
            loci[(c, strand, gene)].append((int(a) - 1, int(b)))
            name = re.search(r'gene_name "([^"]+)"', attr)
            gene_names[gene] = name[1] if name else gene
        if kind == "CDS" and tx in wanted:
            coding[tx].append((c, int(a), int(b), strand, int(phase)))
spans = defaultdict(list)
for (c, strand, gene), parts in loci.items():
    spans[c].append((min(x for x, y in parts), max(y for x, y in parts), strand, gene))
print(
    "genes",
    len(loci),
    len(other["Y"]),
    sum(map(len, other.values())),
    len(coding),
    len(wanted),
    flush=True,
)
co = defaultdict(list)
bypos = {}
for i, r in s1.items():
    c, p, a, b = key(r)
    assert (c, p) not in bypos
    bypos[c, p] = i
    co[c].append(p)
mut = {}
adj = set()
pairs = []
classes = ["CT", "CA", "CG", "TA", "TC", "TG"]


def footprint(bit, base):
    if bit == 3:
        return "both"
    if bit == 0:
        return "outside"
    return "T" if (bit == 1) == (base in "GA") else "U"


def profile(s):
    # Count trinucleotides in A,C,G,T order. Index 64 collects any ambiguous context.
    table = np.full(256, 64, dtype=np.uint8)
    for i, b in enumerate(nuc):
        table[ord(b)] = i
    x = table[np.frombuffer(s, dtype=np.uint8)]
    return np.where(
        (x[:-2] | x[1:-1] | x[2:]) >= 64, 64, (x[:-2] * 16 | x[1:-1] * 4 | x[2:])
    )


def oriented(count):
    return [
        int(count[16 * j + 4 + k] + count[16 * (3 - k) + 8 + 3 - j])
        for j in range(4)
        for k in range(4)
    ]


def regional(seq, mask, start, stop):
    total = np.zeros((4, 65), dtype=np.int64)
    for a in range(start, stop, 4000000):
        b = min(stop, a + 4000000)
        idx = profile(seq[a - 1 : b + 1])
        total += np.bincount(
            idx.astype(np.int16) + 65 * mask[a:b].astype(np.int16), minlength=260
        ).reshape((4, 65))
    return total


opps = []
size = raw_bases = genic = non_n_genic = 0
gcounts = Counter()
for c in chs:
    seq = bytes(ref["chr" + c].seq).upper()
    mask = np.zeros(len(seq), dtype=np.uint8)
    for a, b, s, g in spans[c]:
        mask[a:b] |= 1 if s == "+" else 2
    size += len(seq)
    raw_bases += len(seq) - seq.count(b"N")
    genic += int(np.count_nonzero(mask))
    for a in range(0, len(seq), 4000000):
        u = seq[a : a + 4000000]
        non_n_genic += int(
            np.count_nonzero(
                (np.frombuffer(u, dtype="u1") != 78) & (mask[a : a + len(u)] > 0)
            )
        )
    counts = regional(seq, mask, 1, len(seq) - 1)
    all_ctx = oriented(counts.sum(0))
    gen_ctx = oriented(counts[1:].sum(0))
    # T and U reference opportunities among nonoverlapping gene strands.
    tcounts = np.stack([counts[1].copy(), counts[2].copy()])
    ucounts = tcounts[::-1].copy()
    for lane in [tcounts, ucounts]:
        for j in range(64):
            if j // 4 % 4 == 1:
                lane[0, j] = 0
            if j // 4 % 4 == 2:
                lane[1, j] = 0
    T = oriented(tcounts.sum(0))
    U = oriented(ucounts.sum(0))
    actual = Counter()
    for p in sorted(co[c]):
        i = bypos[c, p]
        r = s1[i]
        a, b = r[2:4]
        tri = seq[p - 2 : p + 1].decode()
        assert a == tri[1] and b != a and b in nuc
        cls = a + b
        if a in "GA":
            tri = rc(tri)
            cls = rc(a) + rc(b)
        at = footprint(mask[p - 1], a)
        mut[i] = (c, p, cls, tri, at)
        if cls == "CT":
            actual[tri] += 1
        if (c, p + 1) in bypos:
            j = bypos[c, p + 1]
            v = s1[j]
            orig = a + v[2]
            new = b + v[3]
            if orig == "GG":
                q = rc(seq[p - 2 : p + 2].decode())
            else:
                q = seq[p - 2 : p + 2].decode()
            tandem = orig + new in ["CCTT", "GGAA"]
            pairs.append(
                dict(
                    row_1=i,
                    row_2=j,
                    event=orig + ">" + new,
                    same_label=int(r[4] == v[4]),
                    cc_tt=int(tandem),
                    cpg=int(q[3] == "G") if tandem else "",
                    preceding_pyrimidine=int(q[0] in "CT") if tandem else "",
                    strand=at if at == footprint(mask[p], v[2]) else "mixed",
                )
            )
            adj.update([i, j])
    for j in range(16):
        motif = nuc[j // 4] + "C" + nuc[j % 4]
        n = actual[motif]
        opps.append(
            dict(
                chrom=c,
                motif=motif,
                sites=all_ctx[j],
                gene_sites=gen_ctx[j],
                T_sites=T[j],
                U_sites=U[j],
                observed_CT=n,
                expected_CT=n * gen_ctx[j] / all_ctx[j],
                expected_T=n * T[j] / all_ctx[j],
                expected_U=n * U[j] / all_ctx[j],
            )
        )
    if c == "2":
        ct = sum(all_ctx)
        summary["chr2"] = {
            "C_or_G": ct,
            "preceding_Y": frac(
                sum(x for i, x in enumerate(all_ctx) if i // 4 in (1, 3)), ct
            ),
            "CpG": frac(sum(all_ctx[2::4]), ct),
            "CCG_among_CC": frac(all_ctx[6], sum(all_ctx[4:8])),
        }
    del seq, mask
    print("checked", c, flush=True)
save("opportunities.csv", opps)
save("neighbors.csv", pairs)
cts = [i for i, r in mut.items() if r[2] == "CT"]
assert len(mut) == len(s1)


def sides(ids):
    return dict(Counter(mut[i][4] for i in ids))


def sub(i):
    return mut[i][2]


observed = sides(cts)
obs = len(cts) - observed["outside"]
pred = sum(x["expected_CT"] for x in opps)
et = sum(x["expected_T"] for x in opps)
eu = sum(x["expected_U"] for x in opps)
summary["genes"] = dict(
    protein_coding_spans=len(loci),
    with_Y=len(loci) + len(other["Y"]),
    all_contigs=sum(map(len, other.values())),
    contig_counts={k: len(v) for k, v in sorted(other.items())},
    bases=size,
    known_bases=raw_bases,
    gene_bases=genic,
    known_gene_bases=non_n_genic,
    all_changes=sides(mut),
    CT=observed,
    CT_isolated=sides(set(cts) - adj),
    s1_effect_CT=Counter(s1[i][5] for i in cts),
    s1_effect_all=Counter(x[5] for x in s1.values()),
    expected=pred,
    observed=obs,
    deficit_pct=100 * (1 - obs / pred),
    expected_T=et,
    expected_U=eu,
    T_reduction=1 - observed["T"] / et,
    U_reduction=1 - observed["U"] / eu,
    illustrative_T_excess_deficit_fraction=(observed["U"] * et / eu - observed["T"])
    / (pred - obs),
    observed_pct_all=frac(10004, len(s1)),
    observed_pct_CT=frac(10004, len(cts)),
    expected_pct_all=frac(13164, len(s1)),
    expected_pct_CT=frac(13164, len(cts)),
)
summary["s1_categories"] = {
    effect: sides([i for i in mut if s1[i][5] == effect])
    for effect in sorted(set(x[5] for x in s1.values()))
}
cc = [x for x in pairs if x["cc_tt"]]
summary["UV"] = dict(
    classes=Counter(sub(i) for i in mut),
    all_CT=len(cts),
    preceding_Y=frac(sum(mut[i][3][0] in "CT" for i in cts), len(cts)),
    cpg=frac(sum(mut[i][3][-1] == "G" for i in cts), len(cts)),
    adjacent_pairs=len(pairs),
    participating_rows=len(adj),
    cc_tt=len(cc),
    cc_tt_cpg=sum(x["cpg"] for x in cc),
    cc_tt_preceding_Y=sum(x["preceding_pyrimidine"] for x in cc),
    cc_tt_strand=Counter(x["strand"] for x in cc),
    different_zyg=[r for r in pairs if not r["same_label"]],
)


def btest(n, k, p):
    return dict(
        n=n,
        k=k,
        p0=p,
        pct=100 * k / n,
        exact_two_sided=float(binomtest(k, n, p).pvalue),
        greater=float(binomtest(k, n, p, alternative="greater").pvalue),
    )


def baseline(name):
    q = summary["chr2"][name]
    return q["events"] / q["n"]


y0 = baseline("preceding_Y")
summary["chr2"]["pyrimidine_sampling_z"] = (0.53 - y0) / (y0 * (1 - y0) / 100000) ** 0.5
summary["binomial"] = [
    btest(n, k, p)
    for n, k in [(360, 36), (360, 26), (len(cc), sum(x["cpg"] for x in cc))]
    for p in (0.044, 0.0435, 0.0445, baseline("CpG"), baseline("CCG_among_CC"))
]


def write():
    (out / "results.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
        encoding="utf8",
        newline="\n",
    )


# Supplemental table joins use the base and both alleles, never the Excel row number alone.
def clean(v):
    return "unknown" if "UNKNOWN" in v else v


assert len(bypos) == len(s1)
disagree = []
cod = []
adj_coding = defaultdict(list)
for j, r in s4.items():
    c, p, a, b = key(r)
    i = bypos[c, p]
    u = s1[i]
    assert key(u) == key(r) and r[4:6] == u[4:6]
    if clean(u[6]) != clean(r[12]):
        disagree.append([i, j, r[6], u[6], r[12], r[14]])
    if r[8] == "":
        continue
    tx = r[7]
    segments = coding[tx]
    strand = segments[0][3]
    assert all(x[0] == c and x[3] == strand for x in segments)
    segments = sorted(segments, reverse=strand == "-")
    positions = [
        i
        for _, lo, hi, _, _ in segments
        for i in (range(lo, hi + 1) if strand == "+" else range(hi, lo - 1, -1))
    ]
    pos = positions.index(p)
    phase = segments[0][-1]
    index = (pos - phase) // 3
    start = phase + index * 3
    bases = "".join(
        str(ref["chr" + c].seq[z - 1]).upper() for z in positions[start : start + 3]
    )
    if strand == "-":
        bases = rc(bases)[::-1]
        a = rc(a)
        b = rc(b)
    q = pos - start
    assert bases[q] == a
    end = bases[:q] + b + bases[q + 1 :]

    def aa(codon):
        return str(Seq(codon).translate())

    A, B = aa(bases), aa(end)
    consequence = "Silent" if A == B else ("Nonsense" if B == "*" else "Missense")
    cod.append(
        dict(
            s4_row=j,
            s1_row=i,
            s4_effect=r[5],
            gene=r[6],
            aa_number=index + 1,
            printed_aa=int(r[8]),
            aa_from=A,
            aa_to=B,
            match_from=int(A == r[9]),
            match_to="" if r[10] == "" else int(B == r[10]),
            derived=consequence,
        )
    )
    if r[11]:
        adj_coding[(tx, index + 1)].append((j, bases, q, b))
save("codon_checks.csv", cod)
joint = []
for (tx, n), items in adj_coding.items():
    if len(items) == 2:
        c0 = items[0][1]
        t = list(c0)
        for j, start, q, b in items:
            t[q] = b
        joint.append(
            dict(
                rows=[k[0] for k in items],
                residue=n,
                ref=c0,
                combined="".join(t),
                joint_aa=aa("".join(t)),
            )
        )
summary["S4"] = dict(
    matched=len(s4),
    conflict=disagree,
    coding=len(cod),
    consequences=Counter(r["derived"] for r in cod),
    splice_reclassified=Counter(
        r["derived"] for r in cod if r["s4_effect"] == "Splice"
    ),
    joint_if_cis=joint,
    mismatches=[
        r
        for r in cod
        if r["match_from"] == 0
        or r["match_to"] == 0
        or r["aa_number"] != r["printed_aa"]
    ],
)
valid = [i for i, u in s1.items() if u[6] in ("SOMATIC", "UNCONFIRMED")]
labeled = [i for i, u in s1.items() if u[7]]
failed = lambda v: sum(s1[i][6] == "UNCONFIRMED" for i in v)
changed = lambda v: sum(s1[i][4] != s1[i][7].lower() for i in v)
assessed = []
for label, subset in [
    ("all", list(mut)),
    ("hom", [i for i, r in s1.items() if r[4] == "hom"]),
    ("het", [i for i, r in s1.items() if r[4] == "het"]),
    ("isolated", [i for i in mut if i not in adj]),
]:
    eligible = set(valid) & set(subset)
    ct = [i for i in eligible if sub(i) == "CT"]
    oth = [i for i in eligible if sub(i) != "CT"]
    for name in ["any", "non_CT"] + classes:
        v = [
            i
            for i in subset
            if name == "any" or (name == "non_CT" and sub(i) != "CT") or name == sub(i)
        ]
        new = [i for i in v if s1[i][6] != "COSMIC"]
        z = [i for i in new if i in eligible]
        assessed.append(
            dict(
                subset=label,
                category=name,
                rows=len(v),
                new_rows=len(new),
                resolved=len(z),
                unconfirmed=failed(z),
                p_vs_CT=fisher(failed(oth), len(oth), failed(ct), len(ct))
                if name == "non_CT"
                else "",
            )
        )
save("validation.csv", assessed)
summary["validation"] = dict(
    S1=Counter(u[6] for u in s1.values()),
    S4=Counter(r[12] for r in s4.values()),
    resolved=len(valid),
    unconfirmed=failed(valid),
    both_labels=len(labeled),
    label_changes=changed(labeled),
    het_to_hom=sum(s1[i][4] == "het" and s1[i][7].lower() == "hom" for i in labeled),
    discordance_by_status=Counter(
        s1[i][6] for i in labeled if s1[i][4] != s1[i][7].lower()
    ),
    affected_if_S4_supersedes=frac(
        len(valid) - failed(valid) - len(disagree), len(valid)
    ),
)
# Read S2 endpoints as flanking coordinates, not as the first/last altered base.
dels = []
coding_indels = []
for i, r in s2.items():
    c = chrom(r[0])
    a = int(r[1])
    b = int(r[2])
    if r[3] == "Deletion":
        z = str(ref["chr" + c].seq[a - 1 : b]).upper()
        assert len(z) == int(r[5]) + 2
        dels.append((z[1:-1] == r[4], z[:-2] == r[4]))
        if r[9] == "Coding":
            coding_indels.append(
                dict(
                    row=i,
                    gene=r[10],
                    reads=int(r[6]),
                    status=r[7],
                    repeat=r[8],
                    left=a,
                    deleted_start=a + 1,
                    deleted_end=b - 1,
                    sequence_matches=z[1:-1] == r[4],
                )
            )
summary["S2"] = dict(
    types=Counter(r[3] for r in s2.values()),
    status=Counter(r[7] for r in s2.values()),
    confirmed_by_category=Counter(r[9] for r in s2.values() if r[7] == "SOMATIC"),
    predicted_coding=coding_indels,
    matches_exclusive=sum(d[0] for d in dels),
    matches_inclusive_start=sum(d[1] for d in dels),
    unknown_rows=[i for i, r in s2.items() if "UNKNOWN" in r[7]],
)
breaks = []
names = []
effect = []
for i, r in s3.items():
    if r[13] != "None":
        names.append(r[13].removeprefix("Homozygous ").split()[0])
        effect.append(r[1])
    for j, off in enumerate([3, 6]):
        c, p = chrom(r[off]), int(r[off + 1])
        matches = [gene_names[g] for a, b, _, g in spans[c] if a < p <= b]
        breaks.append(
            dict(
                row=i,
                end=j + 1,
                type=r[1],
                printed=r[14 + j],
                protein_coding_spans=" ".join(sorted(matches)),
            )
        )
save("breakpoints.csv", breaks)
summary["S3"] = dict(
    rearrangements=Counter(r[1] for r in s3.values()),
    breakpoints=Counter(k["printed"] for k in breaks),
    annotated=Counter(effect),
    printed_gene_tokens=Counter(names),
    inversions_with_deletion_text=[
        i for i, r in s3.items() if r[1] == "Inversion" and "deletion" in r[13]
    ],
    PTEN_distance=int(s3[30][7] - s3[30][4]),
)

# Intersect S5 and S6. A label from pooled sequencing is not a cell history.
cn = defaultdict(list)
loh = defaultdict(list)
for i, r in s5.items():
    cn[chrom(r[0])].append((int(r[1]), int(r[2]), r[4]))
for i, r in s6.items():
    loh[chrom(r[0])].append((int(r[1]), int(r[2])))
length = sum(b - a + 1 for v in cn.values() for a, b, d in v)
fractional = [b - a + 1 for v in cn.values() for a, b, d in v if d != int(d)]
groups = defaultdict(list)
for i, (c, p, _, _, _) in mut.items():
    copies = {d for a, b, d in cn[c] if a <= p <= b}
    sz = max([0] + [b - a + 1 for a, b in loh[c] if a <= p <= b])
    if c == "1" and 144101324 <= p <= 247165315:
        assert sz >= 5000000
        groups["1q"].append(i)
        if copies == {4}:
            groups["1q_CN4"].append(i)
    elif c != "X" and sz:
        groups["other_autosomal_LOH"].append(i)
        if sz >= 5000000:
            groups["other_autosomal_LOH_5Mb"].append(i)
    if c == "X" and copies == {1}:
        groups["X_CN1"].append(i)
        if 2709520 < p < 154584237:
            groups["X_CN1_nonPAR"].append(i)


def spectrum(ids, label):
    seq = [i for i in ids if s1[i][4] == label]
    ct = [i for i in seq if sub(i) == "CT"]
    return dict(
        n=len(seq),
        **{k: sum(sub(i) == k for i in seq) for k in classes},
        preceding_Y_in_CT=sum(mut[i][3][0] in "CT" for i in ct),
        somatic=sum(s1[i][6] == "SOMATIC" for i in seq),
        cosmic=sum(s1[i][6] == "COSMIC" for i in seq),
        retested=sum(i in valid for i in seq),
        validated_label_changes=changed([i for i in seq if s1[i][7]]),
    )


spectra = []
test = []
for name, ids in groups.items():
    for label, v in [("all", ids), ("isolated", sorted(set(ids) - adj))]:
        v1, v2 = [spectrum(v, z) for z in ("hom", "het")]
        for z, block in [("hom", v1), ("het", v2)]:
            spectra.append(dict(region=name, subset=label, zygosity=z, **block))
        for stat, base in [("CT", "n"), ("CA", "n"), ("preceding_Y_in_CT", "CT")]:
            if v1[base] and v2[base]:
                test.append(
                    dict(
                        region=name,
                        subset=label,
                        test=stat,
                        denominator=base,
                        p=fisher(v1[stat], v1[base], v2[stat], v2[base]),
                    )
                )
save("spectra.csv", spectra)
save("contrasts.csv", test)
summary["segments"] = dict(
    S5=len(s5),
    S6=len(s6),
    fractional_segments=len(fractional),
    fractional_bases=frac(sum(fractional), length),
    X_CN1_nonPAR_het_status=Counter(
        s1[i][6] for i in groups["X_CN1_nonPAR"] if s1[i][4] == "het"
    ),
    X_CN1_nonPAR_het_S4_rows=[
        j
        for j, r in s4.items()
        if bypos[key(r)[:2]] in groups["X_CN1_nonPAR"] and r[4] == "het"
    ],
)
write()
