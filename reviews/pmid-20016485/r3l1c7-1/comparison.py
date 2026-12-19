"""Compare published COLO829 call sets with hg18 and hg19 references."""

import sys, xlrd, hashlib, json
from pathlib import Path
from collections import Counter
from Bio import SeqIO

base, refdir, out = map(Path, sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
f = base / "pub1.xls"
if not f.exists():
    (f,) = base.glob("*nature08658_MOESM294_ESM.xls")


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def key(c, p, a, b):
    return (c if c in ("X", "Y") else str(int(c)), int(p), a, b)


def table(f):
    return xlrd.open_workbook(f).sheet_by_index(0)


x = table(f)
y = table(refdir / "craig2.xls")
a = {key(*x.row_values(i)[:4]): x.row_values(i) for i in range(1, x.nrows)}
b = {
    key(*y.row_values(i)[1:5]): y.row_values(i)
    for i in range(7, y.nrows)
    if y.cell_value(i, 0) == "SNV"
}
assert len(a) == x.nrows - 1 and len(b) == y.col_values(0).count("SNV")


def genome(build):
    return SeqIO.parse(str(refdir / (build + ".2bit")), "twobit")


hg18, hg19 = map(genome, ["hg18", "hg19"])


def comp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def triplet(k, source):
    c, p, u, v = k
    if not 1 < p < len(source["chr" + c]):
        return "---"
    s = str(source["chr" + c].seq[p - 2 : p + 1]).upper()
    return comp(s) if u in "AG" else s


def pct(k, n):
    return round(100 * k / n, 6) if n else None


def profile(m, source=hg19):
    context = {k: triplet(k, source) for k in m}
    y = {"T", "C"}
    ct = [context[k] for k in m if k[2] + k[3] in ("CT", "GA")]
    n = len(m)
    matches = sum(context[k][1] == (comp(k[2]) if k[2] in "AG" else k[2]) for k in m)
    left = sum(t[0] in y for t in ct)
    right = sum(t[2] in y for t in ct)
    both = sum(t[0] in y and t[2] in y for t in ct)
    return dict(
        n=n,
        ref_matches=matches,
        off_contig=list(context.values()).count("---"),
        CT=len(ct),
        CT_pct=pct(len(ct), n),
        preceding_Y=left,
        preceding_Y_pct_all=pct(left, n),
        preceding_Y_pct_CT=pct(left, len(ct)),
        following_Y=right,
        following_Y_pct_all=pct(right, n),
        either_Y=left + right - both,
        either_pct_all=pct(left + right - both, n),
        contexts=Counter(ct),
        raw_ref_matches_by_chr=Counter(
            k[0] for k in m if context[k][1] != (comp(k[2]) if k[2] in "AG" else k[2])
        ),
        raw_CT=sum(k[2] + k[3] == "CT" for k in m),
    )


# Project single bases in 0-based chain blocks, retaining all placements before filtering.
from bisect import bisect_left
from collections import defaultdict
import gzip


def project(items):
    pos = defaultdict(list)
    bypos = {}
    hits = defaultdict(set)
    for key in items:
        c, p, _, _ = key
        pos["chr" + c].append(p - 1)
        bypos["chr" + c, p - 1] = key
    for x in pos.values():
        x.sort()
    with gzip.open(refdir / "hg18ToHg19.over.chain.gz", "rt") as f:
        for row in f:
            z = row.strip().split()
            if not z:
                continue
            if z[0] == "chain":
                c = z[2]
                q = z[7]
                orig = int(z[5])
                target = int(z[10])
                assert z[4] == "+"
                negative = z[9] == "-"
                size = int(z[8])
                continue
            n = int(z[0])
            if c in pos:
                for at in pos[c][
                    bisect_left(pos[c], orig) : bisect_left(pos[c], orig + n)
                ]:
                    old = bypos[c, at]
                    _, _, u, v = old
                    new = target + at - orig
                    if negative:
                        new = size - 1 - new
                        u = comp(u)
                        v = comp(v)
                    hits[old].add((q[3:], new + 1, u, v))
            if len(z) > 1:
                orig += n + int(z[1])
                target += n + int(z[2])
    return hits


hits = project(a)
single = {k: next(iter(z)) for k, z in hits.items() if len(z) == 1}
counts = Counter(single.values())
chrs = {w[0] for w in b}
mapping = {k: q for k, q in single.items() if counts[q] == 1 and q[0] in chrs}
common = {k: q for k, q in mapping.items() if q in b}
d = {
    "Pleasance": profile(a, hg18),
    "Craig": profile(b),
    "Craig_as_labeled": profile(b, hg18),
    "mapped": len(mapping),
    "hit_counts": Counter(str(len(hits[k])) for k in a),
    "shared_hg18": profile(common, hg18),
    "shared_hg19": profile(common.values()),
    "only_Pleasance_mapped": profile(mapping.keys() - common.keys(), hg18),
    "only_Craig_or_unresolved": profile(b.keys() - set(common.values())),
    "S1_sha256": digest(f),
    "Craig_S1_sha256": digest(refdir / "craig2.xls"),
    "input_sha256": {
        p: digest(refdir / p) for p in ["hg18ToHg19.over.chain.gz", "hg19.2bit"]
    },
}
d["original_status_absent_or_unmapped"] = dict(
    Counter(z[6] for k, z in a.items() if k not in common)
)
d["zygosity_common"] = dict(
    Counter(a[k][4] + " " + b[q][14] for k, q in common.items())
)
d["Craig_with_Pleasance_genotype"] = Counter(r[14] for r in b.values())
for label, m, g in [("Craig", b, hg19), ("Pleasance", a, hg18)]:
    keys = {(c, p) for c, p, u, v in m}
    d[label + "_isolated"] = profile(
        [k for k in m if (k[0], k[1] + 1) not in keys and (k[0], k[1] - 1) not in keys],
        g,
    )
(out / "comparison.json").write_text(
    json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf8", newline="\n"
)
