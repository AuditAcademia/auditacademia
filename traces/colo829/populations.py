"""Recheck COLO-829 using published call tables only. Work in an empty directory.
python -I populations.py /path/to/inputs sigpin.txt
Names, provenance, assumptions and versions in README.md. No sequence files are written.
"""

import csv, sys, gzip
from pathlib import Path
from collections import defaultdict, Counter
from bisect import bisect_left
from statistics import median as med
from math import comb
from decimal import Decimal, localcontext
from Bio import SeqIO
from scipy.stats import fisher_exact
import xlrd

base = Path(sys.argv[1])
sigfile = Path(sys.argv[2])


def save(f, h, rows):
    with open(f + ".csv", "w", encoding="utf8", newline="") as handle:
        w = csv.writer(handle, lineterminator="\n")
        w.writerow(h.split())
        w.writerows(rows)


def rnd(x):
    return round(x, 7)


def exact(x, n, y, m):
    p = fisher_exact([[x, n - x], [y, m - y]]).pvalue
    if p > 1e-275:
        return "%.10g" % p
    # A machine zero is not an exact zero. Enumerate fixed-margin integer weights.
    k = x + y
    i = max(0, k - m)
    w = comb(n, i) * comb(m, k - i)
    threshold = comb(n, x) * comb(m, y)
    acc = 0
    for j in range(i, min(n, k) + 1):
        if w <= threshold:
            acc += w
        w = w * (n - j) * (k - j) // ((j + 1) * (m - k + j + 1))
    with localcontext() as c:
        c.prec = 12
        return str(Decimal(acc) / Decimal(comb(n + m, k)))


def table(f, start=1):
    t = xlrd.open_workbook(str(base / f)).sheet_by_index(0)
    return [t.row_values(i) for i in range(start, t.nrows)]


def chrom(c):
    return "Y" if c == "Y" else ("X" if c in ("X", 23) else str(int(c)))


def key(c, p, u, v):
    return chrom(c), int(p), u, v


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


s1 = table("pub1.xls")
s5 = table("pub5.xls")
s6 = table("pub6.xls")
craig = [r for r in table("craig2.xls", 7) if r[0] == "SNV"]
new = {key(*r[1:5]): r for r in craig}
old = {key(*r[:4]): r for r in s1}
assert len(old) == len(s1) == 33345 and len(new) == len(craig) == 35543
assert len({k[:2] for k in old}) == len(old)
cn, loh = defaultdict(list), defaultdict(list)
for c, a, b, bins, copies in s5:
    cn[chrom(c)].append(
        (int(a), int(b), int(copies) if copies.is_integer() else copies, int(bins))
    )
for c, a, b in s6:
    loh[chrom(c)].append((int(a), int(b)))
for intervals in [*cn.values(), *loh.values()]:
    intervals.sort()
    assert all(u[1] < v[0] for u, v in zip(intervals, intervals[1:]))


def place(c, p):
    copy = next((k for a, b, k, _ in cn[c] if a <= p <= b), None)
    length = next((b - a + 1 for a, b in loh[c] if a <= p <= b), 0)
    if c == "X":
        g = "X" if copy == 1 and 2709520 < p < 154584237 else "X_rest"
    elif c == "1" and 144101324 <= p <= 247165315:
        g = "1q"
    elif length:
        g = "other_LOH"
    else:
        g = "outside_LOH"
    return g, copy, length


# Project one-based hg18 sites using UCSC half-open alignment blocks.
# Require one target per observed call and one observed call per target.
# crosscheck.py also tests dropping targets with any additional reverse placement.
coords = defaultdict(list)
lookup = {}
for k in old:
    c, p, u, v = k
    coords["chr" + c].append(p - 1)
    lookup["chr" + c, p - 1] = k
for l in coords.values():
    l.sort()
hits = defaultdict(set)
with gzip.open(base / "hg18ToHg19.over.chain.gz", "rt") as chain:
    for line in chain:
        row = line.split()
        if not row:
            continue
        if row[0] == "chain":
            _, _, c, _, strand, t, _, q, L, s, f, *_ = row
            assert strand == "+"
            t, f, L = int(t), int(f), int(L)
            continue
        n = int(row[0])
        ps = coords[c]
        for x in ps[bisect_left(ps, t) : bisect_left(ps, t + n)]:
            k = lookup[c, x]
            u, v = k[-2:]
            pos = f + x - t
            if s == "-":
                pos = L - pos - 1
                u, v = rc(u), rc(v)
            hits[k].add((q[3:], pos + 1, u, v))
        if len(row) > 1:
            t += n + int(row[1])
            f += n + int(row[2])
one = {k: next(iter(z)) for k, z in hits.items() if len(z) == 1}
counts = Counter(one.values())
shared = {k: m for k, m in one.items() if counts[m] == 1 and m in new}
print(
    "rows, direct, map multiplicity, shared",
    len(old),
    len(set(old) & set(new)),
    Counter(len(hits[k]) for k in old),
    len(shared),
)
hg = SeqIO.parse(str(base / "hg18.2bit"), "twobit")
hg19 = SeqIO.parse(str(base / "hg19.2bit"), "twobit")


def trip(k, hg):
    c, p, u, v = k
    t = str(hg["chr" + c].seq[p - 2 : p + 1]).upper()
    assert t[1] == u, (k, t)
    return t if u in "CT" else rc(t)


def typ(k):
    u, v = k[-2:]
    return u + v if u in "CT" else rc(u) + rc(v)


def read(r):
    # Use the three additional datasets in order Illumina, TGen and GSC.
    af = []
    depth = []
    gt = []
    for j in (1, 0, 2, 3):
        ref, alt, extra = map(int, r[17 + j].split(","))
        d = int(r[21 + j])
        assert d == ref + alt > 0 and extra == 0
        af.append(alt / d)
        depth.append(d)
        gt.append(r[13 + j])
    return af, depth, gt


info = {k: place(*k[:2]) for k in old}
ctx = {k: trip(k, hg) for k in old}
kind = {k: typ(k) for k in old}
sn = {k: read(new[m]) for k, m in shared.items()}
assert all(trip(m, hg19) for m in shared.values())
print("mapped flanks changed", sum(trip(m, hg19) != ctx[k] for k, m in shared.items()))
vaf = {k: med(a[1:]) for k, (a, _, _) in sn.items()}


def robust(k, label):
    a, d, t = sn[k]
    return min(d[1:]) >= 20 and (
        all(0.30 <= z <= 0.70 for z in a[1:]) and set(t[1:]) == {"0/1"}
        if label == "het"
        else min(a[1:]) >= 0.90 and set(t[1:]) == {"1/1"}
    )


def group(g, z="het", copy=None, long=False):
    return [
        k
        for k, (grp, cn0, L) in info.items()
        if grp == g
        and (z == "all" or old[k][4] == z)
        and (copy is None or cn0 == copy)
        and (not long or L >= 5000000)
    ]


def count(a, t):
    return sum(kind[k] == t for k in a)


def pct(x, n):
    return rnd(100 * x / n) if n else ""


classes = ["CA", "CG", "CT", "TA", "TC", "TG"]
groups = [(a, "het", None, False) for a in ["outside_LOH", "X", "other_LOH", "1q"]] + [
    ("1q", "hom", None, False),
    ("outside_LOH", "het", 2, False),
    ("other_LOH", "het", 2, False),
    ("other_LOH", "het", 2, True),
]


def label(a, z, c, L):
    return a + "_" + z + ("_CN" + str(c) if c else "") + ("_5Mb" if L else "")


rows = []
loss = []
retained = {}
for spec in groups:
    name = label(*spec)
    full = group(*spec)
    match = [k for k in full if k in shared]
    strict = [k for k in match if robust(k, spec[1])]
    retained[name] = [full, match, strict]
    for phase, keys in zip(["all", "matched", "strict"], [full, match, strict]):
        tg = [k for k in keys if kind[k] == "TG" and k in sn]
        rows.append(
            [
                name,
                phase,
                len(keys),
                *[count(keys, t) for t in classes],
                pct(count(keys, "TG"), len(keys)),
                rnd(med(vaf[k] for k in tg)) if tg and phase != "all" else "",
                sum(min(sn[k][0][1:]) >= 0.3 and max(sn[k][0][1:]) <= 0.7 for k in tg)
                if phase != "all"
                else "",
            ]
        )
    lost = set(full) - set(match)
    loss.append(
        [
            name,
            len(full),
            len(match),
            len(lost),
            pct(len(lost), len(full)),
            sum(k not in one for k in lost),
            sum(old[k][6] == "SOMATIC" for k in lost),
            sum(old[k][6] == "SOMATIC" for k in full),
        ]
    )
    print(
        name,
        [(len(a), count(a, "TG")) for a in [full, match, strict]],
        Counter(old[k][6] for k in lost),
    )
save(
    "groups",
    "region subset N CA CG CT TA TC TG TG_pct TG_median_vaf TG_all_three_30_to_70",
    rows,
)
save(
    "retention",
    "region total matched unmatched unmatched_pct not_unique_lift unmatched_somatic_label all_somatic_label",
    loss,
)
a, b = retained["1q_hom"][1], retained["1q_het"][1]
q = a + b
print(
    "1q",
    len(q),
    Counter(info[k][1] for k in group("1q", "het")),
    Counter(info[k][1] for k in q),
)
lostTG = [k for k in b if kind[k] == "TG" and not robust(k, "het")]
print(
    "excluded 1q",
    len(lostTG),
    med(vaf[k] for k in lostTG),
    Counter(old[k][6] for k in lostTG),
)
save(
    "unmatched_checked",
    "chr hg18_position original_row compartment",
    [
        [k[0], k[1], i, info[k][0]]
        for i, k in enumerate(old, 2)
        if k not in sn and old[k][6] == "SOMATIC" and old[k][4] == "het"
    ],
)
# Published segment widths divided by bins. No bin definition inferred.
sz = []
for c, ranges in sorted(cn.items()):
    vals = [(b - a + 1) / n for a, b, x, n in ranges if n]
    sz.append([c, "median", len(ranges), "", "", rnd(med(vals)) if vals else ""])
    if c == "X":
        for i, (a, b, x, n) in enumerate(ranges):
            sz.append([c, i + 1, x, b - a + 1, n, rnd((b - a + 1) / n)])
save(
    "widths", "chromosome summary_or_segment segment_count_or_CN bp bins bp_per_bin", sz
)
depth = []


def stats(name, keys):
    d = [sn[k][1] for k in keys]
    depth.append(
        [name, len(keys), *(med(row[j] for row in d) if d else "" for j in range(4))]
    )


for name, keys in [
    ("X_all_1", [k for k in sn if k[0] == "X" and info[k][1] == 1]),
    ("X_nonPAR_1", group("X", "all")),
] + [
    ("autosomes_" + str(z), [k for k in sn if k[0] != "X" and info[k][1] == z])
    for z in [1, 2, 3, 4]
]:
    stats(name, [k for k in keys if k in sn])
print(depth)
for i in range(16):
    stats(
        "X_CN1_window_" + str(i + 1),
        [
            k
            for k in sn
            if k[0] == "X" and (k[1] - 1) // 10000000 == i and info[k][1] == 1
        ],
    )
save("depth", "region matches Pleasance Illumina TGen GSC", depth)
print("original X", [(i[1], i[2]) for i in depth[6:]])


def bucket(z, edges=(0.375, 0.625, 0.875)):
    return 1 + sum(z >= p for p in edges)


pops = {i: [k for k in q if bucket(vaf[k]) == i] for i in range(1, 5)}
print(
    "vaf",
    [
        (i, len(ks), Counter(kind[k] for k in ks), Counter(info[k][1] for k in ks))
        for i, ks in pops.items()
    ],
)


# Count the same three classes on comparable DNA spans. Remove only reference Ns.
# Grids are descriptive and do not assert clonality, order, or calendar time.
def lengths(regions):
    bases = called = 0
    for c, x, y in regions:
        assert 0 < x <= y <= len(hg["chr" + c])
        bases += y - x + 1
        for start in range(x - 1, y, 2000000):
            s = str(hg["chr" + c].seq[start : min(start + 2000000, y)]).upper()
            called += len(s) - s.count("N")
    return bases, called


def overlaps(tag, copy, minimum):
    for c, ranges in cn.items():
        if c == "X":
            continue
        for a, b, x, _ in ranges:
            if x != copy:
                continue
            for u, v in loh[c]:
                l = max(a, u)
                h = min(b, v)
                if v - u + 1 < minimum or l > h:
                    continue
                if tag == "1q":
                    if c == "1" and h >= 144101324:
                        yield c, max(l, 144101324), h
                elif c != "1" or l < 144101324:
                    yield c, l, min(h, 144101323) if c == "1" else h


xr = [("X", max(2709521, l), min(154584236, h)) for l, h, n, _ in cn["X"] if n == 1]
qr = list(overlaps("1q", 4, 0))
ar = list(overlaps("other", 2, 5000000))
ll = [lengths(regs) for regs in [qr, xr, ar]]
print("spans", ll)
density = []


def dens(title, keys, regions, idx):
    assert all(any(k[0] == c and a <= k[1] <= b for c, a, b in regions) for k in keys)
    span, bases = ll[idx]
    density.append(
        [
            title,
            len(keys),
            span,
            bases,
            *[count(keys, t) for t in ("CT", "CA", "TG")],
            *[rnd(1e6 * count(keys, t) / bases) for t in ("CT", "CA", "TG")],
        ]
    )


for i in [4, 3, 2, 1]:
    dens("1q_band_" + str(i), pops[i], qr, 0)
for j, (name, regions) in enumerate([("X_het", xr), ("other_LOH_het_CN2_5Mb", ar)], 1):
    for phase, keys in zip(["all", "matched", "strict"], retained[name]):
        dens(name + "_" + phase, keys, regions, j)
save(
    "density",
    "group total span_bp non_N_bp CT CA TG CT_per_Mb CA_per_Mb TG_per_Mb",
    density,
)


def adj(k, positions):
    return any((k[0], k[1] + offset) in positions for offset in (-1, 1))


origloc = set(k[:2] for k in old)
sharedloc = set(k[:2] for k in shared)
ctrows = []
sensitivity = []
timing = []
test = []


def compare(name, x, n, y, m):
    test.append(
        [
            name,
            x,
            n,
            y,
            m,
            pct(x, n),
            pct(y, m),
            rnd((x / n) / (y / m)) if y else "",
            exact(x, n, y, m),
        ]
    )


def ct_summary(name, keys, positions):
    cts = [k for k in keys if kind[k] == "CT" and not adj(k, positions)]
    allc = {k[:2]: k[2] for k in keys if kind[k] == "CT"}
    pairs = sum(allc.get((c, p + 1)) == v for (c, p), v in allc.items())
    ctrows.append(
        [name, count(keys, "CT"), len(cts), sum(ctx[k][0] in "CT" for k in cts), pairs]
    )


for i, ks in pops.items():
    for tag, positions in [
        ("band", set(k[:2] for k in ks)),
        ("matched", sharedloc),
        ("original", origloc),
    ]:
        ct_summary(str(i) + "_" + tag, ks, positions)
    timing.append(
        [
            i,
            len(ks),
            sum(old[k][4] == "hom" for k in ks),
            rnd(med(vaf[k] for k in ks)),
            *[count(ks, t) for t in classes],
        ]
    )
save("multiplicity", "band n original_hom median_VAF CA CG CT TA TC TG", timing)
save(
    "neighbors",
    "band_and_mask CT isolated_CT preceding_Y adjacent_CC_or_GG_within_band",
    ctrows,
)
for i, phase in enumerate(["all", "matched", "strict"]):
    x = retained["1q_het"][i]
    y = retained["1q_hom"][i]
    for t in ["CT", "CA", "TG"]:
        compare(
            "1q_het_vs_hom_" + t + "_" + phase, count(x, t), len(x), count(y, t), len(y)
        )
    for label1, label2 in [
        ("X_het", "outside_LOH_het"),
        ("other_LOH_het", "outside_LOH_het"),
        ("other_LOH_het_CN2", "outside_LOH_het_CN2"),
    ]:
        x = retained[label1][i]
        y = retained[label2][i]
        compare(
            label1 + "_vs_" + label2 + "_TG_" + phase,
            count(x, "TG"),
            len(x),
            count(y, "TG"),
            len(y),
        )
for x, y in [
    ("1q_het", "1q_hom"),
    ("X_het", "outside_LOH_het"),
    ("other_LOH_het", "outside_LOH_het"),
]:
    compare(
        "retention_" + x + "_vs_" + y,
        len(retained[x][1]),
        len(retained[x][0]),
        len(retained[y][1]),
        len(retained[y][0]),
    )
for z in ["1q_het", "1q_hom", "outside_LOH_het"]:
    for t in ["TG", "CA", "CT"]:
        full, match = retained[z][:2]
        compare(
            z + "_retention_" + t + "_vs_else",
            count(match, t),
            count(full, t),
            len(match) - count(match, t),
            len(full) - count(full, t),
        )


def contrast(how, x, y):
    if not x or not y:
        return
    sensitivity.append(
        [
            how,
            len(x),
            len(y),
            count(x, "TG"),
            count(y, "TG"),
            pct(count(x, "TG"), len(x)),
            pct(count(y, "TG"), len(y)),
            exact(count(x, "TG"), len(x), count(y, "TG"), len(y)),
            count(x, "CA"),
            count(y, "CA"),
            exact(count(x, "CA"), len(x), count(y, "CA"), len(y)),
        ]
    )


contrast("midpoints", pops[1], pops[2])
for w in [0.1, 0.075, 0.05, 0.025]:
    contrast(
        "distance_" + str(w),
        *[[k for k in q if abs(vaf[k] - j / 4) <= w + 1e-12] for j in (1, 2)],
    )
for j, lab in enumerate(["Illumina", "TGen", "GSC"], 1):
    contrast(lab, *[[k for k in q if bucket(sn[k][0][j]) == i] for i in (1, 2)])
contrast(
    "all_three_agree",
    *[[k for k in q if all(bucket(a) == i for a in sn[k][0][1:])] for i in (1, 2)],
)
contrast("depth20", *[[k for k in pops[i] if min(sn[k][1][1:]) >= 20] for i in (1, 2)])
contrast("no_neighbors", *[[k for k in pops[i] if not adj(k, origloc)] for i in (1, 2)])
for i in range(14, 25):
    contrast(
        "omit_bin_" + str(i),
        *[[k for k in pops[j] if (k[1] - 1) // 10000000 != i] for j in (1, 2)],
    )
save(
    "bands",
    "rule low_N middle_N low_TG middle_TG low_TG_pct middle_TG_pct TG_p low_CA middle_CA CA_p",
    sensitivity,
)
for t in classes:
    compare(
        "low_vs_middle_" + t,
        count(pops[1], t),
        len(pops[1]),
        count(pops[2], t),
        len(pops[2]),
    )
for i in [1, 2, 4]:
    for t in ["CA", "TG"]:
        ks = [k for k in pops[i] if kind[k] == t]
        print("contexts", i, t, len(ks), Counter(ctx[k] for k in ks).most_common(3))
compare(
    "CTT_among_TG_low_vs_middle",
    sum(ctx[k] == "CTT" and kind[k] == "TG" for k in pops[1]),
    count(pops[1], "TG"),
    sum(ctx[k] == "CTT" and kind[k] == "TG" for k in pops[2]),
    count(pops[2], "TG"),
)
save("tests", "comparison x n y m left_pct right_pct ratio two_sided_Fisher", test)

# Within-class context counts. Total variation bounds the difference in probability
# assigned to any subset of contexts. No exposure fit or search for an optimum.
with sigfile.open(encoding="utf8") as handle:
    refs = {r["Type"]: r for r in csv.DictReader(handle, delimiter="\t")}
assert len(refs) == 96


def context(k):
    z = ctx[k]
    t = kind[k]
    return z[0] + "[" + t[0] + ">" + t[1] + "]" + z[2]


h = {i: Counter(context(k) for k in pops[i]) for i in [1, 2, 3, 4]}
assert all(set(v) <= set(refs) for v in h.values())
save(
    "contexts",
    "context low middle three_quarters upper",
    [[k] + [h[i][k] for i in h] for k in refs],
)
scores = []
for i, t, candidates in [
    (2, "CA", ["SBS38", "SBS18"]),
    (1, "TG", ["SBS17b", "SBS18"]),
    (2, "TG", ["SBS17b", "SBS18"]),
]:
    channels = [k for k in refs if k[2] + k[4] == t]
    assert len(channels) == 16
    n = sum(h[i][k] for k in channels)
    for sig in candidates:
        total = sum(float(refs[k][sig]) for k in channels)
        p = {k: float(refs[k][sig]) / total for k in channels}

        def tv(z, m):
            return sum(abs(z[k] / m - p[k]) for k in channels) / 2

        loo = [tv(h[i] - Counter([k]), n - 1) for k in channels if h[i][k]]
        scores.append([i, t, sig, n, rnd(tv(h[i], n)), rnd(min(loo)), rnd(max(loo))])
save(
    "context_distance",
    "band class reference n total_variation omit_one_min omit_one_max",
    scores,
)
print("TV", scores, "CT", ctrows)

# What can one already see in the reprocessed original reads?
# Columns in the later file, not new independent specimens.
xrows = []
for i, ks in sorted(pops.items()):
    for typ0 in ["all", "CT", "CA", "TG"]:
        ks1 = [k for k in ks if typ0 == "all" or kind[k] == typ0]
        if not ks1:
            continue
        z = [sn[k][0][0] for k in ks1]
        xrows.append(
            [
                i,
                typ0,
                len(ks1),
                rnd(med(vaf[k] for k in ks1)),
                rnd(med(z)),
                sum(u > 0 for u in z),
                *[sum(bucket(u) == j for u in z) for j in (1, 2, 3, 4)],
            ]
        )
save(
    "earlier_reads",
    "later_band class n median_new median_reprocessed_original alt_present original_low original_middle original_3q original_high",
    xrows,
)
# Within-class shape and original chromosome-specific annotation.
extra = []
for c, ii in cn.items():
    if c == "X":
        continue
    vals = [(b - a + 1) / n for a, b, k, n in ii]
    extra.append(
        [
            c,
            len(ii),
            rnd(med(vals)),
            rnd(sum(b - a + 1 for a, b, _, _ in ii) / sum(n for _, _, _, n in ii)),
        ]
    )
save(
    "bin_definitions",
    "chrom n_segments median_segment_bp_per_bin summed_bp_per_bin",
    extra,
)


def count_normal(keys, t, flank, base):
    return sum(kind[k] == t and ctx[k][flank] == base for k in keys)


print(
    "flanks", count_normal(pops[2], "CA", 0, "C"), count_normal(pops[1], "TG", 2, "T")
)
print("table labels", Counter(r[4] for r in s5 if r[4] != int(r[4])))
print([r for r in xrows if r[1] == "TG"])
# Compare cutoffs defined on S6 intervals (not the intersection lengths).
choices = []
for m in [0, 5, 10, 20, 30, 50]:
    combos = list(overlaps("other", 2, m * 1000000))
    span, den = lengths(combos)
    subset = [k for k in retained["other_LOH_het_CN2"][1] if info[k][2] >= m * 1000000]
    assert all(any(c == k[0] and u <= k[1] <= v for c, u, v in combos) for k in subset)
    choices.append(
        [
            m,
            span,
            den,
            len(subset),
            count(subset, "TG"),
            rnd(count(subset, "TG") * 1e6 / den),
        ]
    )
save("lengths", "min_LOH_Mb span_bp non_N_bp matched N_TG TG_per_Mb", choices)
# Holms step-down correction within six class contrasts only.
pv = sorted((float(s[-1]), s[0]) for s in test if s[0].startswith("low_vs_middle"))
step = 0
adjusted = []
for rank, (p, j) in enumerate(pv):
    step = min(1, max(step, p * (6 - rank)))
    adjusted.append([j, p, step])
save("six_classes", "comparison nominal_P Holm_P", adjusted)
print("length sensitivity", choices)
print(
    "X count",
    [
        (z, len(v), count(v, "TG"))
        for z in ["all", "het", "hom"]
        for v in [[k for k in old if k[0] == "X" and (z == "all" or old[k][4] == z)]]
    ],
)
print(
    "exclusion",
    [
        (z, len([k for k in sn if k[0] == "X" and info[k][1] == z]))
        for z in {None, 1, 2}
    ],
)

# Preserve both the unfiltered X counts and the exact comparison used for the non-PAR subset.
xs = set(group("X"))
areas = [
    ("genome", list(old)),
    ("X_all", [k for k in old if k[0] == "X"]),
    ("X_hom", [k for k in old if k[0] == "X" and old[k][4] == "hom"]),
    ("X_het", [k for k in old if k[0] == "X" and old[k][4] == "het"]),
    ("X_nonPAR_CN1_het", list(xs)),
    ("remainder", [k for k in old if k not in xs]),
]
save(
    "whole",
    "area N TG pct TG_untested",
    [
        (
            label,
            len(z),
            count(z, "TG"),
            rnd(100 * count(z, "TG") / len(z)),
            sum(kind[k] == "TG" and old[k][6] == "N/A" for k in z),
        )
        for label, z in areas
    ],
)
assert count(old, "TG") == 1891 and len(xs) == 177
