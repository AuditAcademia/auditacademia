"""Independent stdlib checks of the Carter et al. (2012) headline and sample counts.

Inputs (publisher supplementary files, hashes recorded in README.md):
  S1.txt  Supplementary File 1, 3,155 specimens (MOESM15)
  S2.txt  Supplementary File 2, 219,538 segments (MOESM16)
Run: python3 -I -B verify.py S1.txt S2.txt
"""
import collections
import csv
import hashlib
import math
import sys
from pathlib import Path


def check_sha(path, expected):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == expected, (path.name, digest)


S1, S2 = (Path(p) for p in sys.argv[1:])
check_sha(S1, "b9461a25d50c5b68f92cc464724d9110730deed90c14a5df7e15e66721c18895")
check_sha(S2, "226441823193a0e7e532bf6f6deb6f9fdef9eccc6ac7fdb3f1192b6b5ea772e7")

rows = list(csv.DictReader(S1.open(encoding="utf8", newline=""), delimiter="\t"))
assert len(rows) == 3155
numeric = [r for r in rows if r["purity"] != "NA"]
assert len(numeric) == 2420
assert sum(int(float(r["Coverage for 80% power"])) <= 30 for r in numeric) == 2024

q = 0.001 / 3
A = 5e-7


def pmf(n, f, m):
    return math.comb(n, m) * f**m * (1 - f) ** (n - m)


def tail(n, f, k):
    return sum(pmf(n, f, m) for m in range(k, n + 1))


def printed_power(n, f):
    k = next((kk for kk in range(1, n + 1) if tail(n, q, kk) <= A), None)
    if k is None:
        return None, None, None
    Tk, Tkm1 = tail(n, q, k), tail(n, q, k - 1)
    d = (A - Tk) / (Tkm1 - Tk)
    return k, d, tail(n, f, k) + d * pmf(n, f, k)


k, d, p = printed_power(4, 0.89)
assert k == 3 and abs(d - 0.7502779352592911) < 1e-14
assert abs(tail(4, 0.89, 3) - 0.93760877) < 1e-14
assert abs(p - 1.1703347517263951) < 1e-12
corrected = tail(4, 0.89, 3) + d * pmf(4, 0.89, 2)
assert abs(corrected - 0.980754598072871) < 1e-12
print(
    "MFH664 line 1630: n=4 f=0.89 k=3 d=%.16f strict=%.8f printed=%.8f "
    "corrected=%.8f" % (d, tail(4, 0.89, 3), p, corrected)
)

bad = []
skipped = 0
for line, r in enumerate(rows, 2):
    if r["purity"] == "NA":
        continue
    n = int(float(r["Coverage for 80% power"]))
    f = float(r["Delta"])  # clonal single-copy allelic fraction delta
    if n < 1 or not 0 <= f <= 1:
        continue
    kk, dd, pp = printed_power(n, f)
    if kk is None:
        skipped += 1
    elif pp > 1:
        bad.append((line, r["SAMPLE_NAME"], n, f, kk, pp))
assert len(bad) == 7 and skipped == 0
assert {x[1] for x in bad} == {
    "LouNH91", "SM-11SM", "MFH664", "PO-103T",
    "Meso 1028/507", "TH7 redissection_02", "TCGA-02-0271-01A-01D-0275-01",
}
print("rows with printed power > 1:", len(bad))
for item in bad:
    print("  line %d %s n=%d f=%.2f k=%d printed=%.10f" % item)

# Segment linkage and Figure 6c / 6d sample counts.
segs = collections.Counter()
with S2.open(encoding="utf8", newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        segs[r["Sample"]] += 1
assert sum(segs.values()) == 219538 and len(segs) == 2253
linked = [r for r in numeric if r["ARRAY"] in segs]
assert len(linked) == 2252
assert sum(r["ARRAY"] not in segs for r in numeric) == 168
yz = next(r for r in rows if r["SAMPLE_NAME"] == "SM-11YZ")
assert yz["purity"] == "NA" and segs[yz["ARRAY"]] == 85
m1244 = next(r for r in rows if r["SAMPLE_NAME"] == "SM-1244")
assert m1244["purity"] == "0.89" and m1244["call status"] == "low purity"
assert m1244["ARRAY"] not in segs

primary = [r for r in linked if r["TUMOR_TYPE"] == "Primary"]
assert len(primary) == 1943
positive = lambda r: r["sample_WGD"] in ("1", "2")
assert sum(positive(r) for r in linked) == 996
groups = collections.defaultdict(lambda: [0, 0])
for r in primary:
    g = groups[r["GROUP"]]
    g[0] += 1
    g[1] += positive(r)
assert len(groups) == 21
assert groups["Colorectal Cancer"] == [100, 49]
assert groups["TCGA - GBM"] == [168, 20]
assert groups["Breast Cancer"] == [84, 43]
hc = [r for r in primary if r["call status"] in ("high entropy", "high non-clonal")]
called = [r for r in primary if r["call status"] == "called"]
assert len(hc) == 109 and sum(positive(r) for r in hc) == 94
assert len(called) == 1834 and sum(positive(r) for r in called) == 666
print(
    "S1/S2: 2,420 numeric; 2,252 linked arrays (168 without segments); "
    "1,943 linked primary in 21 groups"
)
print("Figure 6c/6d counts: colorectal 49/100; GBM 20/168; breast 43/84; "
      "high entropy/non-clonal 94/109; called 666/1,834")

# NF1: two-sided Fisher (probability ordering) for 13/93 versus 2/121.
def hypergeom(a, row1, col1, total):
    return math.comb(row1, a) * math.comb(total - row1, col1 - a) / math.comb(total, col1)


def fisher_two_sided(a, row1, col1, row2):
    total = row1 + row2
    observed = hypergeom(a, row1, col1, total)
    lo = max(0, col1 - row2)
    hi = min(row1, col1)
    return sum(
        probability
        for k in range(lo, hi + 1)
        if (probability := hypergeom(k, row1, col1, total)) <= observed + 1e-15
    )


p_nf1 = fisher_two_sided(13, 93, 15, 121)
assert abs(p_nf1 - 0.0006241446999355996) < 1e-12
span = [fisher_two_sided(13, 93, 15, row2) for row2 in (97, 100, 105, 109)]
assert abs(min(span) - 0.0019264602489504827) < 1e-12
assert abs(max(span) - 0.0024846699326069453) < 1e-12
print("NF1 Fisher P (13/93 vs 2/121) = %.8f; 97-109 eligible doubled gives %.5f-%.5f"
      % (p_nf1, min(span), max(span)))
print("ALL INDEPENDENT CHECKS PASS")
