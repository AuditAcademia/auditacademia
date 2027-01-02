"""Independent check of Schwiter et al. 2023 (PMID 37542411), Tables 1-3. Python 3 standard library.

Rows were typed from the journal PDF (pp. 4, 7, 8, 9) and compared with page images.
Nothing here is imported or copied from the review's recount.py.
"""
from fractions import Fraction
from itertools import combinations
from math import comb
from statistics import mean, median


def fisher(a, n, b, m):
    """Two-sided Fisher exact p (sum of tables no more probable than the observed one)."""
    k, den = a + b, comb(n + m, a + b)
    w = {x: comb(n, x) * comb(m, k - x) for x in range(max(0, k - m), min(n, k) + 1)}
    return Fraction(sum(v for v in w.values() if v <= w[a]), den)


def line(label, a, n, b, m, printed=""):
    print(f"  {label:<46} {a}/{n} vs {b}/{m}   p = {float(fisher(a, n, b, m)):.6f}   {printed}")


print("1. Headline by listing every pair of people (0-23 screened, 24-71 controls)")
both = one = none = 0
for i, j in combinations(range(72), 2):
    s = (i < 24) + (j < 24)
    both, one, none = both + (s == 2), one + (s == 1), none + (s == 0)
total = both + one + none
print(f"  pairs: both screened {both}, one each {one}, both controls {none}, total {total}")
print(f"  two-sided p = {both}/{total} = {both / total:.6f}; printed P < .0001; alpha .01")
assert Fraction(both, total) == fisher(2, 24, 0, 48)

print("\n2. Varying the number of screened people with polyposis, controls staying at 0/48")
for k in range(1, 9):
    p = float(fisher(k, 24, 0, 48))
    print(f"  {k}/24 vs 0/48  p = {p:.6f}{'  below .01' if p < .01 else ''}{'  below .0001' if p < .0001 else ''}")
print("  Status is unknown or not pathology-verified for P2 (no colonoscopy), P6 (count unknown),")
print("  P5 (post-colectomy, report missing) and P16 (no colonoscopy, colectomy for CRC): at most 6/24.")
line(">=10 adenomas if P6 also had ten or more", 3, 22, 0, 25, "printed .21 uses 2/22")

# id, age at result, age at review, sex, colonoscopies, adenomas, colectomy, cancers, region
# adenomas: number, None = unknown; P3 ">100", P4 ">10", P6 ">1, Unknown"
T1 = [
    ("P1", 57, 58, "M", 3, 0, 0, [], "C"), ("P2", 39, 40, "F", 0, None, 0, [], "C"),
    ("P3", 27, 28, "M", 1, 101, 0, [], "C"), ("P4", 36, 40, "F", 7, 11, 0, ["thyroid"], "C"),
    ("P5", 40, 42, "F", 1, 0, 1, [], "C"), ("P6", 38, 39, "F", 1, 2, 0, [], "C"),
    ("P7", 39, 43, "F", 4, 1, 0, [], "A"), ("P8", 40, 44, "F", 1, 5, 0, [], "A"),
    ("P9", 39, 45, "M", 3, 0, 0, [], "A"), ("P10", 55, 59, "F", 3, 2, 0, [], "A"),
    ("P11", 56, 60, "F", 3, 7, 0, [], "A"), ("P12", 59, 63, "F", 2, 0, 0, [], "A"),
    ("P13", 63, 66, "M", 2, 0, 0, ["BCC"], "A"), ("P14", 65, 68, "F", 1, 0, 0, ["lung"], "A"),
    ("P15", 83, 86, "M", 3, 2, 0, [], "A"), ("P16", 72, 73, "F", 0, None, 1, ["CRC"], "A"),
    ("P17", 60, 61, "M", 4, 6, 1, ["CRC"], "A"), ("P18", 53, 54, "F", 4, 0, 0, [], "A"),
    ("P19", 69, 70, "M", 2, 0, 0, ["BCC"], "A"), ("P20", 42, 43, "F", 1, 0, 0, [], "A"),
    ("P21", 42, 43, "F", 2, 1, 0, [], "A"), ("P22", 43, 44, "F", 1, 1, 0, [], "A"),
    ("P23", 66, 67, "F", 1, 0, 0, [], "A"), ("P24", 83, 83, "F", 4, 2, 0, [], "A"),
]
print("\n3. Table 1 rebuilt against the abstract, text and Table 3")
ages = sorted(r[1] for r in T1)
print(f"  age at result: middle values {ages[11]}, {ages[12]}, median {median(ages)}, mean {mean(ages):.2f} (printed 53 and 52.7)")
rev = [r[2] for r in T1]
print(f"  age at review: median {median(rev)}, range {min(rev)}-{max(rev)} (Table 3 'current age' 55.5, 28-86)")
for name, reg in (("attenuated", "A"), ("classic", "C"), ("all", "AC")):
    g = [r for r in T1 if r[8] in reg]
    ad = [r[5] for r in g if r[5] is not None]
    print(f"  {name:<10} n={len(g)}  0: {sum(x == 0 for x in ad)}  1-9: {sum(0 < x < 10 for x in ad)}  >=10: {sum(x >= 10 for x in ad)}"
          f"  no count: {len(g) - len(ad)}  colectomy: {sum(r[6] for r in g)}"
          f"  any cancer incl. BCC: {sum(bool(r[7]) for r in g)}, excl. BCC: {sum(any(c != 'BCC' for c in r[7]) for r in g)}")
print("  Table 3 prints any cancer as 4 attenuated, 1 classic, 5 overall; 0 and 1-9 adenomas overall as 11 and 9.")
line("any cancer as printed", 5, 24, 2, 48, "printed .037")
line("any cancer counting both BCC", 6, 24, 2, 48)
line("any cancer counting neither BCC", 4, 24, 2, 48)

# id, age at review, polyposis, colectomy, cancers, desmoid
T2 = [
    ("C1", 45, 1, 1, ["thyroid"], 1), ("C2", 28, 1, 1, ["in situ"], 0), ("C3", 57, 1, 1, [], 0),
    ("C4", 53, 1, 1, ["CRC"], 0), ("C5", 43, 0, 1, ["CRC"], 0), ("C6", 63, 1, 1, ["CRC"], 0),
    ("C7", 64, 1, 0, ["prostate"], 0), ("C8", 40, 1, 1, ["CRC", "thyroid"], 1), ("C9", 59, 1, 1, [], 0),
    ("C10", 40, 1, 1, [], 0), ("C11", 67, 1, 1, [], 0), ("C12", 55, 0, 0, [], 0),
    ("C13", 38, 1, 0, [], 0), ("C14", 33, 1, 1, [], 0), ("C15", 64, 1, 0, [], 0),
    ("C16", 47, 1, 1, [], 0), ("C17", 66, 1, 1, ["CRC"], 0), ("C18", 69, 1, 1, [], 0),
    ("C19", 49, 1, 1, ["thyroid"], 1), ("C20", 44, 1, 1, [], 0), ("C21", 87, 1, 1, ["in situ"], 0),
    ("C22", 62, 1, 1, ["prostate"], 0), ("C23", 40, 1, 1, [], 0), ("C24", 43, 1, 1, ["CRC"], 0),
]
print("\n4. Table 2 rebuilt against the clinical FAP column of Table 3 (carcinoma in situ not counted as cancer)")


def tally(rows):
    inv = [[c for c in r[4] if c != "in situ"] for r in rows]
    return [sum(r[2] for r in rows), sum(r[3] for r in rows), sum(map(bool, inv)),
            sum("CRC" in c for c in inv), sum("thyroid" in c for c in inv), sum(r[5] for r in rows)]


names = ["polyposis", "colectomy", "any cancer", "CRC", "thyroid", "extracolonic (desmoid)"]
printed = [22, 19, 9, 5, 2, 2]
full = tally(T2)
print(f"  {'':<24}Table 3   Table 2   without C8")
for n, p, f, w in zip(names, printed, full, tally([r for r in T2 if r[0] != "C8"])):
    print(f"  {n:<24}{p:>7}{f:>10}{w:>13}")
fits = [r[0] for r in T2 if tally([x for x in T2 if x is not r])[1:] == printed[1:]]
print(f"  single rows whose omission gives all five lower printed counts: {fits}")
print("  Omitting C8 would give 21 with polyposis, so C8 was not simply left out of the whole column.")
line("classic vs FAP, colectomy, printed counts", 1, 6, 19, 24, "printed .009")
line("classic vs FAP, colectomy, Table 2 counts", 1, 6, 20, 24)
line("classic vs FAP, any cancer, Table 2 counts", 1, 6, 10, 24, "printed .63")
line("classic vs FAP, CRC, Table 2 counts", 0, 6, 6, 24, "printed .55")
line("classic vs FAP, thyroid, Table 2 counts", 1, 6, 3, 24, "printed .50")

print("\n5. Table 3 p-values from Table 3's own counts")
for label, a, n, b, m, p in [
    ("all vs controls, polyposis", 2, 24, 0, 48, "<.0001"), ("all vs controls, >=10 adenomas", 2, 22, 0, 25, ".21"),
    ("all vs controls, colectomy", 3, 24, 0, 48, ".034"), ("all vs controls, any cancer", 5, 24, 2, 48, ".037"),
    ("classic vs FAP, polyposis", 2, 6, 22, 24, ".007"), ("classic vs FAP, >=10 adenomas", 2, 5, 11, 13, ".099"),
    ("classic vs FAP, colectomy", 1, 6, 19, 24, ".009"), ("classic vs FAP, any cancer", 1, 6, 9, 24, ".63"),
    ("classic vs FAP, CRC", 0, 6, 5, 24, ".55"), ("classic vs FAP, thyroid", 1, 6, 2, 24, ".50"),
    ("classic vs FAP, extracolonic", 1, 6, 2, 24, ".50"), ("attenuated vs controls, colectomy", 2, 18, 0, 36, ".11"),
]:
    line(label, a, n, b, m, "printed " + p)
print(f"  prevalence: 47/130048 = 1 in {130048 / 47:.0f} (printed 1 in 2800)")
smallest = min((Fraction(comb(n, 2), comb(n + m, 2)), n, m) for n in range(2, 25) for m in range(1, 49))
print(f"  smallest p keeping 2 and 0 events after any exclusions: {smallest[0]} at {smallest[1]} vs {smallest[2]}")
