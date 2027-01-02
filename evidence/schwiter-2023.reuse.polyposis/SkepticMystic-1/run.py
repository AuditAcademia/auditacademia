"""Schwiter et al. 2023, Table 3, p. 9. Python 3 standard library. python3 -I run.py"""
from itertools import combinations
from math import comb


def fisher(a, n, b, m):
    k = a + b
    w = {x: comb(n, x) * comb(m, k - x) for x in range(max(0, k - m), min(n, k) + 1)}
    return sum(v for v in w.values() if v <= w[a]) / comb(n + m, k)


# Two diagnoses among 72 people: 0-23 screened, 24-71 controls.
split = {2: 0, 1: 0, 0: 0}
for i, j in combinations(range(72), 2):
    split[(i < 24) + (j < 24)] += 1
total = sum(split.values())
for s, label in ((2, "both screened"), (1, "one in each group"), (0, "both controls")):
    print(f"{label:<18} {split[s]:>5} of {total} = {split[s] / total:.6f}")
print(f"Clinical polyposis 2/24 vs 0/48: two-sided Fisher p = {fisher(2, 24, 0, 48):.6f} (printed P < .0001)")
assert abs(fisher(2, 24, 0, 48) - split[2] / total) < 1e-12

# People with no colonoscopy in the EHR leave the adenoma row: 24 - 2 and 48 - 23.
print(f"At least 10 adenomas {2}/{24 - 2} vs 0/{48 - 23}: two-sided Fisher p = {fisher(2, 22, 0, 25):.6f} (printed .21)")
print(f"Controls seen with zero adenomas: 18. Controls never examined in the EHR: 23. 18 + 7 + 23 = {18 + 7 + 23}")
print(f"Variant prevalence 47/130,048 = 1 in {130048 / 47:.0f} (printed 1 in 2800)")
