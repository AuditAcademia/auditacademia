"""Applies the target-lesion definitions printed on pp. 232-233 of RECIST 1.1 (Eisenhauer et al. 2009)
to small worked examples. Standard library only. Run: python rules.py

CR  every non-nodal target lesion gone, every target node under 10 mm short axis
PR  sum at least 30% below the baseline sum
PD  sum at least 20% above the smallest earlier sum, and at least 5 mm above it
Each definition is tested on its own, so a visit can meet more than one.
"""
import math
import random

EPS = 1e-9


def met(lesions, baseline_sum, nadir, nodes):
    s = sum(lesions)
    out = []
    if all((x < 10) if nodes else (x == 0) for x in lesions):
        out.append("CR")
    if s <= 0.7 * baseline_sum + EPS:
        out.append("PR")
    if s >= 1.2 * nadir - EPS and s - nadir >= 5 - EPS:
        out.append("PD")
    return out or ["SD"]


def show(title, visits, nodes=False):
    print(title)
    sums = [sum(v) for v in visits]
    cubes = [sum(x ** 3 for x in v) for v in visits]
    for t in range(1, len(visits)):
        nadir = min(sums[:t])
        print(f"  visit {t}: sum {sums[t]:.1f} mm, from baseline {sums[t]/sums[0]-1:+.1%}, from smallest {sums[t]/nadir-1:+.1%} "
              f"({sums[t]-nadir:+.1f} mm); sum of cubes from baseline {cubes[t]/cubes[0]-1:+.1%}; meets {' and '.join(met(visits[t], sums[0], nadir, nodes))}")


print("1. One visit can meet two definitions")
show(" 100 > 50 > 65 mm", [[100], [50], [65]])
show(" two nodes 18+18 > 4+4 > 7+7 mm", [[18, 18], [4, 4], [7, 7]], nodes=True)

print("\n2. The 5 mm default for a lesion 'too small to measure'")
show(" 10+10 > 2+2 > both fainter, recorded as 5+5 mm", [[10, 10], [2, 2], [5, 5]])
show(" the same with one lesion: 10 > 2 > 5 mm", [[10], [2], [5]])

print("\n3. Lesions that fragment, spheres assumed")
for k in (2, 3):
    print(f" one sphere into {k} equal spheres, volume unchanged: sum of diameters {k ** (2/3) - 1:+.1%}")
show(" 25 mm > 15+15 mm", [[25], [15, 15]])

print("\n4. Response is read from baseline, progression from the smallest sum")
show(" 100 > 80 > 96 mm", [[100], [80], [96]])
show(" 100 > 119 mm", [[100], [119]])

print("\n5. Growth needed for PD in one sphere, by smallest size on study")
print(f" the 20% rule alone: {1.2 ** 3 - 1:+.1%} volume (the paper prints 73%)")
for s in (25, 15, 10, 5):
    print(f" smallest {s} mm: {max(1.2, (s + 5) / s) ** 3 - 1:+.1%} volume")

print("\n6. Measurement error alone, illustration only: unchanging 60 mm sum, independent normal error, 40,000 runs")
rng = random.Random(1)
for sd in (0.03, 0.05, 0.07):
    row = []
    for scans in (4, 8, 16):
        hits = 0
        for _ in range(40000):
            nadir = 60 * (1 + rng.gauss(0, sd))
            for _ in range(scans):
                s = 60 * (1 + rng.gauss(0, sd))
                if s >= 1.2 * nadir and s - nadir >= 5:
                    hits += 1
                    break
                nadir = min(nadir, s)
        row.append(f"{scans} scans {hits / 40000:.0%}")
    print(f" error SD {sd:.0%} of the sum, ever called PD: " + ", ".join(row))
