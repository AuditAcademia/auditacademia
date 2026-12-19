"""Minimum crossings of illustrative raw ratios in Figure 1a of Zack et al.

Python 3.10+, PyMuPDF 1.25.1. Pass the ten-page PDF as the first argument.
The optional second argument is an aggregate CSV output path. Individual
coordinates and artificial pairings stay in memory. No patient IDs are used.
"""

import argparse
import csv
import hashlib
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from itertools import groupby, permutations
from pathlib import Path

import pymupdf


PAPER = "686fbba3af9173dcdb9e885081e14e19757aff7293943c44978c23977b597e75"
LINEAGES = "LUAD LUSC HNSC KIRC BRCA BLCA CRC UCEC GBM OV".split()
MODES = ("axis", "tick_endpoints", "piecewise_ticks")


def center(path):
    r = path["rect"]
    return (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2


def is_dot(path, diameter):
    r = path["rect"]
    return (len(path["items"]) == 4 and all(op[0] == "c" for op in path["items"])
            and round(r.width, 2) == diameter and round(r.height, 2) == diameter)


def read_margins(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PAPER:
        raise ValueError("Input differs from the audited 10-page publication PDF.")
    with pymupdf.open(pdf) as doc:
        paths = doc[1].get_drawings()
    # The first panel uses contiguous runs of purity dots. At three panel
    # boundaries the last and first dots trade x order within 0.005 points.
    runs = [list(run) for tag, run in groupby(paths, lambda d: is_dot(d, 1.22))
            if tag]
    dividers = sorted(d["rect"].x0 for d in paths
                      if 344 < d["rect"].x0 < 492 and d["rect"].width < .01
                      and 97 < d["rect"].height < 98)
    assert len(runs) == len(LINEAGES) == len(dividers) + 1
    ploidy = [[] for _ in LINEAGES]
    for path in paths:
        if is_dot(path, .54):
            x, y = center(path)
            assert 338 < x < 493 and 107 < y < 203
            ploidy[bisect_right(dividers, x)].append(y)

    margins = {}
    edges = [338.5856, *dividers, 492.3646]
    for i, (name, run, t) in enumerate(zip(LINEAGES, runs, ploidy, strict=True)):
        xy = list(map(center, run))
        assert all(edges[i] - .04 < x < edges[i+1] + .04 and 69 < y < 102
                   for x, y in xy)
        assert len(xy) == len(t)
        margins[name] = ([y for _, y in xy], t)
    assert sum(len(t) for _, t in margins.values()) == 3847
    return margins


def calibrate(margins, mode):
    # Coordinates in PDF points, measured down from the page top. Work in
    # millipoints for the tick positions. Retain the dot centers as supplied.
    def purity(y):
        y = F(y) * 1000
        if mode == "axis":
            value = (101621 - y) / 32546
        elif mode == "tick_endpoints":
            value = (101621 - y) / (101621 - 69325)
        elif y >= 85348:
            value = (101621 - y) / (2 * (101621 - 85348))
        else:
            value = F(1, 2) + (85348 - y) / (2 * (85348 - 69325))
        return min(F(1), value)

    def ploidy(y):
        y = F(y) * 1000
        if y <= 107250:  # dots plotted at the 5+ tick
            return F(5)
        if mode == "axis":
            return 1 + (202547 - y) / 23833
        if mode == "tick_endpoints":
            return 1 + 4 * (202547 - y) / (202547 - 107250)
        ticks = (202547, 178714, 154881, 131049, 107250)
        for i, (bottom, top) in enumerate(zip(ticks, ticks[1:]), start=1):
            if bottom >= y > top:
                return i + (bottom - y) / (bottom - top)
        raise ValueError("Ploidy outside plot")

    return {key: (sorted(map(purity, a)), sorted(map(ploidy, t), reverse=True))
            for key, (a, t) in margins.items()}


def direct_count(a, t, limit):
    # This version evaluates the printed formula directly at R = 1.
    return sum(1 / x - 2 * (1 - x) / (x * y) > limit
               for x, y in zip(a, t, strict=True))


def minimum(a, t, limit):
    """Sorted ascending purities, descending ploidies. Strictly above limit."""
    n = len(a)
    best, certificate = 0, None
    for k, tau in enumerate(t, 1):
        if tau <= 2:
            break
        cutoff = (tau - 2) / (limit * tau - 2)
        low = bisect_left(a, cutoff)
        forced = k + low - n
        if forced > best:
            best = forced
            certificate = (k, low, tau, cutoff)

    # The upper bound is an explicit assignment attaining the lower bound.
    # Pair t[best:] to the largest available purities, highest to highest.
    assert direct_count(a[::-1], t[best:] + t[:best], limit) == best
    return best, certificate


def small_test():
    # Exhaust every assignment for a small example including equalities.
    a = [F(s) for s in (".25", ".35", ".5", ".5", ".9", "1")]
    t = [F(s) for s in ("5", "4", "4", "3", "2", "1.5")]
    for limit in map(F, ("1.10", "1.30", "1.50")):
        brute = min(direct_count(p, t, limit) for p in permutations(a))
        assert minimum(a, t, limit)[0] == brute


def audit(margins):
    records = []
    for mode in MODES:
        calibrated = calibrate(margins, mode)
        print(f"{mode} | shift | >1.10 | >1.30")
        for shift in map(F, ("0", ".02", ".03", ".05")):
            totals = []
            for limit in map(F, ("1.10", "1.30")):
                total = 0
                for name, (a, t) in calibrated.items():
                    aa = [min(F(1), x + shift) for x in a]
                    tt = [y - shift for y in t]
                    count, cert = minimum(aa, tt, limit)
                    total += count
                    witness = [""] * 4
                    if cert:
                        k, low, tau, cutoff = cert
                        witness = [k, low, f"{float(tau):.9f}", f"{float(cutoff):.9f}"]
                    records.append([mode, f"{float(shift):.2f}", f"{float(limit):.2f}",
                                    name, len(a), count, *witness])
                totals.append(total)
            print(f"  {float(shift):.2f}  {totals[0]:4d}  {totals[1]:4d}")
    return records


def main():
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("csv", type=Path, nargs="?")
    args = parser.parse_args()
    small_test()
    rows = audit(read_margins(args.pdf))
    if args.csv:
        with args.csv.open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(["calibration", "shift", "ratio_limit", "lineage", "n",
                             "minimum_above_limit", "high_ploidy_count",
                             "low_purity_count", "shifted_ploidy_at_least",
                             "shifted_purity_below"])
            writer.writerows(rows)


if __name__ == "__main__":
    main()
