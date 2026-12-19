#!/usr/bin/env python3
"""Figure 7. Read published plot heights and check a binary concordance interpretation.
Python 3.10+. Only the PDF reader needs pypdf and Pillow. See methods.md for assumptions.
"""
import argparse
import csv
import hashlib
import statistics
from fractions import Fraction
from math import ceil, floor
from pathlib import Path

# Printed n by risk group and C from panels A and B, independently transcribed.
# Pixel coordinates (x at 5 y, y at S=1 and S=0) from the original image ticks.
PANELS = [
    ("NKI", "MFS", "18", 140, 155, .790, 173, 40, 265),
    ("NCI", "RFS", "18", 110, 69, .725, 484, 40, 265),
    ("Stockholm", "RFS", "18", 83, 76, .853, 837, 40, 265),
    ("NKI", "MFS", "70", 174, 121, .767, 177, 330, 553),
    ("NCI", "RFS", "70", 99, 80, .819, 488, 329, 552),
    ("Stockholm", "RFS", "70", 99, 60, .721, 841, 329, 552),
]


def read_image(path):
    from pypdf import PdfReader

    page = PdfReader(path).pages[9]
    return next(i.image.convert("RGB") for i in page.images if i.image.size == (996, 814))


def height(image, x, top, bottom, high):
    """Median y of colored pixels within ±2 columns. Use exact fractions for bounds."""
    pixels = image.load()
    hits = []
    for u in range(x-2, x+3):
        for y in range(top-2, top+150):
            r, g, b = pixels[u, y]
            signal = r - max(g, b) > 70 if high else g - max(r, b) > 36
            if signal:
                hits.append(y)
    if not hits:
        raise ValueError(f"No curve found at x={x}")
    return (bottom-Fraction(statistics.median(hits))) / (bottom-top)


def limits(n, s, error, censored):
    """Lower bounds for failures by 5 years and subsequent survivors at risk."""
    failures = max(0, ceil((n-censored)*(1-s-error)))
    survivors = max(0, ceil(n*(s-error))-censored)
    return failures, survivors


def bound(nl, nh, low, high, last, error, censored):
    """Maximize correct comparisons, minimize discordances and same-label ties."""
    el, rl = limits(nl, low, error, censored)
    eh, rh = limits(nh, high, error, censored)
    total_high_events_max = min(nh, floor(nh*(1-last+error)))
    correct_max = total_high_events_max * nl
    wrong_min = el * rh
    tied_min = el * rl + eh * rh
    denom = correct_max + wrong_min + tied_min
    upper = max(.5, (correct_max + tied_min/2)/denom) if denom else 1.
    return dict(max_early_censored_per_group=censored, vertical_tolerance=float(error),
                low_events_min=el, high_events_min=eh, low_at_risk_min=rl, high_at_risk_min=rh,
                total_high_events_max=total_high_events_max, concordant_max=correct_max,
                discordant_min=wrong_min, same_label_min=tied_min, binary_c_upper=round(upper, 6))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("article", type=Path)
    cli.add_argument("--out", type=Path, default=Path("."))
    args = cli.parse_args()
    print("Article SHA256", hashlib.sha256(args.article.read_bytes()).hexdigest())
    image = read_image(args.article)
    curves, checks = [], []
    for site, endpoint, genes, nl, nh, c, x, top, bottom in PANELS:
        low, high = (height(image, x, top, bottom, flag) for flag in (False, True))
        curves.append(dict(cohort=site, outcome=endpoint, genes=genes, total=nl+nh,
                           high_group_fraction=round(nh/(nl+nh), 4),
                           low_group_survival_5y=round(float(low), 4),
                           high_group_survival_5y=round(float(high), 4),
                           gap_percentage_points=round(float(low-high)*100, 1),
                           reported_c_18_minus_70=round(
                               next(p[5] for p in PANELS if p[0] == site and p[2] == "18") -
                               next(p[5] for p in PANELS if p[0] == site and p[2] == "70"), 3)))
        if (site, genes) == ("Stockholm", "18"):
            last = height(image, 942, top, bottom, True)
            for pct in (2, 3, 4, 5):
                for k in (0, 5, 10, 15, 20):
                    result = bound(nl, nh, low, high, last, Fraction(pct, 100), k)
                    checks.append(dict(high_final_survival=round(float(last), 4), **result,
                                       below_printed_c_rounding=result["binary_c_upper"] < c-.0005))
    args.out.mkdir(exist_ok=True, parents=True)
    write_csv(args.out/"figure7_curves.csv", curves)
    write_csv(args.out/"figure7_bounds.csv", checks)


if __name__ == "__main__":
    main()
