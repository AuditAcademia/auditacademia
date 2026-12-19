"""Audit published mouse endpoints in Scott et al., Cancer Cell 20 (2011), 92-103.

Usage: python mouse_audit.py [--pdf ARTICLE.pdf] [--out DIRECTORY]
Requires Python >=3.10 and SciPy 1.15.3 or compatible. Optional native-raster checks require PyMuPDF.
Inputs below are aggregate readings of the figures. No animal records are assumed
available. The two ACP5 displays in Figure 3 are never pooled.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, erfc, prod, sqrt
from pathlib import Path
from statistics import NormalDist, mean

from scipy import stats


@dataclass(frozen=True)
class Panel:
    figure: str
    gene: str
    label: str  # printed log-rank p or bound
    points: tuple[tuple[int, int], ...]  # x of drop, y of subsequent plateau
    supplied_n: tuple[int, int] | None = None  # test, control


# Native figure pixels, zero based from upper left. See mouse_methods.md.
# x origin, x at final labeled tick, final week, y at 100%, y at 0%
AXES = {
    "3B": (704, 976.5, 30, 27.5, 271.5),
    "3D": (426.5, 758.5, 30, 378.5, 635.5),
    "4B": (90, 343.5, 15, 567.5, 777),
}
PANELS = (
    Panel("3B", "ACP5", "0.0012", ((840, 173), (868, 198)), (10, 10)),
    Panel("3D", "VSIG4", "0.0122", ((603, 403), (614, 506))),
    Panel("3D", "HSF1", "0.0293", ((614, 481),)),
    Panel("3D", "ACP5", "0.0671", ((614, 455),)),
    Panel("3D", "HOXA1", "0.0064", ((515, 451), (559, 488), (614, 525))),
    Panel("3D", "NDC80", "0.0008", ((515, 442), (526, 506), (548, 571))),
    Panel("3D", "FSCN1", "<0.0001", ((537, 488), (548, 562), (570, 599), (614, 635))),
    Panel("4B", "ACP5", "0.0003", ((259, 661), (276, 708), (293, 755)), (9, 8)),
)
# Figure 4A caption, and Figure 4B events reported on journal p. 97
MELANOMA = ((2, 5), (0, 5))  # (positive, examined) for ACP5 and control
MAMMARY = ((8, 9), (0, 8))


def verify_figure_locations(pdf: Path) -> None:
    """Optional spot checks on the journal PDF. No images are written to disk."""
    import fitz

    with fitz.open(pdf) as doc:
        for page, height in [(6, 716), (7, 830)]:
            refs = [
                im[0] for im in doc[page - 1].get_images() if im[2:4] == (996, height)
            ]
            if len(refs) != 1:
                raise ValueError(f"Expected journal figure raster on PDF page {page}")
            pix = fitz.Pixmap(doc, refs[0])
            for panel in PANELS:
                if (panel.figure == "4B") != (page == 7):
                    continue
                for x, y in panel.points:
                    # Overlaid colors make some exact segment assignments ambiguous.
                    rgb = pix.pixel(x, y)
                    if max(rgb) - min(rgb) < 25:
                        raise ValueError(
                            f"Review color at {panel.figure} {panel.gene} {x},{y}"
                        )
            if page == 7:
                # Check isolated extremes and one interior mark in each size series.
                for x, y in [
                    (153, 408),
                    (125, 417),
                    (153, 449),
                    (259, 413),
                    (271, 417),
                    (265, 431),
                ]:
                    if max(pix.pixel(x, y)) > 100:
                        raise ValueError(f"Review size mark at {x},{y}")


def logrank(a: int, b: int, drops, allocated, controls_at_risk=None) -> tuple[F, F]:
    """Return signed score and squared standardized log-rank statistic.

    Each entry in allocated counts events assigned to arm A at that pooled drop.
    An optional control schedule applies to observed all-A events only.
    """
    u = v = F(0)
    for j, (d, x) in enumerate(zip(drops, allocated, strict=True)):
        if controls_at_risk is not None:
            b = controls_at_risk[j]
        n = a + b
        u += x - F(d * a, n)
        if n > 1:
            v += F(d * a * b * (n - d), n * n * (n - 1))
        a -= x
        b -= d - x
    return u, u * u / v if v else F(0)


def asymptotic(a: int, b: int, drops, schedule=None) -> float:
    chi_sq = logrank(a, b, drops, drops, schedule)[1]
    return erfc(sqrt(float(chi_sq) / 2))


def exact(a: int, b: int, drops, early_test=0) -> dict:
    """Exact label permutations grouped by how many A labels occupy each time."""
    u, q = logrank(a, b, drops, drops)
    # Optional early losses are in A in the observed allocation only. Under the
    # joint exchangeability sensitivity model the losses are also relabeled.
    total = comb(a + b + early_test, a + early_test)
    late = a + b - sum(drops)
    denominator = extreme_q = extreme_u = upper = 0
    for xs in product(*(range(d + 1) for d in drops)):
        weight_events = prod(comb(d, x) for d, x in zip(drops, xs))
        for i in range(early_test + 1):
            risk_a = a + early_test - i
            rest = risk_a - sum(xs)
            if not 0 <= rest <= late:
                continue
            weight = comb(early_test, i) * comb(late, rest) * weight_events
            xu, xq = logrank(risk_a, a + b - risk_a, drops, xs)
            denominator += weight
            extreme_q += weight * (xq >= q)
            extreme_u += weight * (abs(xu) >= abs(u))
            upper += weight * (xu >= u)
    assert denominator == total
    if not early_test:
        assert F(upper, total) == F(comb(a, sum(drops)), comb(a + b, sum(drops)))
    return dict(
        chi2=float(q),
        p_logrank=asymptotic(a, b, drops),
        extreme_permutations=extreme_q,
        permutations=total,
        p_exact_logrank=extreme_q / total,
        p_exact_abs_score=extreme_u / total,
        p_exact_upper_score=upper / total,
        p_double_smaller_score_tail=min(1.0, 2 * upper / total),
    )


def reads(panel: Panel, n: int, tolerance=3):
    """Nearest integer cumulative events assuming no prior censoring."""
    left, right, last_tick, top, bottom = AXES[panel.figure]
    previous = 0
    drops, weeks = [], []
    for x, y in panel.points:
        cumulative = round(n * (y - top) / (bottom - top))
        fitted = top + (bottom - top) * cumulative / n
        if abs(y - fitted) > tolerance or not previous < cumulative <= n:
            return None
        drops.append(cumulative - previous)
        weeks.append(round(last_tick * (x - left) / (right - left)))
        previous = cumulative
    return tuple(drops), tuple(weeks)


def matches(p: float, label: str) -> bool:
    return p < float(label[1:]) if label.startswith("<") else f"{p:.4f}" == label


def infer_3d(tolerance=3) -> dict:
    """Fit each curve and label, then require one common GFP risk-set size."""
    candidates = {}
    for panel in PANELS:
        if panel.figure != "3D":
            continue
        pairs = []
        for a in range(2, 31):
            reading = reads(panel, a, tolerance)
            if reading is None:
                continue
            for b in range(2, 31):
                if matches(asymptotic(a, b, reading[0]), panel.label):
                    pairs.append((a, b))
        candidates[panel.gene] = pairs
    shared = set.intersection(*({b for _, b in pairs} for pairs in candidates.values()))
    assert shared == {10}
    return {
        gene: sorted(a for a, b in pairs if b in shared)
        for gene, pairs in candidates.items()
    }


def early_losses(panel, n=10, step=0, survival=F(1)):
    """Enumerate candidate-arm risk sets with loss before any observed drop."""
    _, _, _, top, bottom = AXES[panel.figure]
    if step == len(panel.points):
        yield ()
        return
    for at_risk in range(1, n + 1):
        for count in range(1, at_risk + 1):
            after = survival * F(at_risk - count, at_risk)
            y = bottom - (bottom - top) * float(after)
            if abs(y - panel.points[step][1]) <= 3:
                for tail in early_losses(panel, at_risk - count, step + 1, after):
                    yield ((at_risk, count),) + tail


def check_losses(panel, a, b, drops):
    """Check all candidate-arm loss patterns starting from ten with ten fixed controls."""
    compatible = []
    for path in early_losses(panel):
        score, var = 0, 0
        for n, d in path:
            m = n + b
            score += d * b / m
            var += d * n * b * (m - d) / (m * m * (m - 1))
        if matches(erfc(score / sqrt(2 * var)), panel.label):
            compatible.append(path)
    assert len(compatible) == 1
    assert compatible[0] == tuple((a - sum(drops[:i]), d) for i, d in enumerate(drops))


def validate_logrank(a, b, drops, weeks, expected):
    """Independent library check of the asymptotic tied test."""
    times = [w for w, d in zip(weeks, drops) for _ in range(d)]
    end = max(times) + 1  # any time later than all drops gives the same test
    arm = stats.CensoredData(uncensored=times, right=[end] * (a - len(times)))
    controls = stats.CensoredData(right=[end] * b)
    assert abs(stats.logrank(arm, controls).pvalue - expected) < 1e-12


def wilson(events, n):
    z = NormalDist().inv_cdf(0.975)
    p, k = events / n, z * z / n
    delta = z * sqrt((p * (1 - p) + k / 4) / n)
    return (p + k / 2 - delta) / (1 + k), (p + k / 2 + delta) / (1 + k)


def binary(arm, control):
    """Risk difference with Newcombe score limits and Fisher probability ordering."""
    x, a = arm
    y, b = control
    p, r = x / a, y / b
    lo, hi = wilson(x, a)
    low, high = wilson(y, b)
    table = [[x, a - x], [y, b - y]]
    masses = [
        comb(a, k) * comb(b, x + y - k)
        for k in range(max(0, x + y - b), min(a, x + y) + 1)
    ]
    observed = comb(a, x) * comb(b, y)
    fisher = sum(w for w in masses if w <= observed) / sum(masses)
    assert abs(fisher - stats.fisher_exact(table).pvalue) < 1e-12
    odds_ci = stats.contingency.odds_ratio(table).confidence_interval()
    return dict(
        test_n=a,
        test_events=x,
        control_n=b,
        control_events=y,
        difference=p - r,
        score_95_low=p - r - sqrt((p - lo) ** 2 + (high - r) ** 2),
        score_95_high=p - r + sqrt((hi - p) ** 2 + (r - low) ** 2),
        conditional_or_95_low=odds_ci.low,
        conditional_or_95_high="unbounded"
        if odds_ci.high == float("inf")
        else odds_ci.high,
        p_fisher=fisher,
    )


def holm(rows, key, out):
    running = 0.0
    for i, row in enumerate(sorted(rows, key=lambda r: r[key])):
        running = max(running, (len(rows) - i) * row[key])
        row[out] = min(1.0, running)


def primary_size():
    """A compatible reading of Fig. 4B top, on a 0.1 cm grid."""
    test = [2.4] * 2 + [2.3, 2.2] + [2.1] * 4 + [2.0]
    control = [2.5, 2.3, 2.2] + [2.1] * 4 + [1.6]
    assert (len(test), len(control)) == (MAMMARY[0][1], MAMMARY[1][1])
    result = dict(
        unit="cm",
        test_mean=mean(test),
        control_mean=mean(control),
        difference=mean(test) - mean(control),
        reported_p=0.5289,
    )
    for name, equal in [("pooled", True), ("Welch", False)]:
        fit = stats.ttest_ind(test, control, equal_var=equal)
        result[name] = dict(
            t=float(fit.statistic),
            df=float(fit.df),
            p=float(fit.pvalue),
            ci_95=list(map(float, fit.confidence_interval())),
        )
    assert round(result["pooled"]["p"], 4) == result["reported_p"]
    return result


def control_schedule_check(a, b, drops, label):
    """Allow a flat control arm to lose members, with at least one to the end."""
    results = []
    for seq in combinations_with_replacement(range(1, b + 1), len(drops)):
        schedule = seq[::-1]
        results.append((schedule, asymptotic(a, b, drops, schedule)))
    return dict(
        schedules=len(results),
        p_min=min(p for _, p in results),
        p_max=max(p for _, p in results),
        schedules_matching_printed_p=[s for s, p in results if matches(p, label)],
    )


def build():
    potential = infer_3d()
    rows, full_enrollment = [], []
    sensitivity = dict(
        compatible_3D_test_n_at_10_controls=potential,
        tolerance_check={str(t): infer_3d(t) for t in (2, 4)},
        timing_scenarios={},
        primary_size_4B=primary_size(),
    )
    for panel in PANELS:
        a, b = panel.supplied_n or (min(potential[panel.gene]), 10)
        drops, weeks = reads(panel, a)
        endpoint = ((sum(drops), a), (0, b))
        if panel.figure == "4B":
            assert endpoint == MAMMARY
            sensitivity["control_schedules_4B"] = control_schedule_check(
                a, b, drops, panel.label
            )
        result = exact(a, b, drops)
        assert matches(result["p_logrank"], panel.label)
        validate_logrank(a, b, drops, weeks, result["p_logrank"])
        if panel.figure == "3D":
            check_losses(panel, a, b, drops)
            full = exact(a, b, drops, early_test=10 - a)
            full_enrollment.append(
                dict(
                    gene=panel.gene,
                    early_test_losses=10 - a,
                    p_exact=full["p_exact_logrank"],
                )
            )
        row = dict(
            figure=panel.figure,
            gene=panel.gene,
            endpoint="lung positive at necropsy"
            if panel.figure == "4B"
            else "primary tumor",
            n_source="reported" if panel.supplied_n else "inferred at risk",
            **binary(*endpoint),
            reported_logrank=panel.label,
            week_and_events=" | ".join(f"{w}w {d}" for w, d in zip(weeks, drops)),
            **result,
        )
        rows.append(row)
        untied = exact(a, b, (1,) * sum(drops))
        reduced = exact(a, b - 1, drops)
        sensitivity["timing_scenarios"][f"{panel.figure} {panel.gene}"] = {
            name: {key: data[key] for key in ("p_logrank", "p_exact_logrank")}
            for name, data in [
                ("distinct_event_times", untied),
                ("one_control_removed_before_first_event", reduced),
            ]
        }
    rows.insert(
        -1,
        dict(
            figure="4A",
            gene="ACP5",
            endpoint="spread at necropsy",
            n_source="reported",
            **binary(*MELANOMA),
        ),
    )
    family = [r for r in rows if r["figure"] == "3D"]
    for key in (
        "p_logrank",
        "p_exact_logrank",
        "p_fisher",
        "p_double_smaller_score_tail",
    ):
        holm(family, key, "holm_3D_" + key)
    holm(
        [r for r in rows if r["figure"].startswith("3")],
        "p_exact_logrank",
        "holm_3BD_exact",
    )
    holm(
        [r for r in rows if r["figure"].startswith("4")], "p_fisher", "holm_4AB_fisher"
    )
    holm(full_enrollment, "p_exact", "holm_3D_exact")
    sensitivity["joint_relabeling_if_ten_enrolled_per_3D_arm"] = full_enrollment
    fscn1 = next(panel for panel in PANELS if panel.gene == "FSCN1")
    sensitivity["FSCN1_alternative_n_exact_p"] = {
        str(n): exact(n, 10, reads(fscn1, n)[0])["p_exact_logrank"]
        for n in potential["FSCN1"]
    }
    acp5 = [
        (r["test_events"], r["test_n"])
        for r in rows
        if r["gene"] == "ACP5" and r["figure"].startswith("3")
    ]
    sensitivity["ACP5_3B_vs_3D_fisher_if_independent"] = binary(*acp5)["p_fisher"]
    reclassified = {}
    for figure, ((x, a), (y, b)) in (("4A", MELANOMA), ("4B", MAMMARY)):
        reclassified[figure] = {
            "one_fewer_test_positive": binary((x - 1, a), (y, b))["p_fisher"],
            "one_more_test_positive": binary((x + 1, a), (y, b))["p_fisher"],
            "one_more_control_positive": binary((x, a), (y + 1, b))["p_fisher"],
        }
    sensitivity["single_record_sensitivity_fisher"] = reclassified
    return rows, sensitivity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pdf", type=Path, help="Optional journal PDF for raster checks"
    )
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    if args.pdf:
        verify_figure_locations(args.pdf)
    rows, sensitivity = build()
    args.out.mkdir(exist_ok=True, parents=True)
    columns = list(dict.fromkeys(k for r in rows for k in r))
    with (args.out / "mouse_outcomes.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: f"{v:.10g}" if isinstance(v, float) else v for k, v in row.items()}
            )
    with (args.out / "mouse_sensitivity.json").open("w", encoding="utf-8") as f:
        json.dump(sensitivity, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
