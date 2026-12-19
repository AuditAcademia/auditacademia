"""Reconstruct detection power and invert the first crossing. Read local files only."""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from scipy.special import betainc
from scipy.stats import binom

SPEC = [
    ("printed", 0.001 / 3, 5e-7, "printed"),
    ("hard", 0.001 / 3, 5e-7, "hard"),
    ("boundary", 0.001 / 3, 5e-7, "boundary"),
    ("q_only", 0.001, 5e-7, "boundary"),
    ("A_only", 0.001 / 3, 1e-7, "boundary"),
    ("alternate", 0.001, 1e-7, "boundary"),
]


def read_samples(path):
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "b9461a25d50c5b68f92cc464724d9110730deed90c14a5df7e15e66721c18895"
    )
    rows = list(csv.DictReader(path.open(encoding="utf8", newline=""), delimiter="\t"))
    assert len(rows) == len({r["ARRAY"] for r in rows}) == 3155
    return rows


def write(path, header, rows):
    with path.open("w", encoding="utf8", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def limits(p, t, f, r):
    # Eliminate p and ploidy via r=t*f=1-g*f with g=2/p-2.
    gl = 2 / np.minimum(p + 0.005, 1) - 2
    gh = 2 / (p - 0.005) - 2
    lo = np.maximum.reduce(
        [
            f - 0.005,
            (r - 0.005) / (t + 0.005),
            (1 - np.minimum(r + 0.005, 1)) / gh,
            1 / (gh + t + 0.005),
        ]
    )
    hi = np.minimum.reduce(
        [
            f + 0.005,
            (r + 0.005) / (t - 0.005),
            (1 - r + 0.005) / np.maximum(gl, 1e-30),
            1 / (gl + t - 0.005),
        ]
    )
    assert (hi > lo).all()
    return lo, hi, gl, gh


def cutoff(n, q, alpha):
    n = np.asarray(n)
    k = binom.isf(alpha, n, q).astype(int) + 1
    tail = binom.sf(k - 1, n, q)
    d = (alpha - tail) / binom.pmf(k - 1, n, q)
    assert np.all((d >= 0) & (d <= 1))
    return k, d


def prob(f, n, k, d, mode):
    t = np.where(k > n, 0.0, betainc(k, np.maximum(1, n - k + 1), f))
    if mode == "hard":
        return t
    return t + d * binom.pmf(k - int(mode == "boundary"), n, f)


def crossing(q, alpha, mode):
    # If even all hits fail the null cutoff, the largest possible power
    # under boundary interpolation is alpha/q**n.
    all_n = np.arange(1, 401)
    k0, d0 = cutoff(all_n, q, alpha)
    n = all_n[(k0 <= all_n) | ((d0 >= 0.8) & (mode == "boundary"))]
    assert np.all(np.diff(n) == 1)
    k, d = cutoff(n, q, alpha)
    low = np.zeros(len(n))
    high = np.ones(len(n))
    for _ in range(56):
        x = (low + high) / 2
        enough = prob(x, n, k, d, mode) >= 0.8
        high = np.where(enough, x, high)
        low = np.where(enough, low, x)
    assert np.max(abs(prob(high, n, k, d, mode) - 0.8)) < 1e-11
    # The prefix minimum keeps all EARLIER qualifying depths even if k jumps.
    return np.r_[np.full(n[0], np.inf), np.minimum.accumulate(high)]


def first(a, f):
    return np.searchsorted(-a, -np.asarray(f), side="left")


def needed_alpha(n, f, q):
    # Randomized threshold chosen for size .8 under f. Evaluate the null cost.
    k = binom.isf(0.80, n, f).astype(int) + 1
    d = (0.80 - binom.sf(k - 1, n, f)) / binom.pmf(k - 1, n, f)
    assert (d >= 0).all() and (d <= 1).all()
    return binom.sf(k - 1, n, q) + d * binom.pmf(k - 1, n, q)


def main(table, out):
    out.mkdir(parents=True, exist_ok=True)
    rows = [(i, r) for i, r in enumerate(read_samples(table), 2) if r["purity"] != "NA"]
    assert len(rows) == 2420
    ids = [r["SAMPLE_NAME"] for i, r in rows]
    lines = np.array([i for i, r in rows])
    groups = np.array([r["GROUP"] for i, r in rows])
    p, t, f, r, n = np.array(
        [
            [
                float(rec[key])
                for key in [
                    "purity",
                    "ploidy",
                    "Delta",
                    "Cancer DNA fraction",
                    "Coverage for 80% power",
                ]
            ]
            for i, rec in rows
        ]
    ).T
    n = n.astype(int)
    lo, hi, gl, gh = limits(p, t, f, r)
    mid = 1 / (2 / p - 2 + t)
    masks = []
    agg = []
    grid = {}
    for tag, q, a, rule in SPEC:
        tr = grid[tag] = crossing(q, a, rule)
        left = np.maximum(tr[n], lo)
        right = np.minimum(tr[n - 1], hi)
        ok = left < right
        masks.append(ok)
        mn, mx = first(tr, hi), first(tr, lo)
        exact = first(tr, mid)
        assert mx.max() <= 400
        # No numerical boundary near an edge of the rounding box.
        assert min(abs(lo - tr[n - 1]).min(), abs(hi - tr[n]).min()) > 1e-11
        simple = np.maximum(tr[n], f - 0.005) < np.minimum(tr[n - 1], f + 0.005)
        agg.append(
            [
                tag,
                q,
                a,
                rule,
                ok.sum(),
                simple.sum(),
                (n == exact).sum(),
                (n > mx).sum(),
                (n < mn).sum(),
                ((~ok) & (mn <= n) & (mx >= n)).sum(),
                (mx <= 30).sum(),
                (mn <= 30).sum(),
                int(first(tr, 0.125)),
            ]
        )
        print(tag, agg[-1][4:])
        if tag == "alternate":
            assert ok.all()
            w = (left + right) / 2
            low_r = np.maximum.reduce([r - 0.005, (t - 0.005) * w, 1 - gh * w])
            high_r = np.minimum.reduce([r + 0.005, (t + 0.005) * w, 1 - gl * w])
            assert (high_r > low_r).all()
            rw = 0.5 * (low_r + high_r)
            tw = rw / w
            pw = 2 * w / (1 - rw + 2 * w)
            assert (
                abs(np.array([pw, tw, w, rw]) - np.array([p, t, f, r])) < 0.005
            ).all()
            assert (first(tr, w) == n).all()
            write(
                out / "witnesses.csv",
                "line constructed_p constructed_ploidy constructed_f constructed_DNA_fraction first_depth",
                zip(lines, pw, tw, w, rw, n),
            )
    write(
        out / "compatibility.csv",
        "model q alpha rule feasible delta_alone point_exact table_higher table_lower skipped_depth definitely_by_30 possibly_by_30 example_depth",
        agg,
    )
    b = grid["boundary"]
    write(
        out / "first_crossings.csv",
        "line feasible_f_min feasible_f_max stated_interpolated_min stated_interpolated_max point_depth printed_ok strict_ok boundary_ok q_only_ok alpha_only_ok alternate_ok",
        zip(
            lines,
            lo,
            hi,
            first(b, hi),
            first(b, lo),
            first(b, mid),
            *np.asarray(masks, int),
        ),
    )
    write(
        out / "thresholds.csv",
        "depth " + " ".join(grid.keys()),
        zip(
            range(2, 401),
            *[
                [k if np.isfinite(k) else "unattainable" for k in v[2:]]
                for v in grid.values()
            ],
        ),
    )
    k, d = cutoff(n, 0.001 / 3, 5e-7)
    vals = prob(f, n, k, d, "printed")
    least = np.minimum(prob(lo, n, k, d, "printed"), prob(hi, n, k, d, "printed"))
    peak = (1 + d) * k / (k + d * n)
    most = prob(np.clip(peak, lo, hi), n, k, d, "printed")
    bad = np.flatnonzero(vals > 1)
    print("impossible", len(bad), sum(least > 1), sum(most > 1), "by 30", sum(n <= 30))
    records = []
    for i in bad:
        records.append(
            [
                lines[i],
                ids[i],
                n[i],
                f[i],
                k[i],
                d[i],
                vals[i],
                lo[i],
                hi[i],
                least[i],
                most[i],
                prob(f[i], n[i], k[i], d[i], "hard"),
                prob(f[i], n[i], k[i], d[i], "boundary"),
            ]
        )
        print(ids[i], vals[i], least[i])
    write(
        out / "impossible.csv",
        "line sample depth displayed_f k weight printed_at_displayed_f f_low f_high printed_low printed_high strict_at_displayed_f boundary_at_displayed_f",
        records,
    )
    bounds = []
    for q in [0.001 / 3, 0.001]:
        need = needed_alpha(n, hi, q)
        cap = needed_alpha(n - 1, lo, q)
        i = need.argmax()
        j = cap.argmin()
        bounds.append(
            [q, lines[i], ids[i], n[i], need[i], lines[j], ids[j], n[j], cap[j]]
        )
        print("alpha", bounds[-1])
    write(
        out / "inverse.csv",
        "q lower_line lower_sample lower_depth alpha_floor upper_line upper_sample upper_depth alpha_ceiling",
        bounds,
    )
    ex = []
    for nn, ff in [
        (33, 0.125),
        (4, 0.89),
        (45, 0.20),
        (4, 0.88),
        (50, 0.1),
        (50, 0.06),
        (50, 0.04),
        (50, 0.025),
        (50, 0.02),
        (50, 0.015),
    ]:
        for tag, q, a, rule in SPEC:
            kk, dd = cutoff(nn, q, a)
            ex.append(
                [nn, ff, tag, kk, dd, prob(ff, nn, kk, dd, rule), first(grid[tag], ff)]
            )
    write(out / "examples.csv", "depth f method k d power first_depth", ex)
    for g in [
        "Breast Cancer",
        "TCGA - GBM",
        "TCGA - HGS-OvCa",
        "Colorectal Cancer",
        "Lung adeno",
        "Cell lines",
    ]:
        m = groups == g
        print(g, first(b, mid)[m].max(), n[m].max())


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
