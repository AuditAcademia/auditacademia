"""Audit of numerical reuse and plotted counts. Run via audit.py or python -I replicates.py source."""

from pathlib import Path
from itertools import combinations, groupby, product
from collections import defaultdict, Counter
import csv
import sys
import math
import re
import warnings
import numpy as np
import fitz


def column(n):
    return (column(n // 26 - 1) if n >= 26 else "") + chr(65 + n % 26)


def val(s):
    return float(s) if s.strip() else np.nan


def load(t):
    files = {}
    for p in sorted(t.glob("Blount et al Nat 2012 *.csv")):
        with p.open(encoding="latin-1", newline="") as f:
            files[p.stem[22:]] = list(csv.reader(f))
    assert len(files) == 23
    return files


def mean(x):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(x, axis=1)


def fits(x, y, tol=1e-7):
    return np.allclose(x, y, rtol=0, atol=tol, equal_nan=True)


def submeans(x, y):
    # Count all fixed nonempty subsets whose available-case mean fits all rows.
    return [
        ids
        for n in range(1, x.shape[1] + 1)
        for ids in combinations(range(x.shape[1]), n)
        if fits(mean(x[:, ids]), y)
    ]


def series(files):
    raw = {}
    logs = {}
    expanded = {}
    group = {}
    slots = defaultdict(list)
    for k, r in files.items():
        if not k.endswith((" raw", " transformed")):
            continue
        timed = [
            i
            for i, row in enumerate(r)
            if row and re.fullmatch(r"\d+:\d+(?::\d+)?", row[0])
        ]
        labels = r[timed[0] - 1]
        for tick, i in enumerate(timed):
            a = list(map(int, r[i][0].split(":")))
            assert 60 * a[0] + a[1] == 10 * tick and not any(a[2:])
        matrix = np.array([[val(s) for s in r[i][1:]] for i in timed])
        data = np.column_stack((np.arange(len(timed)) * 10, matrix))
        if k.endswith(" raw"):
            panel = k[:-4]
            raw[panel] = data
            for i, header in enumerate(labels[1:], 1):
                if not header.strip() or "Average" in header:
                    continue
                role = (
                    "metadata"
                    if "Temperature" in header
                    else "blank"
                    if ("Blank" in header or header.startswith("DM25"))
                    else "reading"
                )
                assert np.isfinite(data[:, i]).all()
                slots[role].append((panel, column(i), header.strip(), data[:, i]))
        else:
            panel = k[:-12]
            logs[panel] = data
            for yes, ix in groupby(
                range(1, len(labels)), key=lambda j: bool(labels[j])
            ):
                if not yes:
                    continue
                g = list(ix)
                name = labels[g[0]].strip()
                group[panel, name] = data[:, g[-1]]
                expanded[panel, name] = data[:, g[:-1]]
    print(
        "Timed arrays. Panels, raw and transformed, groups",
        len(raw),
        len(logs),
        len(group),
    )
    # Include full overlaps of shorter panels, requiring the same matching time grid.
    for role, v in slots.items():
        shared = Counter()
        for a, b in combinations(v, 2):
            n = min(len(a[3]), len(b[3]))
            if np.array_equal(a[3][:n], b[3][:n]):
                shared[a[0], b[0], a[2] if role == "reading" else role, n] += 1
                assert a[0] != b[0] and len(a[3]) == len(b[3])
                if role == "reading":
                    assert a[2] == b[2]
        print(
            "Cross-file",
            role,
            len(v),
            "columns, pairs checked",
            math.comb(len(v), 2),
            "unique",
            len({tuple(q[3]) for q in v}),
        )
        for key, n in sorted(shared.items()):
            print(*key, "identical columns", n)
    # Subset across all time rows, not just selected times. Retain undefined positions.
    tested = 0
    reduced = []
    absent = []
    timed = 0
    for (p, name), m in group.items():
        x = expanded[p, name]
        n = x.shape[1]
        tested += 2**n - 1
        assert submeans(x, m) == [tuple(range(n))], (p, name)
        assert np.isfinite(x).any(axis=0).all()
        den = np.isfinite(x).sum(1)
        good = np.flatnonzero((den > 0) & (den < n))
        reduced.extend(good)
        absent.extend(np.flatnonzero(den == 0))
        timed += n
        print(
            "Contributors",
            p,
            name,
            n,
            "minimum",
            den.min(),
            "reduced",
            len(good),
            "none",
            sum(den == 0),
            "full from zero-based time index",
            1 + max(np.flatnonzero(den < n), default=-1),
        )
    print(
        "Unique full sets",
        len(group),
        "subsets tested",
        tested,
        "series including repeated panels",
        timed,
    )
    print(
        "Reduced and absent times, counts, latest zero-based rows",
        len(reduced),
        len(absent),
        max(reduced),
        max(absent),
    )
    a = raw["fig 4b"]
    b = raw["fig 5c"]
    pos = [
        (column(i), column(j))
        for i in range(1, a.shape[1])
        for j in range(1, b.shape[1])
        if np.array_equal(a[:, i], b[:, j])
    ]
    print("4b to 5c exact mappings including instrument column", pos)
    for nm in ["ZDB30", "ZDB564", "CZB152", "ZDB595"]:
        z = expanded["fig 4b", nm]
        for p in ["fig 5c", "fig 4c"]:
            if (p, nm) not in expanded:
                continue
            other = expanded[p, nm]
            pairs = [
                (i + 1, j + 1)
                for i, v in enumerate(z.T)
                for j, w in enumerate(other.T)
                if fits(v, w, 0)
            ]
            print(
                "Log matches",
                nm,
                p,
                pairs,
                "same stored average",
                fits(group["fig 4b", nm], group[p, nm], 0),
            )
    x = expanded["fig 4b", "CZB152"]
    five = group["fig 5c", "CZB152"]
    six = group["fig 4b", "CZB152"]
    green = group["fig 5c", "ZDB612"]
    print("4b group, matching subsets for 5c (zero based)", submeans(x, five))
    print("4b six maximum absolute log discrepancy", np.max(abs(mean(x) - six)))
    print("4b omit-one, column, max discrepancy vs 5c, at 24h and 48h")
    for i in range(6):
        est = mean(np.delete(x, i, 1))
        print(
            column(i + 2),
            round(np.max(abs(est - five)), 10),
            *np.round(est[[144, 288]], 6),
        )
    q = x[:, 4]
    assert np.isfinite(q).all()
    print(
        "Omitted strictly lowest, ties for lowest, other",
        sum(q < np.delete(x, 4, 1).min(1)),
        sum(q == np.delete(x, 4, 1).min(1)),
        sum(q > np.delete(x, 4, 1).min(1)),
    )
    print(
        "At 48h. Six raw readings, mean blank, logs",
        a[288, 2:8],
        round(a[288, 8:13].mean(), 8),
        np.round(x[288], 6),
    )
    idx = slice(144, 1009)
    u, v = [abs(m[idx] - green[idx]).mean() for m in (five, six)]
    print(
        "Mean absolute gaps, percent smaller",
        round(u, 7),
        round(v, 7),
        round(100 * (1 - v / u), 4),
    )
    for p in ("fig 6c", "fig 6d"):
        x = raw[p]
        sig = np.column_stack([expanded[f, n] for f, n in group if f == p])
        candidates = []
        for n in range(1, 5):
            for ids in combinations(range(2, 6), n):
                d = x[:, 6:] - x[:, ids].mean(1)[:, None]
                predicted = np.log(np.where(d > 1e-10, d, np.nan))
                if fits(predicted, sig):
                    candidates.append("".join(map(column, ids)))
        print("Matching blank subsets out of 15", p, candidates)
        assert candidates == ["CEF"]
    return group, expanded


def rasters(t, group, expanded):
    traces = {}
    main = fitz.open(t / "final.pdf")
    # Page, image width, axes left/right and top/bottom in PDF points, y top/bottom,
    # named mean and RGB as observed in the final PDF, in the order in the captions.
    red = (238, 52, 46)
    blue = (37, 52, 112)
    purple = (122, 41, 139)
    spec = {
        "4b": (
            2,
            395,
            68.737,
            161.719,
            568.663,
            631.289,
            -1,
            -7,
            [
                ("ZDB30", red),
                ("ZDB595", blue),
                ("ZDB564", purple),
                ("ZDB172", (17, 134, 66)),
            ],
        ),
        "4c": (
            2,
            376,
            195.462,
            285.939,
            569.626,
            631.129,
            -2,
            -5,
            [("ZDB30", red), ("ZDB595", blue)],
        ),
        "5c": (
            2,
            743,
            340.980,
            516.567,
            579.633,
            659.085,
            0,
            -7,
            [
                ("ZDB30", red),
                ("ZDB564", purple),
                ("CZB152", (0, 0, 0)),
                ("ZDB612", (22, 131, 130)),
            ],
        ),
        "6a": (
            3,
            398,
            326.176,
            419.705,
            63.356,
            123.770,
            0,
            -7,
            [("REL606", red), ("ZDB611", blue)],
        ),
        "6b": (
            3,
            393,
            454.911,
            547.411,
            63.800,
            123.411,
            0,
            -7,
            [("ZDB199", red), ("ZDB614", blue)],
        ),
        "6c": (
            3,
            395,
            326.257,
            418.976,
            156.187,
            215.850,
            0,
            -7,
            [("ZDB200", red), ("ZDB615", blue)],
        ),
        "6d": (
            3,
            399,
            454.638,
            548.315,
            155.064,
            215.589,
            0,
            -7,
            [("ZDB30", red), ("ZDB612", blue)],
        ),
    }
    print(
        "Rasters. Panel, mean, visible exact-color columns from hour 24, median error, mean error, best single omission error and replicate, best alternative among all fixed subsets, size"
    )
    for p, (n, w, left, right, top, bottom, hi, lo, lines) in spec.items():
        page = main[n]
        (img,) = [q for q in page.get_images() if q[2] == w]
        pix = fitz.Pixmap(fitz.csRGB, fitz.Pixmap(main, img[0]))
        mat = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, w, 3)
        u, v, a, b = page.get_image_rects(img[0])[0]
        end = 96 if p[0] == "6" else 168
        x = (u + (np.arange(w) + 0.5) * (a - u) / w - left) * end / (right - left)
        y = hi + (lo - hi) * (
            v + (np.arange(pix.height) + 0.5) * (b - v) / pix.height - top
        ) / (bottom - top)
        for label, color in lines:
            sel = np.all(mat == color, axis=2)
            cols = np.flatnonzero((x >= 24) & (x <= end) & sel.any(0))
            trace = np.array([np.median(y[sel[:, i]]) for i in cols])

            def errors(m):
                return abs(np.interp(x[cols], np.arange(len(m)) / 6, m) - trace)

            if (p, label) in [("4b", "ZDB172"), ("5c", "CZB152")]:
                traces[p] = x[cols], trace
            original = errors(group["fig " + p, label])
            samples = expanded["fig " + p, label]
            s = samples.shape[1]
            omit = min(
                (errors(mean(np.delete(samples, i, axis=1))).mean(), i + 1)
                for i in range(s)
            )
            alt = min(
                (errors(mean(samples[:, ids])).mean(), len(ids))
                for n in range(1, s)
                for ids in combinations(range(s), n)
            )
            print(
                p,
                label,
                len(cols),
                round(np.median(original), 5),
                round(original.mean(), 5),
                round(omit[0], 5),
                omit[1],
                round(alt[0], 5),
                alt[1],
            )
        if p in ["4c", "6a", "6b", "6c", "6d"]:
            panel6(p, x, y, mat, group, expanded, "Final")
        if p == "4b":
            on = (x >= 24) & (x <= 168)
            six = np.interp(x[on], np.arange(1025) / 6, group["fig 4b", "CZB152"])
            edge = y[np.argmax((mat[:, on, :].min(2) < 150), axis=0)]
            print(
                "4b highest colored pixel, minimum separation from six, columns with any ink within 0.15 of six",
                round(max(edge), 4),
                round(min(six - edge), 4),
                sum(
                    np.any(
                        (mat[:, on, :].min(2) < 150) & (abs(y[:, None] - six) < 0.15),
                        axis=0,
                    )
                ),
            )

    paired(traces, group, expanded, "Final")


def profile(x, y, mask, start, end):
    cols = np.flatnonzero((x >= start) & (x <= end) & mask.any(0))
    return x[cols], np.array([np.median(y[mask[:, i]]) for i in cols])


def at(x, m):
    return np.interp(x, np.arange(len(m)) / 6, m)


def err(x, trace, m):
    return abs(at(x, m) - trace)


def paired(traces, group, expanded, version):
    # Rank all labelled partitions of the 12 stored columns, giving each panel equal weight.
    a = expanded["fig 4b", "ZDB172"]
    b = expanded["fig 4b", "CZB152"]
    five = group["fig 5c", "CZB152"]
    both = np.column_stack((a, b))
    ids = "NOPQRSCDEFGH"
    g, h = traces["4b"], traces["5c"]
    print(version, "paired test, mean absolute error, including a candidate exchange")

    def calc(z, cols):
        return mean(z[:, cols])

    pairs = list(combinations(range(12), 6))
    mask = np.zeros((len(pairs), 12))
    for j, c in enumerate(pairs):
        mask[j, list(c)] = 1 / 6
    scores = []
    for (x, y), weights in [(g, mask), (h, (1 / 6 - mask))]:
        proj = np.stack([at(x, col) for col in both.T])
        scores.append(abs(weights @ proj - y).mean(1))
    rank = np.argsort(scores[0] + scores[1])
    for i in rank[:3]:
        print(
            "Split",
            "".join(ids[m] for m in pairs[i]),
            "".join(ids[m] for m in range(12) if m not in pairs[i]),
            *(round(z[i], 6) for z in scores),
        )
    for (x, y), panel, stored, omit, exchange in [
        (g, "4b", mean(a), mean(np.delete(a, 2, 1)), calc(both, [0, 1, 10, 3, 4, 5])),
        (h, "5c", mean(b), five, calc(both, [6, 7, 8, 9, 2, 11])),
    ]:
        base, drop, swap = [err(x, y, m) for m in [stored, omit, exchange]]
        print(
            "Panel, columns, MAE in log units for 4b-labelled six, five, exchanged six, exchange closer than original and than five",
            panel,
            len(x),
            *(round(z.mean(), 6) for z in [base, drop, swap]),
            sum(swap < base),
            sum(swap < drop),
        )
        print(
            "Largest separation of five and exchanged six",
            round(max(abs(omit[144:1009] - exchange[144:1009])), 6),
        )
        counts = Counter()
        for dx, dy in product([-0.4, 0, 0.4], [-0.02, -0.01, 0, 0.01, 0.02]):
            scores = [err(x + dx, y + dy, m).mean() for m in [stored, omit, exchange]]
            counts[["original", "five", "exchange"][np.argmin(scores)]] += 1
        print(
            "Perturb calibration by up to 0.4 hours and 0.02 log units. Best among three",
            dict(counts),
        )
        print(
            "24 and 48 hours, six as archived in 4b, five and exchanged six",
            np.round(
                np.stack([m[[144, 288]] for m in [stored, omit, exchange]]), 6
            ).tolist(),
        )
        if panel == "4b":
            pool = [
                (name, i + 1, col)
                for (p, name), q in expanded.items()
                if p == "fig 4b" and name != "ZDB172"
                for i, col in enumerate(q.T)
            ]
            variants = sorted(
                (
                    round(
                        err(
                            x, y, mean(np.column_stack((np.delete(a, m, 1), col)))
                        ).mean(),
                        6,
                    ),
                    m + 1,
                    name,
                    k,
                )
                for name, k, col in pool
                for m in range(6)
            )
            print(
                "One replacement in 4b green across all other 4b labels",
                len(variants),
                "best and next",
                variants[:2],
            )
            print(
                "Median, log of mean on linear scale",
                *[
                    round(err(x, y, m).mean(), 6)
                    for m in (np.nanmedian(a, 1), np.log(mean(np.exp(a))))
                ],
            )
            purple = group["fig 4b", "ZDB564"]
            print(
                "At 48h reference purple, then counts below purple with and without exchange 24-168 h",
                round(purple[288], 6),
                *[int(sum(z[144:1009] < purple[144:1009])) for z in (exchange, stored)],
            )
        else:
            print(
                "Order changes vs green using exchanged six",
                sum(
                    (
                        (five - group["fig 5c", "ZDB612"])
                        * (exchange - group["fig 5c", "ZDB612"])
                    )[144:1009]
                    < 0
                ),
            )
    print(
        "G and P exchange is a sensitivity calculation. Neither sample ownership nor the formula behind a drawing is observable."
    )


def panel6(p, x, y, mat, group, expanded, version):
    r, g, b = mat.astype(int).transpose(2, 0, 1)
    # Blue ink includes both the mean and individual curves for the visibility check.
    blue = (b - r > 35) & (b - g > 25)
    # Conservative test for a missing individual trace. Any blue ink counts, including overlapping lines.
    label = {
        "4c": "ZDB595",
        "6a": "ZDB611",
        "6b": "ZDB614",
        "6c": "ZDB615",
        "6d": "ZDB612",
    }[p]
    for key in ["fig 6d", "fig 5c"] if p == "6d" else ["fig " + p]:
        ix = (x >= 12) & (x <= (168 if p == "4c" else 96))
        far = []
        uncovered = []
        ink = mat.min(2) < 190
        for z in expanded[key, label].T:
            predicted = at(x[ix], z)
            distances = np.where(blue[:, ix], abs(y[:, None] - predicted), np.inf).min(
                0
            )
            far.append(int(sum(distances > 0.2)))
            ok = abs(y[:, None] - predicted) <= 0.2
            nearby = np.logical_or.reduce(
                [np.roll(ink, d, axis=1)[:, ix] for d in range(-2, 3)]
            )
            uncovered.append(int(sum(~(nearby & ok).any(0))))
        print(
            version,
            p,
            "vs",
            key,
            "columns between 12 h and endpoint with no blue within 0.2, total columns then counts by replicate",
            sum(ix),
            far,
            "also missing with any ink within two horizontal pixels",
            uncovered,
        )
    if p == "6a":
        col = expanded["fig 6a", "ZDB611"][:, 1]
        ix = (x >= 12) & (x <= 24)
        pred = at(x[ix], col)
        hits = blue[:, ix]
        assert hits.any(0).all()
        nearest = np.where(hits, abs(y[:, None] - pred), np.inf).min(axis=0)
        dark = blue & (r < 49) & (g < 79) & (b < 155)
        xx, yy = profile(x, y, dark, 12, 24)
        a = expanded["fig 6a", "ZDB611"]
        print(
            version,
            "6a dark mean error 12-24 h, all seven and omitting #2",
            *[round(err(xx, yy, mean(z)).mean(), 5) for z in (a, np.delete(a, 1, 1))],
        )
        print(
            version,
            "6a replicate 2, 12 through 24 h, columns, closest distance to any blue ink, predicted min/max, highest blue",
            len(nearest),
            round(nearest.min(), 4),
            round(pred.min(), 4),
            round(pred.max(), 4),
            round(max(y[hits.any(1)]), 4),
        )
    if p == "6d":
        # Blue mean is darker than the individual ink in both copies.
        dark = blue & (r < 49) & (g < 79) & (b < 155)
        for lo, hi in [(6, 24), (24, 96)]:
            xx, yy = profile(x, y, dark, lo, hi)
            print(
                version,
                "6d dark blue",
                lo,
                hi,
                len(xx),
                "MAE for stored 6d and 5c means",
                *[
                    round(err(xx, yy, group[k, "ZDB612"]).mean(), 5)
                    for k in ("fig 6d", "fig 5c")
                ],
            )
        xx, yy = profile(x, y, dark, 6, 24)
        print(
            version,
            "6d at 12h, approximate dark blue, stored 6d, 5c",
            round(np.interp(12, xx, yy), 4),
            *[round(group[k, "ZDB612"][72], 4) for k in ("fig 6d", "fig 5c")],
        )
        ix = (x >= 12) & (x <= 96)
        # Distance to the upper and lower edges compares the spread without needing to unmix overlapping lines.
        assert blue[:, ix].any(0).all()
        for k in ["fig 6d", "fig 5c"]:
            a = expanded[k, "ZDB612"]
            high = y[np.argmax(blue[:, ix], axis=0)]
            low = y[::-1][np.argmax(blue[::-1, ix], axis=0)]
            print(
                version,
                "6d blue envelope vs",
                k,
                "mean of absolute edge errors",
                round(
                    np.mean(
                        [
                            err(x[ix], z, fn(a, axis=1))
                            for z, fn in [(high, np.nanmax), (low, np.nanmin)]
                        ]
                    ),
                    5,
                ),
            )


def manuscript(t, group, expanded):
    doc = fitz.open(t / "PMC3461117.1.pdf")
    traces = {}
    for page, limits in [
        (18, (108, 505, 373.5, 641.5, -1, -7, 168)),
        (19, (165.5, 954.5, 371.5, 728.5, 0, -7, 168)),
        (20, (115, 505, 19, 270.5, 0, -7, 96)),
        (20, (642, 1032, 402, 655.5, 0, -7, 96)),
    ]:
        (ref,) = doc[page].get_images()
        pix = fitz.Pixmap(doc, ref[0])
        assert pix.width == 2096
        mat = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, 3)
        left, right, top, bottom, high, low, end = limits
        x = ((np.arange(pix.width) + 0.5) / 2 - left) * end / (right - left)
        y = high + (low - high) * ((np.arange(pix.height) + 0.5) / 2 - top) / (
            bottom - top
        )
        ok = (y >= low) & (y <= high)
        y = y[ok]
        mat = mat[ok]
        r, g, b = mat.astype(int).transpose(2, 0, 1)
        if page == 18:
            traces["4b"] = profile(x, y, (g - r > 70) & (g - b > 60), 24, 168)
        if page == 19:
            traces["5c"] = profile(x, y, (mat.max(2) < 65) & (y[:, None] > -3), 24, 168)
        if page == 20:
            panel6(
                "6a" if left < 200 else "6d", x, y, mat, group, expanded, "Manuscript"
            )
    paired(traces, group, expanded, "Manuscript")


def supplements(t, group, expanded, files):
    pdf = fitz.open(t / "NIHMS402795-supplement-2.pdf")
    # Contiguous runs of same-colour filled markers, in published legend order.
    order = [
        ["CZB152", "CZB154", "ZDB143", "ZDB172", "ZDB564"],
        [
            "ZDB285",
            "ZDB286",
            "ZDB288",
            "ZDB292",
            "ZDB279",
            "ZDB294",
            "ZDB163",
            "ZDB548",
        ],
        ["ZDBr218", "ZDB547", "ZDB161", "ZDB166", "ZDB164", "ZDB165"],
        ["ZDB281", "ZDB546", "ZDB283", "ZDB290", "ZDB549"],
    ]
    print(
        "Supplement. Marker count, in-range archived means, candidate blank sets, max matched error, archive mismatches at 0.025 log tolerance, gap on latest 433 readings"
    )
    total = 0
    switched = 0
    npairs = 0
    late = []
    early = []
    for page, sets in [(pdf[2], [0]), (pdf[4], [1, 2, 3])]:
        drawings = page.get_drawings()
        axes = [
            (k["rect"].y0, k["rect"].y1)
            for k in drawings
            if k["type"] == "s" and k["rect"].height > 95
        ]
        pts = [
            (tuple(round(c, 2) for c in k["fill"]), k["rect"])
            for k in drawings
            if k["fill"] and k["rect"].width < 4
        ]
        runs = [
            g
            for g in [list(g) for _, g in groupby(pts, key=lambda item: item[0])]
            if len(g) > 500
        ]
        for s, (top, bottom) in zip(sets, axes):
            name = "sup fig 3" if not s else "sup fig 5 set " + str(s)
            for lab in order[s]:
                points = runs.pop(0)
                plot = np.array(
                    [
                        -7 * ((r.y0 + r.y1) / 2 - top) / (bottom - top)
                        for color, r in points
                    ]
                )
                v = group[name, lab]
                ok = np.isfinite(v) & (v >= -7) & (v <= 0)
                assert all(
                    r[1].x0 <= s2[1].x0 + 0.02 for r, s2 in zip(points, points[1:])
                )
                options = {0: v}
                if s:
                    options = {}
                    data = files[name + " raw"]
                    raw = np.array(
                        [
                            [
                                round(float(value) * 1e4)
                                for value, key in zip(row, data[0])
                                if key == lab
                            ]
                            for row in data[1:]
                        ]
                    )
                    assert raw.shape == (577, 8)
                    for i in (1, 2, 3):
                        refs = files["sup fig 5 set " + str(i) + " raw"]
                        bg = np.rint(
                            np.array([r[1:5] for r in refs[1:]], float) * 1e4
                        ).sum(1)
                        z = 4 * raw - bg[:, None]
                        options[i] = mean(np.log(np.where(z > 0, z / 40000, np.nan)))
                        # The isolated floating-point zero is off scale in the original average.
                        if i == s == 1 and lab == "ZDB285":
                            options[i][12] = v[12]
                fits_by_blank = {}
                for key, w in options.items():
                    kept = np.flatnonzero((w >= -7) & (w <= 0))
                    if len(kept) != len(plot):
                        continue
                    delta = np.abs(plot - w[kept])
                    if max(delta) <= 0.05:
                        fits_by_blank[key] = (kept, delta.max())
                assert len(fits_by_blank) == 1, (s, lab, fits_by_blank)
                chosen, (kept, emax) = next(iter(fits_by_blank.items()))
                assert np.all(np.diff(kept) > 0)
                xt = np.array([(r.x0 + r.x1) / 2 for color, r in points])
                assert np.max(abs(xt - np.polyval(np.polyfit(kept, xt, 1), kept))) < 0.4
                # All missing or clipped points are early. The end of each series can be aligned directly.
                ii = np.flatnonzero(kept >= 144)
                assert np.array_equal(kept[ii], np.arange(144, 577))
                late_error = abs(plot[ii] - v[144:]).max()
                late.append(late_error)
                bad = int(np.sum(~np.isfinite(v[kept]) | (abs(plot - v[kept]) > 0.025)))
                total += len(plot)
                if chosen != s:
                    switched += 1
                    npairs += len(plot)
                    early.extend(
                        abs(plot[ii] - v[kept[ii]])
                        for ii in range(len(plot))
                        if kept[ii] < 144
                    )
                print(
                    s,
                    lab,
                    len(plot),
                    ok.sum(),
                    chosen,
                    round(emax, 5),
                    bad,
                    round(late_error, 5),
                )
        assert not runs
    print(
        "Markers, curves needing another blank at tolerance, markers on them, largest early and late errors vs archive",
        total,
        switched,
        npairs,
        round(max(early), 6),
        round(max(late), 6),
    )


def expression(t, files):
    rows = files["Expression"]
    groups = {}
    for i, r in enumerate(rows):
        if r[1].strip() == "Average":
            x = np.array([a[4:] for a in rows[i - 4 : i]], float)
            y = np.array(r[4:], float)
            hits = [
                idx
                for n in range(1, 5)
                for idx in combinations(range(4), n)
                if fits(np.floor(x[list(idx)].mean(0) + 0.5), y)
            ]
            assert hits == [(0, 1, 2, 3)]
            groups[tuple(r[2:4])] = x.mean(0)
    doc = fitz.open(t / "final.pdf")
    pts = [
        (tuple(round(v, 2) for v in k["fill"]), k["rect"])
        for k in doc[2].get_drawings()
        if k["fill"]
        and k["rect"].width < 2.1
        and k["rect"].y1 < 140
        and k["rect"].x0 < 295
    ]
    runs = [
        z
        for z in [list(g) for _, g in groupby(pts, key=lambda q: q[0])]
        if len(z) == 58
    ]
    assert len(runs) == len(groups) == 9
    print(
        "Figure 3, all four required for each of nine stored curves. Mean and max vertical deviation in PDF points"
    )
    for label, top, bottom in [
        ("REL606", 69.302, 133.05),
        ("ZDB30", 69.759, 133.140),
        ("ZDB172", 69.715, 133.065),
    ]:
        for ident in ["citT", "rnk", "rnk-citT"]:
            points = runs.pop(0)
            y = np.array([(r.y0 + r.y1) / 2 for _, r in points])
            z = groups[label, ident]
            err = abs(y - (bottom - (np.log10(z) - 1) * (bottom - top) / 2))
            print(label, ident, len(y), round(err.mean(), 4), round(max(err), 4))


if __name__ == "__main__":
    t = Path(sys.argv[1])
    files = load(t)
    group, expanded = series(files)
    expression(t, files)
    rasters(t, group, expanded)
    manuscript(t, group, expanded)
    supplements(t, group, expanded, files)
