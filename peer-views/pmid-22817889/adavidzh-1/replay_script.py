"""Hodis et al. (2012). Recompute table statistics and check the stated null."""

import csv
import math
import sys
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

import openpyxl
from scipy.stats import fisher_exact


def inputs(path, digest):
    path = Path(path)
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(
            f"Unexpected edition of {path.name}. Check provenance before adapting."
        )
    return path


def workbook(path):
    return inputs(
        path, "a6dbef08f6f3b579c996836eab1c7ab4c2b1c9a4d29a3b63f283ae5348d77ce4"
    )


def save(folder, name, headers, rows):
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / (name + ".csv")).open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(headers.split())
        writer.writerows(rows)


def bh(ps, family=None):
    """Extra hypotheses, if any, have p=1."""
    m = family or len(ps)
    assert m >= len(ps)
    order = sorted(range(len(ps)), key=ps.__getitem__)
    q = [1.0] * len(ps)
    top = 1.0
    for rank in range(len(ps), 0, -1):
        i = order[rank - 1]
        top = min(top, ps[i] * m / rank)
        q[i] = top
    return q


def audit(path, out):
    book = openpyxl.load_workbook(workbook(path), read_only=True, data_only=True)

    def rows(s, first=6):
        return list(book["TABLE S" + s].iter_rows(min_row=first, values_only=True))

    a, b, c, pairs = rows("5"), rows("7"), rows("11"), rows("13", 13)
    assert [len(t) for t in (a, b, c, pairs)] == [16414, 16425, 655, 350]
    unique = {}
    for row in c:
        unique.setdefault(row[0], row)
    assert list(unique.values()) == c[:-2] and len(unique) == 653
    repeats = []
    for r in c[-2:]:
        earlier = unique[r[0]]
        assert r[:8] == earlier[:8] and r[9] == earlier[9]
        repeats.append([r[0], c.index(earlier) + 6, earlier[8], c.index(r) + 6, r[8]])
    save(out, "repeats", "gene first_row first_I second_row second_I", repeats)
    c = c[:-2]
    stats = []
    for s, t, col in [("S5", a, 8), ("S7", b, 8), ("S11", c, 9), ("S13", pairs, 6)]:
        ps = [float(str(r[5]).lstrip("<")) for r in t]
        qs = bh(ps)
        assert max(abs(r[col] - q) for r, q in zip(t, qs)) < 1e-12
        counts = Counter(r[2] for r in t) if s != "S13" else Counter()
        stats.append(
            [
                s,
                len(t),
                *(sum(q <= k for q in qs) for k in (0.05, 0.1, 0.2)),
                counts[100],
                counts[1000],
            ]
        )
    save(out, "families", "table rows q05 q10 q20 trials100 trials1000", stats)
    for pair, x, y, both, neither, p, q in pairs:
        assert x + y + both + neither == 121
        value = fisher_exact([[both, x], [y, neither]], alternative="two-sided").pvalue
        assert math.isclose(value, p, rel_tol=1e-10, abs_tol=1e-24), (pair, value, p)
    # Read the stored strings independently of cell formatting or cached float conversion.
    assert book.sheetnames[9] == "TABLE S5"
    with ZipFile(path) as z:
        xml = ElementTree.fromstring(z.read("xl/worksheets/sheet10.xml"))
    raw = {
        v.get("r"): v.findtext("{*}v")
        for v in xml.findall(".//{*}c")
        if v.get("r")[0] in "CF"
    }
    odd = []
    trials = []
    ps = []
    for i, r in enumerate(a, 6):
        p = r[5]
        ps.append(float(str(p).lstrip("<")))
        if isinstance(p, str):
            assert p == "<1E-08"
            continue
        val = raw[f"F{i}"]
        product = Decimal(val) * Decimal(raw[f"C{i}"])
        assert float(val) == p and int(raw[f"C{i}"]) == r[2]
        if abs(product - round(product)) > Decimal("1e-6"):
            odd.append(i - 6)
        if i - 6 in odd or r[0] == "RAC1":
            trials.append([r[0], i, r[2], val, round(float(product), 6)])
    assert len(odd) == 2 and sum(isinstance(r[5], str) for r in a) == 3
    for adjust in [math.floor, math.ceil]:
        shifted = ps.copy()
        for j in odd:
            n = a[j][2]
            shifted[j] = adjust(n * ps[j]) / n
        qs = bh(shifted)
        for line in trials:
            line.append(round(qs[line[1] - 6], 12))
        assert [i for i, q in enumerate(qs) if q <= 0.2] == list(range(11))
    save(
        out,
        "trials",
        "gene S5_row trials XML_p implied_hits q_floor_both q_ceil_both",
        trials,
    )
    below = []
    for s, t in [("S5", a), ("S7", b), ("S11", c)]:
        for i, r in enumerate(t, 6):
            if (
                r[2] < 10**8
                and isinstance(r[5], (int, float))
                and r[5] * r[2] < 9.99999
            ):
                below.append([s, i, r[0], r[2], r[5], round(r[5] * r[2], 6)])
    save(out, "stopping", "table row gene trials p implied_hits", below)
    impossible = []
    for i, (gene, tx, n, bp, total, p, k, ex, mean, q) in enumerate(c, 6):
        M = min(121, total)
        assert 2 <= k <= M and ex == k - 2 and (k > 2 or p == 1)
        assert abs(n * p - round(n * p)) < 1e-6
        low = (k - 2) * p
        high = max(k - 3, 0) * (1 - p) + (M - 2) * p
        if mean > high + 1e-10:
            impossible.append(
                [
                    gene,
                    i,
                    total,
                    k,
                    p,
                    round(low, 9),
                    round(high, 9),
                    mean,
                    round(mean - 2, 9),
                ]
            )
        assert low - 1e-10 <= mean - 2 <= high + 1e-10
    save(
        out,
        "bounds",
        "gene S11_row mutations affected p lower upper expected_printed printed_minus_two",
        impossible,
    )
    universe = {r[0] for t in [a, b, c] for r in t}
    sensitivity = []
    for m in [len(c), 1904, 1905, len(universe)]:
        q = bh([r[5] for r in c], m)
        sensitivity.append(
            [m, round(q[0], 9), round(q[1], 9), sum(v <= 0.2 for v in q)]
        )
    save(out, "familysize", "hypotheses CDKN2A_q ARID2_q q20", sensitivity)
    assert all(a[i][2] >= 10**7 for i in range(11))
    # S3 retained the most significant transcript. Model a within-gene penalty
    # without changing the number of genes or pretending to know all eligible isoforms.
    names = {}
    for data in (a, b, c):
        for r in data:
            names.setdefault(r[0], set()).add(r[1])
    results = []
    for s, t, col in [("S5", a, 8), ("S11", c, 9)]:
        ps = [float(str(r[5]).lstrip("<")) for r in t]
        factors = [len(names[r[0]]) for r in t]
        adjusted = bh([min(1, p * m) for p, m in zip(ps, factors)])
        uniform = bh([min(1, p * 2) for p in ps])
        print(s, Counter(factors), sum(q <= 0.2 for q in adjusted))
        for i, (r, q, twice) in enumerate(zip(t, adjusted, uniform), 6):
            if r[col] <= 0.2 or q <= 0.2:
                results.append(
                    [
                        s,
                        i,
                        r[0],
                        "/".join(sorted(names[r[0]])),
                        len(names[r[0]]),
                        r[5],
                        round(r[col], 12),
                        round(q, 12),
                        round(twice, 12),
                    ]
                )
    save(
        out,
        "transcripts",
        "table row gene transcript_IDs_across_S5_S7_S11 distinct p q_original q_visible_count q_uniform_two",
        results,
    )
    print(stats, trials, below, len(impossible), sensitivity, sep="\n")


if __name__ == "__main__":
    audit(sys.argv[1], Path(sys.argv[2]))
