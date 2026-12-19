"""Exact tests of identifiability in Eq. 3. All counts are synthetic."""

import csv
import math
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
out.mkdir(exist_ok=True, parents=True)


def emit(name, header, rows):
    with (out / (name + ".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def rank(x):
    a = [[Fraction(int(v)) for v in row] for row in x]
    n = 0
    for j in range(len(a[0])):
        for i in range(n, len(a)):
            if a[i][j]:
                a[i], a[n] = a[n], a[i]
                for k in range(n + 1, len(a)):
                    if a[k][j]:
                        f = a[k][j] / a[n][j]
                        a[k] = [v - f * w for v, w in zip(a[k], a[n])]
                n += 1
                break
    return n


def score(x, y):
    # Replicate the frequency table statistic on page 258.
    x, y = x.astype(float), y.astype(float)
    return (x @ y) / math.sqrt((x @ x) * (y @ y))


i = np.arange(50, dtype=np.int64)
s = np.where(i < 25, 1200, 1800)
b = np.array([4650 + 150 * (i % 6 == k) for k in range(5)], dtype=np.int64)
E = np.vstack((s, b, 30000 - s - b.sum(0)))
assert rank(E) == 7


def construct(a, swap=False):
    # t=a/100. Use one denominator for all seven columns.
    den = 900 * a
    P = np.zeros((96, 7), dtype=np.int64)
    P[:6, 0] = 1500
    for k in range(6):
        ix = slice(6 + 15 * k, 21 + 15 * k)
        P[ix, k + 1] = 60 * a
        if (k < 3) != swap:
            P[ix, 0] = 1800 + 20 * (a - 100)
    X = E.copy()
    X[0] = s * a // 100
    X[1:4] -= s * (a - 100) // 300
    if swap:
        assert a == 100
        X[1:4] += 3 * s // 10
        X[4:] -= 3 * s // 10
    assert (P.sum(0) == den).all() and P.min() >= 0
    assert (X.sum(0) == 30000).all() and X.min() > 0 and (np.ptp(X, axis=1) > 0).all()
    return P, X, den


A, _, d = construct(100)
M, z = np.divmod(A @ E, d)
assert z.max() == 0 and M.min() > 0 and M.sum() == 1500000
# A nonzero minor and the seven-factor product certify rank exactly seven.
assert rank(M[[0, 6, 21, 36, 51, 66, 81]]) == 7
series = []
for a in range(100, 501):
    P, X, den = construct(a)
    residual = P @ X - den * M
    assert not residual.any()
    # Add 1% uniform mass to each profile, compare rational means.
    assert np.array_equal((99 * 96 * P + den) @ X, den * (99 * 96 * M + 30000))
    h = score(P[:, 0], A[:, 0])
    assert h > 0.95
    series.append(
        (
            a / 100,
            int(X[0].sum()),
            round(X[0].sum() / M.sum(), 5),
            f"{h:.9f}",
            f"{(h + 6) / 7:.9f}",
            int(abs(residual).max()),
            X.min(),
        )
    )
emit(
    "path",
    "multiplier first_count first_share score mean_score max_abs_numerator_error min_exposure",
    series,
)
B, Y, db = construct(100, True)
assert np.array_equal(B @ Y, M * db)
targets = np.column_stack((A, B[:, 0])).T
largest = max(score(x, y) for x, y in combinations(targets, 2))
assert largest < 2 * 0.95**2 - 1
print("swap and max", score(A[:, 0], B[:, 0]), largest)
for tag, p, x, q in [("A", A, E, d), ("B", B, Y, db), ("C", P, X, den)]:
    assert rank(p) == rank(x) == 7
    emit(
        "profiles_" + tag,
        "channel denominator first B1 B2 B3 B4 B5 B6",
        [(k + 1, q, *row) for k, row in enumerate(p)],
    )
    emit(
        "contributions_" + tag,
        "sample first B1 B2 B3 B4 B5 B6",
        [(k + 1, *row) for k, row in enumerate(x.T)],
    )
emit(
    "catalogs",
    "channel " + " ".join("s" + str(k + 1) for k in i),
    [(k + 1, *row) for k, row in enumerate(M)],
)
# Strict per-catalog share 11/20. The remaining six rows have rank six.
F = np.array([5000 + 1000 * (i % 6 == k) for k in range(6)], dtype=np.int64)
F -= np.array([0, 0, 0, 0, 0, 1000], dtype=np.int64)[:, None]
H = np.vstack((np.full_like(i, 16500), 9 * F // 20))
Q = 11 * A[:, [0]] + 9 * A[:, 1:]
assert rank(Q) == rank(F) == rank(H) == 6
assert (H.sum(0) == 30000).all() and H[0].sum() == 825000
assert np.array_equal(20 * (A @ H), Q @ F) and not ((A @ H) % d).any()
emit(
    "fixed",
    "sample fixed first_other second third fourth fifth sixth collapsed_1 collapsed_2 collapsed_3 collapsed_4 collapsed_5 collapsed_6",
    [(k + 1, *H[:, k], *F[:, k]) for k in i],
)
emit(
    "scores",
    "pair_score midpoint_score",
    [(r, math.sqrt((1 + r) / 2)) for r in (0.9, 0.95, 0.99)],
)
grid = (10, 20, 30, 50, 70, 100, 200)
rows = []
for n, g in zip((3, 5, 7, 10, 15, 20), (10, 20, 30, 50, 100, 200)):
    u, v = 5.9 * math.exp(0.175 * n), 0.44 * n**2
    assert all(next(k for k in grid if k >= a) == g for a in (u, v))
    rows.append((n, g, round(u, 4), round(v, 4)))
emit("grid", "signatures read_first_grid_size exponential quadratic", rows)
# Same channel totals across signatures are unnecessary. A pooled cut can
# erase a dominant feature in a low-count synthetic catalog.
Z = np.zeros((96, 21), np.int64)
Z[0, -1] = 900
Z[1:, :20] = 100
Z[1, -1] = 100
assert (
    Z.sum() == 191000
    and Z[0].sum() * 100 < Z.sum()
    and Z[0, -1] * 10 == 9 * Z[:, -1].sum()
)
print(series[::100], H[0].sum(), Z[0].sum() / Z.sum())

# Step 3 and the scale convention, simple one-component calculations.
x = np.array([8, 8])
w = np.array([0.8, 0.2])
for h in [x.sum() / w.sum(), (w @ x) / (w @ w)]:
    y = h * w
    print(
        "exposure, squared loss, generalized KL",
        h,
        ((x - y) ** 2).sum(),
        (x * np.log(x / y) + y - x).sum(),
    )
assert Fraction(1 + 2, 2) * Fraction(2 + 1, 4) == Fraction(9, 8)
