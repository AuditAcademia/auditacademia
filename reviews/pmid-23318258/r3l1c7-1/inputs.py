"""Read only the two count matrices and check archival source as text.
No MATLAB file is executed. The two experimental fits below are independent.
"""

import csv
import hashlib
import sys
from io import BytesIO
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment

src = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(exist_ok=True, parents=True)
assert (
    hashlib.sha256(src.read_bytes()).hexdigest()
    == "a004df98fae3d83de04f42ecec19f5f1c85b026b3cbd8de6be5cfd3b1241a1e7"
)
z = ZipFile(src)


def emit(name, header, rows):
    with (out / (name + ".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def lines(name):
    return (
        z.read("code/" + ("" if name == "example2" else "source/") + name + ".m")
        .decode("latin1")
        .splitlines()
    )


assert "v./(w*h)" in lines("nmf")[70] and "v./(w*h)" in lines("nmf")[72]
assert "/ total" in lines("extract")[38] and "* total" in lines("extract")[39]
assert (
    "0.07" in lines("deconvolute")[17]
    and "0.01" in lines("decipherMutationalProcesses")[16]
)
assert "'fro'" in lines("example2")[45] and " < removeWeak" in lines("removeWeak")[15]


def get(prefix, shape):
    key = next(k for k in z.namelist() if k.startswith("code/input/" + prefix))
    x = loadmat(BytesIO(z.read(key)), variable_names=["originalGenomes"])[
        "originalGenomes"
    ]
    assert x.shape == shape and x.min() >= 0 and (x == x.astype(np.int64)).all()
    return x.astype(np.int64)


def audit(x, name):
    total = x.sum()
    m = x.sum(1)
    order = m.argsort(kind="stable")
    c = m[order].cumsum() * 100
    k = int((c < total).sum())
    assert k == int((c <= total).sum())
    boundary = m[order[k - 1]]
    fixed = np.flatnonzero(m < boundary)
    ties = np.flatnonzero(m == boundary)
    rows = []
    for choice, extra in enumerate(combinations(ties, k - len(fixed)), 1):
        dropped = np.sort([*fixed, *extra])
        loss = x[dropped].sum(0)
        pct = loss / x.sum(0) * 100
        j = pct.argmax()
        rows.append(
            [
                choice,
                " ".join(map(str, dropped + 1)),
                k,
                total,
                loss.sum(),
                round(100 * loss.sum() / total, 6),
                int((loss * 100 > x.sum(0)).sum()),
                j + 1,
                loss[j],
                x[:, j].sum(),
                round(pct[j], 6),
                round(np.linalg.norm(x[dropped]), 6),
            ]
        )
    print(name, rows)
    emit(
        name + "_filter",
        "option discarded_rows_1based n_rows total removed percent columns_over_one_percent worst_column lost_there column_total worst_percent residual_floor",
        rows,
    )
    loss = x[order[:k]].sum(0)
    t = x.sum(0)
    ss = (x * x).sum(0)
    emit(
        name + "_columns",
        "column total excluded_stable_order percent_excluded share_of_counts_pct share_of_squares_pct",
        [
            (
                i + 1,
                t[i],
                loss[i],
                round(100 * loss[i] / t[i], 6),
                round(100 * t[i] / total, 6),
                round(100 * ss[i] / ss.sum(), 6),
            )
            for i in range(x.shape[1])
        ],
    )
    return np.delete(x, order[:k], axis=0)


G = get("21_", (96, 21))
X = audit(G, "genomes").astype(float)
audit(get("100_", (192, 100)), "exomes")
print(
    "largest input",
    G.sum(0).argmax() + 1,
    G.sum(0).max(),
    G.sum(0).max() / G.sum(),
    (G * G).sum(0).max() / (G * G).sum(),
)
# Counterfactual fits. Compare losses with matched positive starting values,
# a fixed rank, no bootstrap, no clustering, no early stop and no trimming.
# L1 normalization fixes units. Floors guard against division by zero.
eps = 1e-15


def fit(w, h, kl):
    for sweep in range(1, 4001):
        if kl:
            h *= (w.T @ (X / np.maximum(w @ h, eps))) / np.maximum(
                w.sum(0)[:, None], eps
            )
            w *= ((X / np.maximum(w @ h, eps)) @ h.T) / np.maximum(h.sum(1), eps)
        else:
            h *= (w.T @ X) / np.maximum((w.T @ w) @ h, eps)
            w *= (X @ h.T) / np.maximum(w @ (h @ h.T), eps)
        if sweep % 20 == 0:
            col = w.sum(0)
            assert col.min() > eps
            w /= col
            h *= col[:, None]
        if sweep in (1000, 4000):
            y = w @ h
            pos = X > 0
            d = (
                y.sum()
                - X.sum()
                + (X[pos] * np.log(X[pos] / np.maximum(y[pos], eps))).sum()
            )
            yield sweep, w.copy(), h.copy(), np.linalg.norm(y - X), d


def compare(a, b):
    # Pair by minimum sum of absolute profile differences, independent of exposures.
    dist = abs(a[1][:, :, None] - b[1][:, None, :]).sum(0)
    ix, jx = linear_sum_assignment(dist)
    avg = dist[ix, jx].mean() / 2

    def shares(h):
        return h / h.sum(0)

    tv = abs(shares(a[2])[ix] - shares(b[2])[jx]).sum(0) / 2
    minimum = (
        abs(np.sort(shares(a[2]), axis=0) - np.sort(shares(b[2]), axis=0)).sum(0) / 2
    )
    assert (minimum <= tv + 1e-10).all()
    return avg, np.median(tv), tv.max(), int(tv.argmax() + 1), np.median(minimum)


records = []
fits = {}
for seed in range(10):
    rng = np.random.default_rng(seed)
    W = rng.random((len(X), 4))
    W /= W.sum(0)
    H = rng.random((4, X.shape[1]))
    H *= X.sum(0) / H.sum(0)
    for a, b in zip(fit(W.copy(), H.copy(), False), fit(W.copy(), H.copy(), True)):
        records.append(
            (seed, a[0], *(round(v, 6) for v in (*a[3:], *b[3:], *compare(a, b))))
        )
    fits[seed] = (a, b)
emit(
    "fits",
    "seed sweeps euclid_norm euclid_divergence kl_norm kl_divergence mean_profile_tv median_sample_tv max_sample_tv column median_best_per_sample_tv",
    records,
)
print(np.array(records[1::2]).min(0), np.array(records[1::2]).max(0))
rows = []
for i, j in combinations(fits, 2):
    for k, name in enumerate(("euclid", "kl")):
        rows.append(
            (name, i, j, *(round(v, 6) for v in compare(fits[i][k], fits[j][k])))
        )
emit(
    "within",
    "loss seed_a seed_b mean_profile_tv median_sample_tv max_sample_tv column median_best_per_sample_tv",
    rows,
)
for name in ["euclid", "kl"]:
    print(name, np.percentile([r[4] for r in rows if r[0] == name], [0, 50, 100]))
print("across", np.median([r[7] for r in records[1::2]]))

for label, group in [
    ("1000", [r[-1] for r in records if r[1] == 1000]),
    ("4000", [r[-1] for r in records if r[1] == 4000]),
    ("euclid", [r[-1] for r in rows if r[0] == "euclid"]),
    ("kl", [r[-1] for r in rows if r[0] == "kl"]),
]:
    print(label, np.percentile(group, [0, 50, 100]))

# Optional inputs to the isolated clustering experiment, never published.
if len(sys.argv) > 3:
    private = Path(sys.argv[3])
    private.mkdir()
    for k, tag in enumerate(("euclid", "kl")):
        w = np.column_stack([fits[i][k][1] for i in fits])
        h = np.vstack([fits[i][k][2] for i in fits])
        assert w.shape == (89, 40) and h.shape == (40, 21)
        np.savetxt(
            private / (tag + ".csv"), np.hstack((w.T, h)), delimiter=",", fmt="%.14g"
        )
