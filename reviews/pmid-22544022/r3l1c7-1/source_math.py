"""Independent mathematical translation of two source listings. No R code is run here."""

import hashlib
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.stats import binom

from power import cutoff, prob, write

archive, control, out = map(Path, sys.argv[1:])


def check(content, digest):
    assert hashlib.sha256(content).hexdigest() == digest


check(
    archive.read_bytes(),
    "21d60ca8f3757bc596970d62c04fdd4c4b3d295efc63d461b88bc00eb1e0f4af",
)
check(
    control.read_bytes(),
    "ee3ec4b7a72d5aacace5bba56ce9c66aba1ee8246d8bfdd2fabc354ae0045606",
)
with tarfile.open(archive) as z:

    def get(s):
        return z.extractfile("PureCN/" + s).read()

    body = get("R/powerDetectSomatic.R")
    check(body, "c8a3adca94d0d497fda32d05360b372a2256d497848e3e0c7819deec9c3c26f9")
    assert body.count(b"dbinom(m, size = coverage, prob = error / 3)") == 2
    assert b".d(k) * dbinom(k, size = coverage, prob = f)" in body
    assert b"0.6407084" in get("tests/testthat/test_calculatePowerDetectSomatic.R")
assert b"cval * p1[ks - 1]" in control.read_bytes()
q = 0.001 / 3
a = 5e-7


def estimate(n, f):
    # Exact mathematical form of the point-mass cutoff at defaults
    n = np.atleast_1d(n)
    f = np.broadcast_to(f, n.shape)
    k = np.ones_like(n)
    while True:
        mask = binom.pmf(k, n, q) >= a
        if not mask.any():
            break
        k += mask
    assert (k <= n).all() and (k >= 2).all()
    m = binom.pmf(k, n, q)
    d = (a - m) / (binom.pmf(k - 1, n, q) - m)
    h, g = cutoff(n, q, a)
    return np.array(
        [
            n,
            f,
            k,
            h,
            binom.sf(k - 1, n, q),
            prob(f, n, k, d, "printed"),
            prob(f, n, k, d, "boundary"),
            prob(f, n, h, g, "printed"),
            prob(f, n, h, g, "boundary"),
        ]
    ).T


examples = []
for n, f in [
    (4, 0.89),
    (4, 0.88),
    (5, 0.5),
    (5, 0.76),
    (33, 0.125),
    (45, 0.2),
    (50, 0.1),
    (50, 0.06),
    (330, 0.02),
    (442, 0.01),
]:
    examples.append(estimate(n, f)[0])
    print(n, f, examples[-1][2:4], examples[-1][5:])
write(
    out / "implementations.csv",
    "depth f mass_k tail_k null_tail_at_mass_k mass_printed mass_boundary tail_printed tail_boundary",
    examples,
)
# Parameter grids in the PureCN documentation. Ignore machine noise around 1.
result = []
for fig, nmax, c in [("S7b", 35, 1), ("S7c", 350, 0.2)]:
    n = np.arange(5, nmax + 1)
    for p in [0.1, 0.15, 0.2, 0.25, 0.4, 0.6, 1]:
        z = estimate(n, p * c / 2)
        x, y = z[:, 5], z[:, 8]

        def first_pass(x):
            idx = np.flatnonzero(x > 0.8)
            return n[idx[0]] if len(idx) else ""

        result.append(
            [
                fig,
                p,
                len(n),
                sum(x > 1 + 1e-10),
                max(x),
                sum((x > 0.8) != (y > 0.8)),
                first_pass(x),
                first_pass(y),
                max(abs(x - y)),
            ]
        )
print(result)
write(
    out / "documentation.csv",
    "panel purity n above_one max_power different_decisions first_mass_printed first_tail_boundary max_absolute_gap",
    result,
)
