"""PureCN calculation and two comparators. All arguments refer to one variant."""

import numpy as np
from scipy.special import betainc, gammaln
from scipy.stats import binom

ALPHA = 5e-7


def threshold(n, tail=False, error=0.001):
    # Scope of this implementation: modest depths with P_q(X=1) >= alpha.
    n = np.asarray(n)
    q = np.asarray(error) / 3
    assert np.all(binom.pmf(1, n, q) >= ALPHA)
    k = binom.isf(ALPHA, n, q).astype(int) + 1
    null = (lambda i: binom.sf(i - 1, n, q)) if tail else (lambda i: binom.pmf(i, n, q))
    while np.any(null(k - 1) < ALPHA):
        k = k - (null(k - 1) < ALPHA)
    assert np.all((null(k) < ALPHA) & (null(k - 1) >= ALPHA) & (k <= n))
    d = (ALPHA - null(k)) / (null(k - 1) - null(k))
    return k, d


def power(n, k, d, f, boundary=False):
    h = k - int(boundary)
    # Upper tail, plus a fraction of either k (published) or k-1 (boundary repair).
    p = np.exp(
        gammaln(n + 1)
        - gammaln(h + 1)
        - gammaln(n - h + 1)
        + h * np.log(f)
        + (n - h) * np.log1p(-f)
    )
    return betainc(k, n - k + 1, f) + d * p


RULES = {"original": (False, False), "boundary": (False, True), "fixed": (True, True)}


def evaluate(n, f, rule, error=0.001):
    tail, b = RULES[rule]
    k, d = threshold(n, tail, error)
    return power(n, k, d, f, b)


def inverse(n, k, d, y, boundary=False):
    # First crossing of y < 1. The original can overshoot 1 but returns to 1.
    lo, hi = np.zeros_like(n, dtype=float), np.ones_like(n, dtype=float)
    for _ in range(39):
        f = (lo + hi) / 2
        below = power(n, k, d, f, boundary) < y
        lo, hi = np.where(below, f, lo), np.where(below, hi, f)
    return (lo + hi) / 2
