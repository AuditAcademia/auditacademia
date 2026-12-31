"""Fit the NIST StRD Longley data and compare every regression statistic with the
certified values printed in Longley.dat.

Usage: python run.py Longley.dat

Two independent computations are run:
  1. exact rational normal equations (fractions.Fraction, no rounding until square roots);
  2. Householder QR in IEEE-754 double precision on centred predictors (numpy).

The data file is not stored in the repository. Get it from
https://itl.nist.gov/div898/strd/lls/data/LINKS/DATA/Longley.dat
and check that its sha256 is the pinned value below.
"""
import hashlib
import math
import re
import sys
from fractions import Fraction as F

PINNED_SHA256 = "fc4b0c824f8f0b834eb8e7d1c4c7e0b3cebdd7987bcb085e8f5e1007582480ea"
QUANTITIES = ["B0", "sd B0", "B1", "sd B1", "B2", "sd B2", "B3", "sd B3",
              "B4", "sd B4", "B5", "sd B5", "B6", "sd B6", "residual sd", "R-squared"]


def parse(path):
    raw = open(path, "rb").read()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != PINNED_SHA256:
        sys.exit(f"{path} has sha256 {digest}, expected {PINNED_SHA256}")
    lines = raw.decode("ascii").splitlines()
    certified = {}
    head = "\n".join(lines[30:51])
    tail = "\n".join(lines[51:60])
    for m in re.finditer(r"^\s*(B\d)\s+(\S+)\s+(\S+)\s*$", head, re.M):
        certified[m.group(1)] = float(m.group(2))
        certified["sd " + m.group(1)] = float(m.group(3))
    block = head + "\n" + tail
    certified["residual sd"] = float(re.search(r"Standard Deviation\s+(\S+)", block).group(1))
    certified["R-squared"] = float(re.search(r"R-Squared\s+(\S+)", block).group(1))
    rows = [ln.split() for ln in lines[60:76]]
    assert len(rows) == 16 and all(len(r) == 7 for r in rows), "data block is not 16 rows of 7 numbers"
    return digest, certified, rows


def exact_fit(rows):
    y = [F(r[0]) for r in rows]
    X = [[F(1)] + [F(v) for v in r[1:]] for r in rows]
    n, k = len(X), len(X[0])
    A = [[sum(r[i] * r[j] for r in X) for j in range(k)]
         + [sum(r[i] * yi for r, yi in zip(X, y))]
         + [F(int(i == j)) for j in range(k)] for i in range(k)]
    for c in range(k):
        p = next(i for i in range(c, k) if A[i][c])
        A[c], A[p] = A[p], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for i in range(k):
            if i != c and A[i][c]:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    beta = [A[i][k] for i in range(k)]
    inv_diag = [A[i][k + 1 + i] for i in range(k)]
    rss = sum((yi - sum(b * x for b, x in zip(beta, r))) ** 2 for r, yi in zip(X, y))
    mean = sum(y) / n
    s2 = rss / (n - k)
    out = {f"B{i}": float(beta[i]) for i in range(k)}
    out.update({f"sd B{i}": math.sqrt(s2 * inv_diag[i]) for i in range(k)})
    out["residual sd"] = math.sqrt(s2)
    out["R-squared"] = float(1 - rss / sum((yi - mean) ** 2 for yi in y))
    return out


def qr_fit(rows):
    import numpy as np
    data = np.array([[float(v) for v in r] for r in rows])
    y, Xraw = data[:, 0], data[:, 1:]
    mean = Xraw.mean(axis=0)
    X = np.column_stack([np.ones(len(y)), Xraw - mean])
    Q, R = np.linalg.qr(X)
    beta_c = np.linalg.solve(R, Q.T @ y)
    resid = y - X @ beta_c
    rss = float(resid @ resid)
    n, k = X.shape
    s2 = rss / (n - k)
    Rinv = np.linalg.inv(R)
    cov = s2 * (Rinv @ Rinv.T)
    beta0 = beta_c[0] - mean @ beta_c[1:]
    var0 = cov[0, 0] + mean @ cov[1:, 1:] @ mean - 2 * (mean @ cov[1:, 0])
    out = {"B0": float(beta0), "sd B0": math.sqrt(float(var0))}
    out.update({f"B{i}": float(beta_c[i]) for i in range(1, k)})
    out.update({f"sd B{i}": math.sqrt(float(cov[i, i])) for i in range(1, k)})
    out["residual sd"] = math.sqrt(s2)
    ybar = y.mean()
    out["R-squared"] = float(1 - rss / float(((y - ybar) @ (y - ybar))))
    return out


def digits(value, certified):
    if value == certified:
        return 15.0
    return max(0.0, min(15.0, -math.log10(abs(value - certified) / abs(certified))))


def report(name, got, certified):
    print(f"\n{name}")
    print(f"{'quantity':<13}{'certified':>23}{'computed':>23}{'digits':>8}")
    worst = 15.0
    for q in QUANTITIES:
        d = digits(got[q], certified[q])
        worst = min(worst, d)
        print(f"{q:<13}{certified[q]:>23.15g}{got[q]:>23.15g}{d:>8.1f}")
    print(f"smallest number of agreeing digits: {worst:.1f}")
    return worst


def main():
    digest, certified, rows = parse(sys.argv[1])
    print(f"Longley.dat sha256 {digest}")
    print(f"Python {sys.version.split()[0]}")
    import numpy
    print(f"numpy {numpy.__version__}")
    worst_exact = report("Exact rational normal equations (rounding only at the square roots and printing)",
                         exact_fit(rows), certified)
    worst_qr = report("Householder QR, IEEE-754 double precision, predictors centred", qr_fit(rows), certified)
    print("\nsummary")
    print(f"exact rational: {worst_exact:.1f} agreeing digits")
    print(f"centred QR:     {worst_qr:.1f} agreeing digits")


if __name__ == "__main__":
    main()
