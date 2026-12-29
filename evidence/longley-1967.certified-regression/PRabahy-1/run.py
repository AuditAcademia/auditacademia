"""Fit the NIST StRD Longley data and compare with the certified values.

Standard library only. Usage: python run.py Longley.dat
The data file is not included here. Get it from
https://itl.nist.gov/div898/strd/lls/data/LINKS/DATA/Longley.dat
"""
import hashlib, math, platform, sys
from fractions import Fraction as F

PINNED = "fc4b0c824f8f0b834eb8e7d1c4c7e0b3cebdd7987bcb085e8f5e1007582480ea"
raw = open(sys.argv[1], "rb").read()
digest = hashlib.sha256(raw).hexdigest()
if digest != PINNED:
    sys.exit(f"Longley.dat has sha256 {digest}, expected {PINNED}")
lines = raw.decode("ascii").splitlines()

cert = {}
for ln in lines[30:51]:                       # certified values, lines 31 to 51
    p = ln.split()
    if len(p) == 3 and p[0][0] == "B" and p[0][1:].isdigit():
        cert[p[0]] = p[1]; cert["sd " + p[0]] = p[2]
    elif ln.strip().startswith("Standard Deviation") and len(p) == 3:
        cert["residual sd"] = p[2]
    elif p and p[0] == "R-Squared":
        cert["R-squared"] = p[1]
rows = [ln.split() for ln in lines[60:76]]    # data, lines 61 to 76
assert len(rows) == 16 and all(len(r) == 7 for r in rows)


def summarise(beta, inv_diag, X, y, sqrt):
    n, k = len(X), len(X[0])
    rss = sum((yi - sum(b * x for b, x in zip(beta, r))) ** 2 for r, yi in zip(X, y))
    mean = sum(y) / n
    s2 = rss / (n - k)
    out = {f"B{i}": b for i, b in enumerate(beta)}
    out.update({f"sd B{i}": sqrt(s2 * d) for i, d in enumerate(inv_diag)})
    out["residual sd"] = sqrt(s2)
    out["R-squared"] = 1 - rss / sum((yi - mean) ** 2 for yi in y)
    return out


def exact():
    """Normal equations in exact rational arithmetic. Rounding happens only when printing."""
    y = [F(r[0]) for r in rows]
    X = [[F(1)] + [F(v) for v in r[1:]] for r in rows]
    k = 7
    A = [[sum(r[i] * r[j] for r in X) for j in range(k)] + [sum(r[i] * yi for r, yi in zip(X, y))]
         + [F(int(i == j)) for j in range(k)] for i in range(k)]
    for c in range(k):
        p = next(i for i in range(c, k) if A[i][c])
        A[c], A[p] = A[p], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for i in range(k):
            if i != c and A[i][c]:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return summarise([A[i][k] for i in range(k)], [A[i][k + 1 + i] for i in range(k)], X, y,
                     lambda v: math.sqrt(v))


def double(center):
    """Householder QR in ordinary double precision, with or without centred predictors."""
    y = [float(r[0]) for r in rows]
    raw_x = [[float(v) for v in r[1:]] for r in rows]
    m = [math.fsum(c) / 16 for c in zip(*raw_x)] if center else [0.0] * 6
    X = [[1.0] + [v - a for v, a in zip(r, m)] for r in raw_x]
    n, k = 16, 7
    R = [r[:] + [yi] for r, yi in zip(X, y)]
    for c in range(k):
        norm = math.sqrt(math.fsum(R[i][c] ** 2 for i in range(c, n)))
        alpha = -math.copysign(norm, R[c][c])
        v = [R[i][c] for i in range(c, n)]; v[0] -= alpha
        vv = math.fsum(t * t for t in v)
        for j in range(c, k + 1):
            s = 2 * math.fsum(v[i - c] * R[i][j] for i in range(c, n)) / vv
            for i in range(c, n):
                R[i][j] -= s * v[i - c]
    def back(b):
        x = [0.0] * k
        for i in reversed(range(k)):
            x[i] = (b[i] - math.fsum(R[i][j] * x[j] for j in range(i + 1, k))) / R[i][i]
        return x
    beta = back([R[i][k] for i in range(k)])
    Rinv = list(zip(*[back([float(i == j) for i in range(k)]) for j in range(k)]))
    if center:                                # move the intercept back to the original scale
        beta[0] -= math.fsum(b * a for b, a in zip(beta[1:], m))
        Rinv[0] = tuple(Rinv[0][j] - math.fsum(m[i] * Rinv[i + 1][j] for i in range(6)) for j in range(k))
        X = [[1.0] + r for r in raw_x]
    return summarise(beta, [math.fsum(v * v for v in r) for r in Rinv], X, y, math.sqrt)


def digits(value, certified):
    """Log relative error: how many leading digits agree, at most the 15 NIST gives."""
    c = float(certified); d = abs(float(value) - c) / abs(c)
    return 15.0 if d == 0 else min(15.0, -math.log10(d))


print(f"Longley.dat sha256 {digest}")
print(f"{platform.python_implementation()} {platform.python_version()}, standard library only, "
      f"double precision {sys.float_info.mant_dig} bits")
for name, res in (("Exact rational arithmetic", exact()),
                  ("Householder QR, double precision, predictors centred", double(True)),
                  ("Householder QR, double precision, predictors as printed", double(False))):
    print(f"\n{name}\n{'quantity':<12} {'certified':>22} {'computed':>24} {'digits':>7}")
    worst = 99
    for key, c in cert.items():
        g = digits(res[key], c); worst = min(worst, g)
        print(f"{key:<12} {c:>22} {float(res[key]):>24.15g} {g:>7.1f}")
    print(f"smallest number of agreeing digits: {worst:.1f}")
