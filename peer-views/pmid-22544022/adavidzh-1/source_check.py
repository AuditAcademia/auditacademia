"""Check the two pinned source implementations of the power equation.

Inputs:
  PureCN_2.20.0.tar.gz  Bioconductor 3.24 archive
  Power_calc.R          getzlab/ABSOLUTE v1.5, commit b68368ba...
Run: python3 -I -B source_check.py PureCN_2.20.0.tar.gz Power_calc.R
"""
import hashlib
import math
import sys
import tarfile
from pathlib import Path

archive, control = (Path(p) for p in sys.argv[1:])
assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
    "21d60ca8f3757bc596970d62c04fdd4c4b3d295efc63d461b88bc00eb1e0f4af"
)
assert hashlib.sha256(control.read_bytes()).hexdigest() == (
    "ee3ec4b7a72d5aacace5bba56ce9c66aba1ee8246d8bfdd2fabc354ae0045606"
)
with tarfile.open(archive) as tf:
    body = tf.extractfile("PureCN/R/powerDetectSomatic.R").read()
    test = tf.extractfile("PureCN/tests/testthat/test_calculatePowerDetectSomatic.R").read()
assert hashlib.sha256(body).hexdigest() == (
    "c8a3adca94d0d497fda32d05360b372a2256d497848e3e0c7819deec9c3c26f9"
)
# The inspected function adds .d(k) * dbinom(k, ...) to 1 - sum(0:(k-1)).
assert b"dbinom(m, size = coverage, prob = error / 3)" in body
assert b"(fpr - .pk(k)) / (.pk(k - 1) - .pk(k))" in body
assert b".d(k) * dbinom(k, size = coverage, prob = f)" in body
assert body.count(b"dbinom(m, size = coverage, prob = error / 3)") == 2
assert b"0.6407084" in test
# The later ABSOLUTE reference function already uses the lower count.
control_text = control.read_text()
assert "cval * p1[ks - 1]" in control_text
assert "cval * p1[ks]" not in control_text
print("source hashes and inspected lines match")

q = 0.001 / 3
A = 5e-7


def pmf(n, f, m):
    return math.comb(n, m) * f**m * (1 - f) ** (n - m)


def tail(n, f, k):
    return sum(pmf(n, f, m) for m in range(k, n + 1))


# PureCN's helper: min(1-based which(.pk < fpr)) - 1.
n = 442
vals = [1.0] + [pmf(n, q, m) for m in range(1, n + 1)]
k_purecn = min(i for i, v in enumerate(vals, start=1) if v < A) - 1
k_tail = next(k for k in range(1, n + 1) if tail(n, q, k) <= A)
assert k_purecn == 5 and k_tail == 6
print("n=442: PureCN helper selects k=%d; tail rule requires k=%d" % (k_purecn, k_tail))

# Four-read example under the source's point-mass coefficient and printed addition.
n = 4
d_mass = (A - pmf(n, q, 3)) / (pmf(n, q, 2) - pmf(n, q, 3))
source_power = tail(n, 0.89, 3) + d_mass * pmf(n, 0.89, 3)
assert abs(d_mass - 0.7504447749027329) < 1e-14
assert abs(source_power - 1.1703865031080982) < 1e-12
print("n=4: source-style point-mass k=3, d=%.16f, power=%.16f" % (d_mass, source_power))
print("ALL SOURCE CHECKS PASS")
