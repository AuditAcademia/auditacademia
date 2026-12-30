"""Independent exact-arithmetic checks of the two printed equations in Zack et al. (2013).

Source text: PMC3966983 full text (sha256 798400a1f0775cfaa06a4536e1eddbe9b9058aefaecf607ca31d5039f6096eba),
Online Methods 5 (Impurity-corrected GISTIC) and 7 (Correlation analysis).
No external dependencies and no patient data.
Run: python3 -I -B verify_math.py
"""
from fractions import Fraction as F


def isar(alpha, tau, q):
    alpha, tau, q = map(F, (alpha, tau, q))
    normal = 2 * (1 - alpha)
    D = alpha * tau + normal
    R = (alpha * q + normal) / D
    corrected = q / tau
    printed = R / alpha - normal / (alpha * tau)
    expected_residual = R * (1 - alpha) * (tau - 2) / (alpha * tau)
    assert printed - corrected == expected_residual
    return D, R, corrected, printed


print("ISAR: alpha tau q | D | R | q/tau | printed | printed-corrected")
for alpha, tau, q in [(F(1, 2), 4, 2), (F(1, 2), 4, 3), (F(1, 2), 4, 4), (F(1, 2), 4, 5),
                      (F(1, 2), F(3, 2), 2), (1, 4, 3), (F(1, 2), 2, 1)]:
    D, R, c, p = isar(alpha, tau, q)
    print(f"  {alpha} {tau} {q} | {D} | {R} | {c} | {p} | {p - c}")

# The worked example of the report: a 25% relative loss becomes a gain, and a balanced
# four-copy state becomes 3/2.
D, R, c, p = isar(F(1, 2), 4, 3)
assert (D, R, c, p) == (3, F(5, 6), F(3, 4), F(7, 6))
assert p > 1 and c < 1
# The reverse direction: alpha=1/2, tau=1.5, q=2.
D, R, c, p = isar(F(1, 2), F(3, 2), 2)
assert (c, p) == (F(4, 3), F(20, 21))
# The residual vanishes only at alpha=1 or tau=2.
for a in range(1, 11):
    for t in range(1, 13):
        for q in range(13):
            alpha, tau = F(a, 10), F(t, 2)
            residual = isar(alpha, tau, q)[3] - isar(alpha, tau, q)[2]
            assert (residual == 0) == (alpha == 1 or tau == 2)


def acceptance(A0, Anew, D0, Dnew, Tamp=F(1), Tdel=F(1)):
    def term(old, new, T):
        return T * sum(F(n - o, o + 1) for o, n in zip(old, new))
    E = term(A0, Anew, Tamp) + term(D0, Dnew, Tdel)
    return E, 1 - E


# Two chromosomes with amplified-marker counts (1,0) and (0,9), baseline totals (1,9),
# no deletions, unit temperature. Swapping produces (0,10) or (10,0).
A0, D0 = (F(1), F(9)), (F(0), F(0))
print("\nAnnealing (T_amp=1, deletions unchanged):")
for proposed in [(F(0), F(10)), (F(10), F(0)), (F(1), F(9)), (F(4), F(6))]:
    E, p = acceptance(A0, proposed, D0, D0)
    print(f"  baseline {tuple(A0)} -> {tuple(proposed)}: E={E}, p={p}")
assert acceptance(A0, (F(0), F(10)), D0, D0) == (F(-2, 5), F(7, 5))
assert acceptance(A0, (F(10), F(0)), D0, D0) == (F(18, 5), F(-13, 5))
assert acceptance(A0, (F(1), F(9)), D0, D0) == (0, 1)
assert acceptance(A0, (F(4), F(6)), D0, D0) == (F(6, 5), F(-1, 5))
# Equal baselines cannot see redistribution.
assert acceptance((F(10), F(10)), (F(15), F(5)), D0, D0) == (0, 1)
print("ALL EXACT CHECKS PASS")
