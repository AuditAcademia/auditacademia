"""Check the displayed ISAR and chromosome-swap equations in Zack et al.

Source: doi:10.1038/ng.2760, main PDF page 9, Online Methods.
This is independent arithmetic on synthetic inputs, with no patient records.
Run with Python 3.10+ from this directory: python check_equations.py
"""

from fractions import Fraction as F
from itertools import product


def isar(alpha, tau, q):
    """Return D, R, q/tau, printed R' and the signed difference."""
    alpha, tau, q = map(F, (alpha, tau, q))
    if not (0 < alpha <= 1 and tau > 0 and q >= 0):
        raise ValueError("Need 0 < alpha <= 1, tau > 0 and q >= 0.")
    normal = 2 * (1 - alpha)
    D = alpha * tau + normal
    R = (alpha * q + normal) / D
    recovered_q = D * R / alpha - normal / alpha
    expected = q / tau
    printed = R / alpha - normal / (alpha * tau)
    assert recovered_q == q
    assert expected == (D * R - normal) / (alpha * tau)
    assert expected == 1 + D * (R - 1) / (alpha * tau)
    assert printed - expected == R * (1 - alpha) * (tau - 2) / (alpha * tau)
    assert (expected < 1 < printed) == (D / tau < R < 1)
    assert (printed < 1 < expected) == (1 < R < D / tau)
    return D, R, expected, printed, printed - expected


def check_isar():
    print("ISAR | exact synthetic examples")
    print("alpha tau q D R q/tau printed printed-minus-q/tau")
    examples = [
        (F(1, 2), 4, 2), (F(1, 2), 4, 3), (F(1, 2), 4, 4),
        (F(1, 2), 4, 5), (F(1, 4), 4, 3),
        (1, 4, 3), (F(1, 2), 2, 1), (F(1, 2), F(3, 2), 2),
        (F(1, 2), F(3, 2), 0),
    ]
    for args in examples:
        print(*args, *isar(*args))
    n = 0
    for a, t, q in product(range(1, 11), range(1, 13), range(13)):
        alpha, tau = F(a, 10), F(t, 2)
        residual = isar(alpha, tau, q)[-1]
        assert (residual == 0) == (alpha == 1 or tau == 2)
        n += 1
    print(f"Checked {n} exact cases with alpha=a/10, tau=t/2, q=0..12.")


def totals(chromosomes):
    """Each row gives the marker counts on one chromosome in two samples."""
    return tuple(map(sum, zip(*chromosomes)))


def swap(chromosomes, index):
    return tuple(row[::-1] if i == index else row
                 for i, row in enumerate(chromosomes))


def signed_sum(original, proposed):
    assert sum(original) == sum(proposed)
    return sum(F(new - old, old + 1)
               for old, new in zip(original, proposed, strict=True))


def acceptance(A0, Anew, D0=(0, 0), Dnew=(0, 0), T_amp=1, T_del=1):
    """On page 9, D here counts deleted markers, unrelated to D in ISAR."""
    E = T_amp * signed_sum(A0, Anew) + T_del * signed_sum(D0, Dnew)
    return E, 1 - E


def check_annealing():
    print("\nAnnealing | exact synthetic examples, T_amp=1, unchanged deletions")
    print("A0 | A_current | A_proposed | E_total | printed 1-E_total")
    unequal = ((1, 0), (0, 9))
    third = ((1, 0), (0, 3), (0, 6))
    equal = ((0, 5), (10, 5))
    for original, current, index, expected in [
        (unequal, unequal, 0, F(7, 5)),
        (unequal, unequal, 1, F(-13, 5)),
        (third, third, 1, F(-1, 5)),
        (unequal, swap(unequal, 0), 0, F(1)),
        (equal, equal, 0, F(1)),
    ]:
        proposed = swap(current, index)
        A0, At, Anew = map(totals, (original, current, proposed))
        E, p = acceptance(A0, Anew)
        assert p == expected
        print(A0, At, Anew, E, p, sep=" | ")

    # A change in one signed sum need not determine the total energy.
    assert acceptance((1, 9), (0, 10), (9, 1), (8, 2)) == (0, 1)
    print("Opposite deletion contribution: (9, 1) -> (8, 2) offsets "
          "the first amplification case at T_del=1, giving p=1.")

    # Verify the step identity from each possible initial orientation of
    # two chromosomes. Baseline stays fixed, even for nonidentity starts.
    n = 0
    for a, b, c, d in product(range(5), repeat=4):
        rows = ((a, b), (c, d))
        x, y = base = totals(rows)
        for flags in product((False, True), repeat=2):
            current = tuple(row[::-1] if flip else row
                            for row, flip in zip(rows, flags, strict=True))
            At = totals(current)
            for index in (0, 1):
                Anew = totals(swap(current, index))
                k = At[0] - Anew[0]
                change = signed_sum(base, Anew) - signed_sum(base, At)
                assert change == k * (F(1, y + 1) - F(1, x + 1))
                if x == y:
                    assert signed_sum(base, Anew) == 0
                n += 1
    print(f"Checked {n} ordered proposals with 0..4 markers per entry.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    check_isar()
    check_annealing()
