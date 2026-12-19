"""Exhaustive small-sample regression test for the Figure 7 conditional bound.

No third-party dependencies. Run with python test_figure7.py.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from unittest import TestCase, main

from audit_figure7 import bound


@lru_cache(maxsize=None)
def km(group, horizon):
    value = Fraction(1)
    for time in (2, 5):
        events = group.count(time)
        if time <= horizon and events:
            value *= 1 - Fraction(events, sum(x >= time for x in group))
    return value


def concordance(low, high):
    people = [(t, 0) for t in low] + [(t, 1) for t in high]
    score, comparable = 0, 0
    for a, b in combinations(people, 2):
        (t, first), (u, second) = sorted((a, b))
        if t == u or t not in (2, 5):
            continue
        score += 1 if first > second else .5 if first == second else 0
        comparable += 1
    return score / comparable if comparable else None


class BoundsTest(TestCase):
    def test_exhaustive(self):
        # Events at times 2 and 5. Censoring at 1, 3, 4 or 6. The split is after time 3.
        for times in product(range(1, 7), repeat=6):
            low, high = times[:3], times[3:]
            k = max(sum(t in (1, 3) for t in group) for group in (low, high))
            actual = concordance(low, high)
            for error in (Fraction(0), Fraction(1, 20)):
                limits = bound(3, 3, km(low, 3), km(high, 3), km(high, 6), error, k)
                self.assertGreaterEqual(limits["total_high_events_max"],
                                        sum(t in (2, 5) for t in high), times)
                self.assertLessEqual(limits["low_at_risk_min"], sum(t > 3 for t in low), times)
                self.assertLessEqual(limits["high_events_min"], high.count(2), times)
                if actual is not None:
                    self.assertGreaterEqual(limits["binary_c_upper"] + 1e-6, actual, times)


if __name__ == "__main__":
    main()
