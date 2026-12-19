"""Independent standard-library calculation. No imports from the main analysis."""

import csv
import sys
from decimal import Decimal as D
from decimal import getcontext
from functools import lru_cache
from math import comb
from pathlib import Path

getcontext().prec = 55
target = D(".8")
one = D(1)


def masses(n, f):
    # Generate successive binomial terms analytically. Inputs are interior.
    val = (1 - f) ** n
    yield val
    for m in range(1, n + 1):
        val = val * f * (n - m + 1) / ((1 - f) * m)
        yield val


@lru_cache(None)
def rule(n, q, alpha):
    rem = one
    for m, term in enumerate(masses(n, q)):
        rem -= term
        if rem <= alpha:
            return m + 1, (alpha - rem) / term
    raise ValueError


def value(n, f, alt=True):
    q, a = (D(".001"), D("1e-7")) if alt else (D(".001") / 3, D("5e-7"))
    k, d = rule(n, q, a)
    terms = masses(n, f)
    lower = [next(terms) for _ in range(k)]
    strict = 1 - sum(lower)
    return strict + d * lower[-1], strict + d * next(terms, D(0)), k, d


s1, path = map(Path, sys.argv[1:])
with s1.open(encoding="utf8") as fp:
    rows = list(csv.DictReader(fp, delimiter="\t"))
actual = {i for i, r in enumerate(rows, 2) if r["purity"] != "NA"}
out = []
counts = [0, 0, 0]
for trial in csv.DictReader((path / "witnesses.csv").open()):
    i = int(trial["line"])
    actual.remove(i)
    r = rows[i - 2]
    p, t = D(trial["constructed_p"]), D(trial["constructed_ploidy"])
    f = p / (2 * (1 - p) + p * t)
    assert abs(f - D(trial["constructed_f"])) < D("1e-14")
    assert abs(f * t - D(trial["constructed_DNA_fraction"])) < D("1e-14")
    assert 0 < p <= 1 and t > 0
    for val, col in zip(
        [p, t, f, f * t], ["purity", "ploidy", "Delta", "Cancer DNA fraction"]
    ):
        assert abs(val - D(r[col])) < D(".005")
    n = int(r["Coverage for 80% power"])
    assert n == int(trial["first_depth"])
    prev = max(value(j, f)[0] for j in range(1, n))
    v = value(n, f)[0]
    assert prev < target <= v
    counts[0] += 1
    counts[1] += n - 1
    printed = value(n, D(r["Delta"]), False)[1]
    if printed > 1:
        counts[2] += 1
        out.append([i, str(printed)])
assert not actual and counts[0] == 2420 and counts[2] == 7
print("Witnesses, earlier depths, impossible", counts)
print("33 reads", value(33, D(".125"), False), value(33, D(".125"))[0])
with (path / "decimal.csv").open("w", newline="") as fp:
    w = csv.writer(fp, lineterminator="\n")
    w.writerow(["line", "printed_55_digits"])
    w.writerows(out)


# Conditional enumeration for a sensitivity check, treating each event
# as a distinct person. This requires the size of the subgroup at risk.
def fisher(n2, yes1=13, yes2=2):
    total = yes1 + yes2

    def weight(m):
        return comb(93, m) * comb(n2, total - m)

    return D(
        sum(weight(m) for m in range(total + 1) if weight(m) <= weight(yes1))
    ) / comb(93 + n2, total)


print(
    "NF1 hypothetical",
    fisher(121),
    [n for n in range(15, 122) if round(fisher(n), 3) == D(".002")],
)
print("If two events in one of the 93", fisher(121, 12, 2))
print("95% one-sided bound for 0/1000", 1 - D(".05") ** D(".001"))
