"""Audit the founder argument. Standard library only, no private records or network."""
from fractions import Fraction
from math import comb, prod, log, log2, isclose

# Linder & Gartler, Science 150 p.68 Table 1, counts of A-only, B-only.
first = {"3": (2, 3), "4": (4, 1), "5": (5, 2), "6": (3, 1), "11": (3, 3)}
# Fifth Berkeley Symposium vol.4 p.627 Table I, "Normal Tumors without Capsules".
# A only, B only, AB. Empty cells are zero. The same five rows recur.
series = {
    "134": (1, 0, 0), "139": (0, 0, 0),
    "3": (2, 3, 0), "4": (4, 1, 0), "5": (5, 2, 0), "6": (3, 1, 0),
    "11": (3, 3, 0), "40": (1, 0, 0), "41": (0, 1, 1), "43": (0, 0, 0),
    "49": (10, 3, 0), "51": (7, 3, 0), "60": (1, 4, 0), "67": (3, 5, 0),
    "S6": (5, 1, 0), "S16": (4, 23, 0), "73": (4, 18, 0),
}
assert all(series[k] == (*v, 0) for k, v in first.items())
totals = lambda rows: tuple(map(sum, zip(*rows.values())))
assert totals(first) == (17, 10)
assert totals(series) == (53, 68, 1)
print("1965 A/B", totals(first), "Berkeley A/B/AB", totals(series))
print("Same five case IDs and splits. Do not add the 27 again.")
n1, n2 = sum(totals(first)), sum(totals(series)[:2])
assert n1 == 27 and n2 == 121
L = 10000 ** (1 / 3)
print(f"Side L = {L:.9f} (continuous interpolation)")
qq = {"Printed": 0.96,
      "Every crossing changes label, uniform start": 1 - 1/L,
      "Independent labels, uniform start": 1 - 1/(2*L),
      "Independent labels, pairs touching a chosen cube": L/(L+1)}
# At integer sides independently count internal and external unordered pairs.
for side in (21, 22):
    internal = 3 * side**2 * (side - 1)
    crossing = 6 * side**2
    for weight, formula in [(0.5, 1 - 1/(2*side)), (1, side/(side+1))]:
        by_counts = (internal + 0.5*weight*crossing)/(internal + weight*crossing)
        assert isclose(formula, by_counts)
print("q, P(27 singles), P(121 singles), P(at most 1 mixed of 122) under iid")
for name, q in qq.items():
    # The last event is a separate scenario counting the second band as real.
    tail = q**122 + 122*(1-q)*q**121
    assert isclose(tail, sum(comb(122, i)*(1-q)**i*q**(122-i) for i in (0, 1)))
    print(name, *(f"{z:.9f}" for z in (q, q**n1, q**n2, tail)))
print("If 0.977 is rounded first:", f"{0.977**n1:.9f}")
print("Critical q at 5% for 121:", f"{0.05**(1/n2):.9f}")
# A 50/50 overall composition need not imply independent labels across a boundary.
# Under uniform starts q = 1 - d/L, where d is P(different | crossing).
print("Critical d at 5% for 121:", f"{L*(1-0.05**(1/n2)):.9f}")
# Conditional on one detectable winner per lesion, both forms somewhere per woman.
sizes = list(map(sum, first.values()))
unconditional = prod(Fraction(2**n-2, 2**n) for n in sizes)
# Coefficient of x^17 in product over women of ((1+x)^n - 1 - x^n).
ways = {0: 1}
for n in sizes:
    new = {}
    for i, v in ways.items():
        for k in range(1, n):
            new[i+k] = new.get(i+k, 0) + v*comb(n, k)
    ways = new
assert sum(ways.values()) == prod(2**n-2 for n in sizes)
conditional = Fraction(ways[17], comb(27, 17))
print("Both labels in each woman, independent fair winners", f"{float(unconditional):.9f}")
print("Conditional on 17 A of 27, exchangeable winners", ways[17], "/", comb(27, 17),
      f"= {float(conditional):.9f}")
# Illustration only. Normal culture p.68, fixed multiplier of A:B odds per generation.
start = Fraction(40, 60)
mult = Fraction(80, 20) / start
b_share = lambda g: 1 / (1 + float(start)*float(mult)**(g/25))
assert mult == 6 and isclose(b_share(25), 0.2)
print("Culture A:B odds multiplier over ~25 generations", mult)
print("Net doublings to 10^11 from one/two", *(f"{log2(10**11/n):.6f}" for n in (1, 2)))
print("At equal activity B shares at 25, 37, 46, 47", *(f"{b_share(g):.7f}" for g in (25, 37, 46, 47)))
print("Generations to B = 5%", f"{25*log(19/float(start))/log(float(mult)):.6f}")
assert b_share(46) > 0.05 > b_share(47)
# Bühler, Fifth Berkeley Symposium vol.4 p.636, theorem 2, equation (4).
# Both types start at one. Equal rates, independent birth-death processes.
# Late time conditional on a fixed minimum total size. a = detection fraction.
# r = common death/birth ratio. This is a separate model from the spatial one.
print("Buhler r, a, P(both detectable), expected in 122, P(0 in 27), P(<=1 in 122)")
for r, a in [(0, .1), (.5, .1), (.95, .05), (.95, .1), (.95, .15)]:
    both = (1-2*a)*(1-r)/(1+r)
    conditional_survival = (1-r)**2 / (1-r**2)
    assert isclose(both, (1-2*a)*conditional_survival)
    zero = (1-both)**27
    tail = (1-both)**122 + 122*both*(1-both)**121
    print(r, a, *(f"{v:.9g}" for v in (both, 122*both, zero, tail)))
assert Fraction(4, 5) * Fraction(1, 39) == Fraction(4, 195)
# Earlier AJHG 17 p.216, Table 3. A-band shares are approximate visual categories.
vol = Fraction(27, 1000)*1000
adjacent = Fraction(40, 100)
observed = Fraction(10, 100)
print("Case 139 volume in mm^3", vol)
print("If tumor has zero A, share of signal from material like adjacent tissue",
      observed / adjacent)
assert vol == 27 and observed/adjacent == Fraction(1, 4)

# Sensitivity of the 122-lesion result to turnover in Buhler's equation (4).
# r is the death/birth RATE ratio, not probability of death in a generation.
# p is P(both types detectable) at fixed a, conditional on observable size.
def both_visible(r, a):
    return (1-2*a)*(1-r)/(1+r)


def at_most_one(p, n=122):
    return (1-p)**(n-1) * (1+(n-1)*p)


def boundary(a):
    # Tail increases with r for fixed a < 1/2. Bracket the crossing.
    low, high = 0.0, 1.0
    for _ in range(60):
        mid = (low+high)/2
        if at_most_one(both_visible(mid, a)) < 0.05:
            low = mid
        else:
            high = mid
    assert at_most_one(both_visible(low, a)) < .05 <= at_most_one(both_visible(high, a))
    return high


print("Rate ratio r, floor a, P(mixed), P(at most 1 mixed in 122), percent")
for a in (.05, .10, .15):
    for r in (.50, .80, .90, .95):
        p = both_visible(r, a)
        prob = at_most_one(p)
        # Cross-check the binomial tail using exact rational arithmetic.
        exact = both_visible(Fraction(str(r)), Fraction(str(a)))
        terms = [(1-exact)**122, 122*exact*(1-exact)**121]
        assert isclose(prob, float(sum(terms)), rel_tol=1e-12)
        print(f"{r:.2f} {a:.2f} {p:.10g} {prob:.10g} {100*prob:.10g}%")
    cut = boundary(a)
    p = both_visible(cut, a)
    assert isclose(at_most_one(p), .05, abs_tol=1e-13)
    print(f"5% lower-tail boundary at a={a:.2f}: r={cut:.12f}, P(mixed)={p:.12f}")
# If the single mixed lesion is real, also show the other tail near r = 1.
print("At r=.9999 and a=.05, P(at least one mixed in 122)",
      f"{1-(1-both_visible(.9999, .05))**122:.9g}")

# Separate deterministic sensitivity illustration. Five founders preserve 40:60.
# f = fraction of potential daughters lost each round across the population.
# f is not r. Log interpolation gives cycles to size, not patient histories.
threshold = 25*log(19/float(start))/log(float(mult))
print("Five initial cells, 2 A and 3 B. f, mean multiplier, cycles to 1e11, B share")
for f in (.10, .20):
    growth = 2*(1-f)
    cycles = log(10**11 / 5) / log(growth)
    assert isclose(5*growth**cycles, 10**11)
    print(f"{f:.2f} {growth:.2f} {cycles:.7f} {b_share(cycles):.8f}")
f_cross = 1-(10**11/5)**(1/threshold)/2
assert isclose(b_share(threshold), .05)
print(f"5% B at 1e11 under this five-cell illustration: f={f_cross:.9f}")
