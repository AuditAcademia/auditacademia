"""Independent check of the convolution-test (CT) counterexamples in r3l1c7-2 (check 6.3) and the LRT example.
Written without reading the report's ct.py. It (1) ports the archived R functions gethist/binit/convolute_b and the
CT/LRT/Fisher lines of mut_class_test (Smg.pm.R, commit b44b6c7d, read as text, not executed) to Python, and
(2) computes exact inclusive tails by enumeration. skip_low_mr_genes is treated as 0 here (the archived default is 1;
see the README for why that does not change these two examples).
Usage: python ct_check.py
"""
import math, itertools
from fractions import Fraction
from scipy import stats


def dbinom(k, n, p):
    return float(stats.binom.pmf(k, n, p))


def gethist(xmax, n, p):
    ps = [dbinom(k, n, p) for k in range(xmax + 1)]
    ps = [v for v in ps if v > 0]
    lastp = 1 - sum(ps)
    if lastp > 0:
        ps.append(lastp)
    return [-math.log(v) for v in ps]


def binit(x, hmax, bin_):
    cap = int(hmax / bin_)
    groups = {}
    for v in x:
        b = int(v / bin_)              # R as.integer truncates toward zero
        if b > hmax / bin_:
            b = cap
        groups[b] = groups.get(b, 0.0) + math.exp(-v)
    return [-math.log(s) for s in groups.values() if s > 0]


def convolute(a, b):
    return [ai + bj for bj in b for ai in a]


def archived_ct(counts, ns, es, xmax=100, hmax=25, bin_=0.001):
    k = len(counts)
    lh0 = [math.log(dbinom(c, n, e)) for c, n, e in zip(counts, ns, es)]
    hist0 = None
    for i in range(k):
        bi = binit(gethist(xmax, ns[i], es[i]), hmax, bin_)
        if i == 0:
            hist0 = bi
        if 0 < i < k - 1:
            hist0 = binit(convolute(hist0, bi), hmax, bin_)
        if i == k - 1:
            hist0 = convolute(hist0, bi)
    bx = -sum(lh0)
    return sum(math.exp(-h) for h in hist0 if h >= bx)


def exact_inclusive(counts, n, e, rel=1e-12):
    probs = [dbinom(c, n, e) for c in range(n + 1)]
    obs = math.prod(probs[c] for c in counts)
    tail = 0.0
    for v in itertools.product(range(n + 1), repeat=len(counts)):
        pv = math.prod(probs[c] for c in v)
        if pv <= obs * (1 + rel):
            tail += pv
    return tail


p = 0.3333
print('Example 1: seven Binomial(2, .3333) categories')
print('  P(0)=%.8f P(1)=%.8f -log: %.6f %.6f -> bins %d %d' % (dbinom(0, 2, p), dbinom(1, 2, p), -math.log(dbinom(0, 2, p)),
      -math.log(dbinom(1, 2, p)), int(-math.log(dbinom(0, 2, p)) / .001), int(-math.log(dbinom(1, 2, p)) / .001)))
group_prob = 0.0
for ones in (5, 6, 7):
    vec = [1] * ones + [0] * (7 - ones)
    a = archived_ct(vec, [2] * 7, [p] * 7)
    ex = exact_inclusive(vec, 2, p)
    nvec = math.comb(7, ones)
    gp = nvec * dbinom(1, 2, p) ** ones * dbinom(0, 2, p) ** (7 - ones)
    group_prob += gp
    print('  %d ones: vectors %d, group probability %.6f, archived CT p %.6f, exact inclusive p %.6f' % (ones, nvec, gp, a, ex))
print('  combined probability of the 29 outcomes %.5f' % group_prob)
# exact rational check for 7 ones
q = Fraction(3333, 10000)
P = [(1 - q) ** 2, 2 * q * (1 - q), q * q]
obs = P[1] ** 7
tail = sum(math.prod(P[c] for c in v) for v in itertools.product(range(3), repeat=7) if math.prod(P[c] for c in v) <= obs)
print('  exact rational tail for 7 ones: %.6f' % float(tail))
print('  expected count under null: %.4f' % (7 * 2 * p))

print('\nExample 2: seven categories, n = 1e6, rate .9999e-6, one observation each')
n, e = 10 ** 6, 0.9999e-6
a_ = dbinom(0, n, e); b_ = dbinom(1, n, e)
print('  archived CT p %.6f' % archived_ct([1] * 7, [n] * 7, [e] * 7))
print('  a=%.8f b=%.8f exact 1-(a+b)^7+b^7 = %.6f' % (a_, b_, 1 - (a_ + b_) ** 7 + b_ ** 7))

print('\nLRT deficit example: seven categories, n = 1e6, expected 5 (rate 5e-6), observed 1 each')
e = 5e-6
lh0 = 7 * math.log(dbinom(1, n, e)); lh1 = 7 * math.log(dbinom(1, n, 1 / n))
qlr = 2 * (lh1 - lh0)
print('  statistic %.3f, p by chi-square(7) %.3g' % (qlr, stats.chi2.sf(qlr, 7)))
print('  archived default skip_low_mr_genes=1: gene MR 7/7e6=1e-6 < BMR 5e-6 -> p set to 1 if indel/truncation MRs '
      'do not exceed their BMRs')
