"""Redo the printed statistics of PMID 25923740. Python 3 standard library only.

Inputs are typed from Table 1, Participants and Results, Behavioral data.
Cell order: Rn, Un = related, unrelated at normal wakefulness; Rt, Ut = under suggestion.
"""
from itertools import product
from math import exp, lgamma, log, sqrt

N = {"HS": 14, "LS": 10}
RT = {"HS": [(650, 27), (720, 29), (722, 61), (794, 62)],
      "LS": [(641, 33), (720, 40), (700, 46), (778, 52)]}
ER = {"HS": [(0.5, 0.3), (4.3, 1.1), (1.7, 0.6), (6.2, 1.4)],
      "LS": [(0.7, 0.4), (4.7, 1.7), (1.3, 0.7), (8.3, 1.4)]}
DF = 22
C = sqrt(1 / 14 + 1 / 10)   # SE factor for a difference between the two group means
H = C / 2                   # SE factor for the unweighted mean of the two group means


def betai(a, b, x):
    """Regularised incomplete beta function, continued fraction (Lentz)."""
    if x <= 0 or x >= 1:
        return float(x >= 1)
    if x > (a + 1) / (a + b + 2):
        return 1 - betai(b, a, 1 - x)
    c, d = 1.0, 1 / (1 - (a + b) * x / (a + 1))
    h = d
    for m in range(1, 500):
        for n in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)),
                  -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1 / (1 + n * d)
            c = 1 + n / c
            h *= c * d
        if abs(c * d - 1) < 1e-13:
            break
    return h * exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log(1 - x)) / a


def p_f(f, d1=1, d2=DF):
    return betai(d2 / 2, d1 / 2, d2 / (d2 + d1 * f))


# Controls: textbook 5% critical values.
assert abs(p_f(4.3009) - 0.05) < 1e-4      # F(1,22)
assert abs(p_f(2.0739 ** 2) - 0.05) < 1e-4 # t(22)
assert abs(p_f(3.4928, 2, 20) - 0.05) < 1e-4


def pooled(hs, ls):
    """Pooled within-group SD. It is a norm, so the triangle inequality holds for it."""
    return sqrt((13 * hs ** 2 + 9 * ls ** 2) / DF)


print("1. Printed p-values, two-sided")
for label, f, printed in [
        ("age, t = 1.91", 1.91 ** 2, "0.069"), ("handedness, t = 1.55", 1.55 ** 2, "0.135"),
        ("RT relatedness, F = 4.54", 4.54, "0.045"), ("RT treatment, F = 74.38", 74.38, "<0.001"),
        ("RT suggestibility, F = 0.04", 0.04, "0.843"), ("RT interactions, F = 0.06", 0.06, ">0.812 for all F < 0.06"),
        ("errors relatedness, F = 40.88", 40.88, "<0.001"), ("errors treatment, F = 6.07", 6.07, "0.022"),
        ("errors other, F = 1.96", 1.96, ">0.175 for all F < 1.96")]:
    print(f"   {label:32s} p = {p_f(f):.2g}   printed {printed}")

print("\n2. Table 1: priming = unrelated minus related, and accuracy in the text")
for name, t in (("RT", RT), ("errors", ER)):
    for g, r in t.items():
        print(f"   {name:6s} {g}: {r[1][0] - r[0][0]:.1f} and {r[3][0] - r[2][0]:.1f}")
tot = 0
for i, printed in enumerate((29.8, 28.7, 29.5, 27.9)):
    e = (14 * ER["HS"][i][0] + 10 * ER["LS"][i][0]) / 24
    tot += e / 4
    print(f"   condition {i + 1}: {e:.2f}% errors of 30 trials gives {30 * (1 - e / 100):.2f} correct, printed {printed}")
print(f"   overall {tot:.2f}%, printed 3.4%")


def effects(t):
    """Group means of: participant mean, treatment effect, priming effect."""
    out = {}
    for g, r in t.items():
        a, b, c, d = (x[0] for x in r)
        out[g] = ((a + b + c + d) / 4, (c + d - a - b) / 2, (b + d - a - c) / 2)
    return out


print("\n3. Spread between participants that each F implies (effect / (sqrt(F) * 0.207))")
for name, t, ft, fr in (("RT as printed", RT, 74.38, 4.54), ("RT exchanged", RT, 4.54, 74.38), ("errors as printed", ER, 6.07, 40.88)):
    e = effects(t)
    tr, pr = ((e["HS"][k] + e["LS"][k]) / 2 for k in (1, 2))
    print(f"   {name:18s} suggestion effect {tr:.2f}, SD {tr / sqrt(ft) / H:.1f};  priming effect {pr:.2f}, SD {pr / sqrt(fr) / H:.1f}")

print("\n4. Do the three printed RT main effects fit the standard errors in Table 1?")
print("   B = a participant's mean RT at normal wakefulness, A = under suggestion,")
print("   M = (A + B) / 2, D = A - B. So B = M - D/2, and SD(B) is at least SD(M) - SD(D)/2.")
e = effects(RT)
sd = {g: [x[1] * sqrt(N[g]) for x in r] for g, r in RT.items()}
gap = e["HS"][0] - e["LS"][0]
tr = (e["HS"][1] + e["LS"][1]) / 2
# The printed p = 0.843 pins F for suggestibility more tightly than the printed 0.04.
lo, hi = 0.035, 0.045
fs = [lo + (hi - lo) * i / 20000 for i in range(20001)]
fs = [f for f in fs if 0.8425 <= p_f(f) <= 0.8435]
fm = (fs[0] + fs[-1]) / 2
print(f"   F for suggestibility with p = 0.843: {fs[0]:.4f} to {fs[-1]:.4f}")
bmax = pooled((sd["HS"][0] + sd["HS"][1]) / 2, (sd["LS"][0] + sd["LS"][1]) / 2)
amax = pooled((sd["HS"][2] + sd["HS"][3]) / 2, (sd["LS"][2] + sd["LS"][3]) / 2)
m = gap / sqrt(fm) / C
for name, ft in (("as printed, F = 74.38", 74.38), ("exchanged, F = 4.54", 4.54)):
    d = tr / sqrt(ft) / H
    need = m - d / 2
    print(f"   {name}: SD(M) {m:.1f}, SD(D) {d:.1f}; SD(B) must be at least {need:.1f}; Table 1 allows at most {bmax:.1f} -> {'possible' if need <= bmax else 'IMPOSSIBLE'}")

print("   Worst case for rounding (every mean and SE off by 0.5 in the most helpful direction):")
m_lo = (gap - 1) / sqrt(fs[-1]) / C
d_hi = (tr + 1) / sqrt(74.375) / H
b_hi = pooled((27.5 + 29.5) / 2 * sqrt(14), (33.5 + 40.5) / 2 * sqrt(10))
print(f"   SD(M) {m_lo:.1f}, SD(D) {d_hi:.1f}: needs SD(B) >= {m_lo - d_hi / 2:.1f}, allowed {b_hi:.1f}")

print("\n5. The same test without using the suggestibility F")
d = tr / sqrt(74.38) / H
a_cap = bmax + d
v1, v2 = pooled(sd["HS"][2], sd["LS"][2]), pooled(sd["HS"][3], sd["LS"][3])
rho = (4 * a_cap ** 2 - v1 ** 2 - v2 ** 2) / (2 * v1 * v2)
print(f"   As printed, SD(A) is at most {bmax:.1f} + {d:.1f} = {a_cap:.1f}. With cell SDs {v1:.0f} and {v2:.0f}")
print(f"   the correlation of related and unrelated RT under suggestion is at most {rho:.2f}.")
best = -1
for dm, d1, d2 in product((1,), (-.5, .5), (-.5, .5)):
    u1, u2 = pooled((61 + d1) * sqrt(14), (46 + d1) * sqrt(10)), pooled((62 + d2) * sqrt(14), (52 + d2) * sqrt(10))
    best = max(best, (4 * (b_hi + d_hi) ** 2 - u1 ** 2 - u2 ** 2) / (2 * u1 * u2))
print(f"   Most favourable rounding: at most {best:.2f}.")

print("\n6. Spreads with the two F values exchanged (this test alone does not rule the exchange out)")
d = tr / sqrt(4.54) / H
ss = 2 * m ** 2 + d ** 2 / 2            # SD(A)^2 + SD(B)^2
for b in (100, 105, bmax):
    a = sqrt(ss - b ** 2)
    print(f"   SD(B) {b:.0f} gives SD(A) {a:.0f} (Table 1 allows up to {amax:.0f}), correlation of A and B {(m ** 2 - d ** 2 / 4) / (a * b):.2f}, "
          f"related with unrelated under suggestion {(4 * a ** 2 - v1 ** 2 - v2 ** 2) / (2 * v1 * v2):.2f}")

print("\n7. Does either assignment fit the printed interaction, suggestibility x relatedness, F < 0.06?")
print("   Both tests share one error term, so F_interaction = F_priming x ((HS - LS) / (HS + LS))^2.")
ph, pl = e["HS"][2], e["LS"][2]
ratio = ((ph - pl) / (ph + pl)) ** 2
# Each cell may be off by 0.5, so each group's mean priming may be off by 1. Move the groups together.
ratio_min = ((ph + 1 - (pl - 1)) / (ph + pl)) ** 2
# The same with groups weighted by size instead of equally.
wmean = lambda h, l: (14 * h + 10 * l) / 24
wratio = lambda h, l: ((h - l) / C) ** 2 / (24 * wmean(h, l) ** 2)
print(f"   mean priming HS {ph:.1f}, LS {pl:.1f}; ratio {ratio:.6f}, smallest with rounding {ratio_min:.6f}")
for name, f, f_min in (("as printed, F = 4.54", 4.54, 4.535), ("exchanged, F = 74.38", 74.38, 74.375)):
    low = f_min * ratio_min
    print(f"   {name}: interaction F {f * ratio:.4f}, smallest with rounding {low:.4f} -> {'fits' if low < 0.06 else 'DOES NOT FIT'}")
    print(f"      groups weighted by size: {f * wratio(ph, pl):.4f}, smallest with rounding {f_min * wratio(ph + 1, pl - 1):.4f}")
print(f"   F for priming can be at most {0.06 / ratio:.1f}, or {0.06 / ratio_min:.1f} with rounding.")
th, tl = e["HS"][1], e["LS"][1]
print(f"   Suggestibility x treatment would be {74.38 * ((th - tl) / (th + tl)) ** 2:.2f} as printed and {4.54 * ((th - tl) / (th + tl)) ** 2:.3f} exchanged.")
print("   The paper gives no value or bound for that interaction, so it decides nothing.")

print("\n8. Smaller checks")
print(f"   350 volumes x 2.2 s = {350 * 2.2:.0f} s, printed 774 s")
print(f"   mean age from groups {(14 * 21.7 + 10 * 23.0) / 24:.2f} (up to {(14 * 21.75 + 10 * 23.05) / 24:.2f} with rounding), printed 22.3")
