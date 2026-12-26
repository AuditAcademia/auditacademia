#!/usr/bin/env python3
"""Redo every test statistic printed in Doyen et al. 2012 (PMC3261136) that can be redone.

Standard library only. All inputs are typed from the text of the Results sections.
Run: python3 -I recompute_stats.py > recompute_stats-output.txt
"""
import math
from math import comb


# ---------- distributions (regularised incomplete beta, continued fraction) ----------
def _cf(a, b, x):
    tiny = 1e-300
    c, d = 1.0, 1.0 - (a + b) * x / (a + 1)
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 1000):
        for aa in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)),
                   -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1 + aa * d
            d = 1 / (d if abs(d) > tiny else tiny)
            c = 1 + aa / c
            c = c if abs(c) > tiny else tiny
            h *= d * c
        if abs(d * c - 1) < 1e-15:
            break
    return h


def betai(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    return bt * _cf(a, b, x) / a if x < (a + 1) / (a + b + 2) else 1 - bt * _cf(b, a, 1 - x) / b


def pF(f, d1, d2):
    return betai(d2 / 2, d1 / 2, d2 / (d2 + d1 * f))


def pchi1(x):
    return math.erfc(math.sqrt(x / 2))


def tcrit(df, alpha=0.05):
    lo, hi = 0.0, 50.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if pF(mid * mid, 1, df) > alpha else (lo, mid)
    return lo


# self-test against textbook critical values: each should give 0.05
assert abs(pF(4.25968, 1, 24) - 0.05) < 1e-5 and abs(pF(2.80684, 3, 46) - 0.05) < 1e-5
assert abs(pchi1(3.841459) - 0.05) < 1e-6 and abs(tcrit(24) - 2.063899) < 1e-5


def half(s):
    """half a unit in the last printed place"""
    return 0.5 * 10 ** -(len(s.split(".")[1]) if "." in s else 0)


def fits(printed, lo, hi):
    """does the interval [lo, hi] reach the rounding interval of the printed value?"""
    v, h = float(printed), half(printed)
    return hi >= v - h - 1e-12 and lo <= v + h + 1e-12


# ---------- 1. p and eta squared from each printed F ----------
F = [  # label, F, d1, d2 as printed (F(49, 1) is read as 1, 49), printed p, printed eta2
    ("E2 subjective, Slow arm", "12.32", 1, 24, "=.002", ".339"),
    ("E2 subjective, interaction", "18.82", 3, 46, "<.001", ".295"),
    ("E2 subjective, Fast arm", "7.55", 1, 24, "=.012", ".274"),
    ("E2 objective, Slow arm", "7.07", 1, 24, "=.014", ".228"),
    ("E2 objective, Fast arm", ".231", 1, 24, "=.636", ".011"),
    ("E2 objective, expectation", "30.44", 1, 49, "<.001", ".404"),
    ("E2 error, Fast arm", "5.819", 1, 24, "=.023", ".183"),
    ("E2 error, Slow arm", "3.297", 1, 24, "=.08", ".113"),
    ("E2 error, one cell v. rest", "9.094", 1, 49, "=.004", ".144"),
    ("E2 awareness, Slow arm", "12.43", 1, 24, "=.042", ".143"),
    ("E2 awareness, Fast arm", ".56", 1, 24, "=.38", ".015"),
]
print("1. p-VALUE AND ETA SQUARED FROM EACH PRINTED F, WITH THE PRINTED DEGREES OF FREEDOM")
print("   eta2 = d1*F/(d1*F + d2). In a two-group one-way test plain and partial eta squared are equal.")
print(f"   {'test':<28}{'F(d1,d2)':<17}{'p printed':<11}{'p redone':<10}{'p?':<9}{'eta2 pr.':<10}{'eta2 redone':<13}{'eta2?':<9}error df that give the printed eta2")
for lab, f, d1, d2, p, e in F:
    fv, h = float(f), half(f)
    phi, plo = pF(fv - h, d1, d2), pF(fv + h, d1, d2)
    ok = plo < float(p[1:]) if p[0] == "<" else fits(p[1:], plo, phi)
    k = 1 if d1 == 3 else d1      # a 2x2 interaction has 1 df; see section 2
    eta = lambda x, d: k * x / (k * x + d)
    eok = fits(e, eta(fv - h, d2), eta(fv + h, d2))
    dfs = [d for d in range(5, 120) if fits(e, eta(fv - h, d), eta(fv + h, d))]
    pp = pF(fv, d1, d2)
    fit = f"{dfs[0]}-{dfs[-1]}" if dfs else f"no whole number (exact {k * fv * (1 / float(e) - 1):.1f})"
    print(f"   {lab:<28}{f'{f}({d1},{d2})':<17}{p:<11}{pp:<10.2g}{'follows' if ok else 'NO':<9}{e:<10}{eta(fv, d2):<13.4f}{'follows' if eok else 'NO':<9}{fit}")
print("   Interaction p with (1,46) df:", f"{pF(18.82, 1, 46):.1e}", "| with (3,46):", f"{pF(18.82, 3, 46):.2e}")

print("\n   Attempts to make the p-values that do not follow go away (other error df, 15 to 60):")
for lab, f, p in (("E2 awareness, Slow arm", 12.43, ".042"), ("E2 awareness, Fast arm", .56, ".38"), ("E2 objective, Fast arm", .231, ".636"),
                  ("E2 subjective, Fast arm", 7.55, ".012"), ("E2 error, Fast arm", 5.819, ".023")):
    g = [d for d in range(15, 61) if fits(p, pF(f + 5e-3 if f > 1 else f, 1, d), pF(f, 1, d))]
    print(f"   {lab}: F={f}, printed p={p}: error df that work: {g or 'none'}; half the two-sided p at df 24 = {pF(f, 1, 24) / 2:.4f}")
print(f"   E2 awareness, Slow arm: F needed for p=.042 at (1,24) = {tcrit(24, .042) ** 2:.2f}; F needed for eta2=.143 = {24 * .143 / .857:.2f}; swapped df F(24,1): p = {pF(12.43, 24, 1):.3f}")
print(f"   E2 awareness, Fast arm: F needed for p=.38 at (1,24) = {tcrit(24, .38) ** 2:.2f}; F needed for eta2=.015 = {24 * .015 / .985:.2f}; swapped df F(24,1): p = {pF(.56, 24, 1):.3f}")

# ---------- 2. F rebuilt from printed means and SDs ----------
C = {  # (Prime mean, SD), (No-Prime mean, SD), printed F
    "subjective Slow": (("7.25", ".33"), ("6.73", ".32"), 12.32),
    "subjective Fast": (("5.8", ".73"), ("6.43", ".4"), 7.55),
    "objective Slow": (("6.95", ".36"), ("6.52", ".31"), 7.07),
    "objective Fast": (("6.07", ".57"), ("6.01", ".39"), .231),
    "error Slow": (("0.3", ".17"), ("0.49", ".32"), 3.297),
    "error Fast": (("0.73", ".38"), ("0.41", ".24"), 5.819),
    "awareness Slow": (("-7.3", "1.35"), ("2.01", ".87"), 12.43),
    "awareness Fast": (("2.23", ".93"), ("3.12", "1.05"), .56),
}


def Frange(a, b, n1, n2):
    """lowest, central and highest one-way F that the rounded means and SDs allow"""
    m1, s1, m2, s2 = (float(x) for x in (*a, *b))
    hm, h1, h2 = half(a[0]) + half(b[0]), half(a[1]), half(b[1])

    def f(d, x, y):
        return d * d * (n1 * n2 / (n1 + n2)) / (((n1 - 1) * x * x + (n2 - 1) * y * y) / (n1 + n2 - 2))
    d = abs(m1 - m2)
    return f(max(0, d - hm), s1 + h1, s2 + h2), f(d, s1, s2), f(d + hm, s1 - h1, s2 - h2)


print("\n2. EXPERIMENT 2: ONE-WAY F REBUILT FROM THE PRINTED MEANS AND SDs (25 per arm; group sizes are not printed)")
print(f"   {'comparison':<18}{'printed F':<11}{'F, 13 v. 12':<13}{'range from rounding':<22}Prime:No-Prime splits of 20 to 30 that allow the printed F")
for lab, (a, b, pr) in C.items():
    lo, mid, hi = Frange(a, b, 13, 12)
    sp = [(i, n - i) for n in range(20, 31) for i in range(3, n - 2) if Frange(a, b, i, n - i)[0] <= pr <= Frange(a, b, i, n - i)[2]]
    print(f"   {lab:<18}{pr:<11}{mid:<13.2f}{f'{lo:.2f} to {hi:.2f}':<22}{len(sp)} splits{': ' + ' '.join(f'{i}:{j}' for i, j in sp if i + j == 25) if sp else ''}")
print("   (listed splits are those of exactly 25). Awareness rows read as standard errors instead of SDs:")
for lab in ("awareness Slow", "awareness Fast"):
    a, b, pr = C[lab]
    print(f"   {lab}: F = {(float(a[0]) - float(b[0])) ** 2 / (float(a[1]) ** 2 + float(b[1]) ** 2):.2f}, printed {pr}")

print("\n   Prime share of the Slow arm implied by its pooled mean 6.75 (cells 6.95 and 6.52):")
sh = [(m - y) / (x - y) for m in (6.745, 6.755) for x in (6.945, 6.955) for y in (6.515, 6.525)]
print(f"   {min(sh):.3f} to {max(sh):.3f}, so of 25: {[i for i in range(26) if min(sh) <= i / 25 <= max(sh)]} primed")

print("\n   Main effect of expectation, objective timing, from 6.75 (.43) and 6.04 (.47), 25 v. 25:")
print("   F low, central, high = %.2f, %.2f, %.2f; printed 30.44" % Frange(("6.75", ".43"), ("6.04", ".47"), 25, 25))


def inter(s, f, n=12.5):
    """2x2 interaction, equal cells"""
    q = []
    for sg in (-1, 0, 1):
        ds = float(s[0][0]) - float(s[1][0])
        df_ = float(f[0][0]) - float(f[1][0])
        d = abs(ds - df_) + sg * sum(half(x[0]) for x in (*s[:2], *f[:2]))
        mse = sum((float(x[1]) - sg * half(x[1])) ** 2 for x in (*s[:2], *f[:2])) / 4
        q.append(d * d / (mse * 4 / n))
    return q


for name in ("subjective", "objective"):
    lo, mid, hi = inter(C[name + " Slow"], C[name + " Fast"])
    s, f = C[name + " Slow"], C[name + " Fast"]
    d = (float(s[0][0]) - float(s[1][0])) - (float(f[0][0]) - float(f[1][0]))
    se = abs(d) / math.sqrt(mid)
    print(f"   Prime x expectation interaction, {name}: difference of differences {d:.2f} s, 95% CI {d - tcrit(46) * se:.2f} to {d + tcrit(46) * se:.2f}; "
          f"F(1,46) = {mid:.2f} ({lo:.2f} to {hi:.2f}), p = {pF(mid, 1, 46):.4f} ({pF(hi, 1, 46):.4f} to {pF(lo, 1, 46):.4f}); printed: {'F(3,46) = 18.82' if name == 'subjective' else 'none'}")
# second route for the objective interaction: effect sizes and standard errors implied by the printed F tests themselves
ds, dfa = .43, .06
v = ds ** 2 / 7.07 + dfa ** 2 / .231
print(f"   Objective interaction by the second route (SE of each arm's difference = difference/sqrt(printed F)): z2 = {(ds - dfa) ** 2 / v:.2f}, p at (1,46) = {pF((ds - dfa) ** 2 / v, 1, 46):.3f}")
lo = min(pF((.37 + e) ** 2 / ((ds + g) ** 2 / 7.07 + (dfa + g2) ** 2 / .231), 1, 46) for g in (-.01, 0, .01) for g2 in (-.01, 0, .01) for e in (g - g2,))
hi = max(pF((.37 + e) ** 2 / ((ds + g) ** 2 / 7.07 + (dfa + g2) ** 2 / .231), 1, 46) for g in (-.01, 0, .01) for g2 in (-.01, 0, .01) for e in (g - g2,))
print(f"   ... range from rounding of the means: p = {lo:.3f} to {hi:.3f}")

print("\n3. EXPERIMENTERS AS THE UNIT (10 experimenters, 5 per expectation arm, 5 participants each)")
print("   Upper bound: all residual variation is between experimenters. F falls to 30.44 * 8/48 = %.2f on (1,8) df, p = %.3f" % (30.44 * 8 / 48, pF(30.44 * 8 / 48, 1, 8)))
for r in (.05, .1, .2, .3, .5):
    fr = 30.44 / (1 + 4 * r)
    print(f"   intraclass correlation {r}: approximate F(1,8) = {fr:.2f}, p = {pF(fr, 1, 8):.4f}")

print("\n4. EXPERIMENT 1")
d, se = 6.27 - 6.39, math.sqrt((2.15 ** 2 + 1.11 ** 2) / 60)
wdf = (2.15 ** 2 + 1.11 ** 2) ** 2 / ((2.15 ** 4 + 1.11 ** 4) / 59)
print(f"   Prime minus No-Prime = {d:.2f} s, SE {se:.3f}; unadjusted 95% CI (Welch, {wdf:.0f} df) {d - tcrit(wdf) * se:.2f} to {d + tcrit(wdf) * se:.2f} s; F = {(d / se) ** 2:.2f}; variance ratio {(2.15 / 1.11) ** 2:.2f}, F(59,59) two-sided p = {2 * pF((2.15 / 1.11) ** 2, 59, 59):.1e}")
print(f"   The Slow-arm effect of Experiment 2 is {6.95 - 6.52:.2f} s (objective) and {7.25 - 6.73:.2f} s (stopwatch).")
print(f"   eta2 = .01 (.005 to .015) means F = {.005 * 117 / .995:.2f} to {.015 * 117 / .985:.2f} at 117 df: agrees with F < 1")
print(f"   Four participants of 60 = {400 / 60:.3f}% (printed 6.66, cut off not rounded); 96% of 120: {[i for i in range(121) if round(100 * i / 120) == 96]}")
print(f"   d = 0.022 with means 1.7 and 2.68: implied SD = {.98 / .0225:.1f} to {.98 / .0215:.1f}; t = {.022 * math.sqrt(30):.2f}: agrees with t < 1")
print(f"   Prime n for which some whole number of people rounds to 95% (Experiment 2, n up to 36): {[n for n in range(5, 37) if any(round(100 * k / n) == 95 for k in range(n + 1))]}; cut off instead of rounded: {[n for n in range(5, 37) if any(int(100 * k / n) == 95 for k in range(n + 1))]}")


def tab(a, n1, b, n2):
    c, e, N = n1 - a, n2 - b, n1 + n2
    den = n1 * n2 * (a + b) * (c + e)
    if not den:
        return None
    x = N * (a * e - b * c) ** 2 / den
    y = N * max(0, abs(a * e - b * c) - N / 2) ** 2 / den
    pr = lambda i: comb(n1, i) * comb(n2, a + b - i) / comb(N, a + b)
    p0 = pr(a)
    fi = sum(pr(i) for i in range(max(0, a + b - n2), min(n1, a + b) + 1) if pr(i) <= p0 * (1 + 1e-9))
    return x, y, fi


print("\n5. FORCED-CHOICE CHI-SQUARED TESTS")
for lab, x, p, n1s in (("Experiment 1", "5.43", ".023", [(i, 120 - i) for i in range(55, 66)]), ("Experiment 2", "5.62", ".019", [(i, 50 - i) for i in range(10, 41)])):
    v = float(x)
    print(f"   {lab}: chi2(1) = {x}: p = {pchi1(v + .005):.4f} to {pchi1(v - .005):.4f}, printed {p}; one-tailed {pchi1(v) / 2:.4f}")
    hits = []
    for n1, n2 in n1s:
        for a in range(n1 + 1):
            for b in range(n2 + 1):
                r = tab(a, n1, b, n2)
                if r and a / n1 > b / n2:
                    for w, q in (("Pearson", r[0]), ("Yates", r[1])):
                        if abs(q - v) < .005:
                            hits.append((abs(r[2] - float(p)), f"{a}/{n1} Prime v. {b}/{n2} No-Prime, {w}, Fisher exact p = {r[2]:.4f}"))
    hits.sort()
    print(f"      2x2 tables (old person chosen or not) that give {x}: {len(hits)}")
    for h in hits[:4]:
        print("       ", h[1])
    gof = [(k, n) for n in {q for t in n1s for q in t} for k in range(n + 1) if abs((k - n / 4) ** 2 / (n * 3 / 16) - v) < .005]
    print(f"      one group against 25% chance: {gof or 'none gives it'}")

print("\n6. ABSOLUTE ERROR AGAINST THE TWO TIMINGS (mean |difference| cannot be below |difference of means|)")
for lab, s, o, e in (("Slow Prime", 7.25, 6.95, .30), ("Slow No-Prime", 6.73, 6.52, .49), ("Fast Prime", 5.8, 6.07, .73), ("Fast No-Prime", 6.43, 6.01, .41)):
    print(f"   {lab}: stopwatch - sensor = {s - o:+.2f}; printed mean absolute error {e:.2f}; possible within rounding: {e + .005 >= abs(s - o) - (.055 if s == 5.8 else .01)}")
print("   Exchanging the two Fast values (Prime .41, No-Prime .73) is possible too: .41 >= .27 and .73 >= .42")

print("\n7. EFFECT SIZES AND SPREAD")
for lab, f, n in (("Prime effect, Slow arm, sensors", 7.07, 25), ("Prime effect, Slow arm, stopwatch", 12.32, 25), ("Expectation, sensors", 30.44, 50)):
    print(f"   {lab}: d from the printed F and {n} people in equal groups = {2 * math.sqrt(f / n):.2f}")
sdp = math.sqrt((.36 ** 2 + .31 ** 2) / 2)
print(f"   Prime effect, Slow arm, sensors: d from the printed means and SDs = {.43 / sdp:.2f}")
print("   Sensor SDs: Experiment 1 2.15 and 1.11 s; Experiment 2 .36, .31, .57 and .39 s")
print(f"   If the Experiment 2 values were standard errors, the Slow-arm sensor F would be {.43 ** 2 / (.36 ** 2 + .31 ** 2):.2f}, not 7.07, so they behave as SDs")

print("\n8. EXPERIMENT 1 AGAINST THE SLOW ARM OF EXPERIMENT 2 (sensors, unadjusted)")
se = math.sqrt((2.15 ** 2 + 1.11 ** 2) / 60)
se2 = .43 / math.sqrt(7.07)
d = 6.27 - 6.39
dd, sed = .43 - d, math.sqrt(se ** 2 + se2 ** 2)
print(f"   {.43 - d:.2f} s apart, SE {sed:.2f}, 95% CI {dd - 1.96 * sed:.2f} to {dd + 1.96 * sed:.2f} s, z = {dd / sed:.2f}, p = {math.erfc(dd / sed / math.sqrt(2)):.2f}")

print("\n9. TESTS COUNTED: Experiment 1: 3 (walking time, forced choice, slider). Experiment 2: 9 timing, 1 forced choice, 2 slider = 12. Total 15, plus intraclass correlations.")
print(f"   Bonferroni for 15 tests: subjective interaction {15 * pF(18.82, 1, 46):.4f}; expectation on sensors {15 * pF(30.44, 1, 48):.5f}; Slow-arm prime effect on sensors {min(1, 15 * pF(7.07, 1, 24)):.2f}")
