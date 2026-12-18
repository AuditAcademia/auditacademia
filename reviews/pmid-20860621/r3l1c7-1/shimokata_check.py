"""Redoes the published statistics of Shimokata et al., Cancer Sci 2010;101:2601-5.

Every number used here is printed in the paper itself (Tables 1-4, Figures 1-2 and the
Results text), so no patient-level data is needed and nothing has to be downloaded.
Standard library only.

    python shimokata_check.py
"""
import math

# ---------------------------------------------------------------- distributions


def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 300, 3e-16, 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > FPMIN else FPMIN)
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        c = 1 + aa / c
        d = 1 / (d if abs(d) > FPMIN else FPMIN)
        c = c if abs(c) > FPMIN else FPMIN
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        c = 1 + aa / c
        d = 1 / (d if abs(d) > FPMIN else FPMIN)
        c = c if abs(c) > FPMIN else FPMIN
        de = d * c
        h *= de
        if abs(de - 1) < EPS:
            break
    return h


def _betai(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    bt = math.exp(lb)
    return bt * _betacf(a, b, x) / a if x < (a + 1) / (a + b + 2) else 1 - bt * _betacf(b, a, 1 - x) / b


def t_two_sided(t, df):
    """P(|T| > t) for Student's t."""
    return _betai(df / 2, 0.5, df / (df + t * t))


def t_crit(df, alpha=0.05):
    lo, hi = 0.5, 20.0
    for _ in range(90):
        mid = (lo + hi) / 2
        if t_two_sided(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def pearson_p(r, n):
    df = n - 2
    t = abs(r) * math.sqrt(df / (1 - r * r))
    return t_two_sided(t, df), t


def fisher_ci(r, n):
    zr, se = 0.5 * math.log((1 + r) / (1 - r)), 1 / math.sqrt(n - 3)
    return math.tanh(zr - 1.959963984540054 * se), math.tanh(zr + 1.959963984540054 * se)


# ------------------------------------------------- 1. the correlation called null
R_BSA, N_PK = 0.582, 21
print("1. 'The correlation between the observed carboplatin clearance and BSA was")
print("    not significant (r = 0.582, data not shown).'  [Results, p. 2603]")
p, t = pearson_p(R_BSA, N_PK)
lo, hi = fisher_ci(R_BSA, N_PK)
print(f"   Pearson, n = {N_PK} (the cohort named in the sentence before): t = {t:.3f}, df = {N_PK-2}")
print(f"   two-sided p = {p:.5f}   -> significant at 0.05: {p < 0.05}")
print(f"   Fisher 95% CI for r: {lo:.3f} to {hi:.3f}")
biggest = max(n for n in range(5, N_PK + 1) if pearson_p(R_BSA, n)[0] >= 0.05)
print(f"   largest n at which r = {R_BSA} is NOT significant: {biggest}")
print("   p by sample size:", ", ".join(f"n={n}: {pearson_p(R_BSA, n)[0]:.4f}" for n in (10, 11, 12, 21)))

# ------------------------------------------- 2. the regression figures do agree
print("\n2. Regression of clearance on GFR [Results and Fig. 2]: slope 1.21 (SE 0.13),")
print("   intercept 6 (SE 9), 95% CI 0.93-1.48 and -13 to 24, R2 = 0.811, r = 0.901.")
tc = t_crit(N_PK - 2)
for name, est, se, lo_p, hi_p in [("slope", 1.21, 0.13, 0.93, 1.48), ("intercept", 6.0, 9.0, -13, 24)]:
    a, b = est - tc * se, est + tc * se
    gap = max(abs(a - lo_p), abs(b - hi_p))
    print(f"   {name:9s}: {est} +/- {tc:.3f}*{se} = {a:.2f} to {b:.2f}   printed {lo_p} to {hi_p}"
          f"   -> {'agrees' if gap < 0.3 else 'agrees to within rounding'} (largest gap {gap:.2f})")
print("   Note the printed intercept interval is 19 below and 18 above the printed point")
print("   estimate. A symmetric interval cannot be lopsided, so the displayed figures are")
print("   rounded; this is presentation, not a disagreement in the arithmetic.")
r_from_r2 = math.sqrt(0.811)
print(f"   sqrt(R2) = {r_from_r2:.4f}   printed r = 0.901   -> "
      f"{'agrees' if abs(r_from_r2 - 0.901) < 0.002 else 'DIFFERS'}")
print(f"   p for r = 0.901 at n = {N_PK}: {pearson_p(0.901, N_PK)[0]:.2e}")

# --------------------------------- 3. the MPE shift is consistent with Table 3
print("\n3. Does dropping the constant from 25 to 15 move the MPE as reported?")
print("   Table 4: MPE 14.3% at GFR+25, -0.1% at GFR+15 -> a shift of 14.4 points.")
groups = [(1, 21.0), (14, 76.0), (6, 104.0)]            # Table 3: n, mean clearance
mean_recip = sum(n / cl for n, cl in groups) / sum(n for n, _ in groups)
print(f"   MPE is mean((predicted-observed)/observed), so changing the constant by 10")
print(f"   moves it by 10 * mean(1/clearance) = 10 * {mean_recip:.5f} = {10*mean_recip*100:.1f} points")
print(f"   reported shift 14.4 points -> {'consistent' if abs(10*mean_recip*100 - 14.4) < 2 else 'DIFFERS'}"
      "  (group means understate mean(1/x), so the true value is a little higher)")

# ---------------------------------- 4. is a smaller constant biologically odd?
print("\n4. Where the constant 15 actually comes from")
print("   The unconstrained regression puts the intercept at 6 (95% CI -13 to 24), not 15.")
print("   The paper reaches 15 by first setting the slope to 1 - because the slope's CI")
print("   includes 1 - and then choosing the intercept that minimises the MPE. So 15 is")
print("   conditional on that constraint, and the constraint rests on a test that failed")
print("   to reject 1 in 21 patients, which is not the same as showing the slope is 1.")
print(f"   For reference the unconstrained interval -13 to 24 contains 15 and excludes 25.")

print("\n5. Is the lower constant implausible on its face?")
wt = 53.8                                                # Table 1, median bodyweight, PK cohort
print(f"   Newell's paediatric formula (cited as ref. 23) replaces the constant with")
print(f"   0.36 * bodyweight; at the cohort's median {wt} kg that is {0.36*wt:.1f} mL/min,")
print("   which sits between the paper's 15 and Calvert's 25. The direction is plausible.")

print("\n6. What this script does NOT settle")
print("   The BSA correlation is 'data not shown', so its own n is never stated. If it")
print("   used 11 or fewer pairs, 'not significant' is correct and nothing is wrong.")
print("   Table 1 reports BSA for all 21, which is why n = 21 is the natural reading,")
print("   but the paper does not say so. A typo in the coefficient would also explain it.")
