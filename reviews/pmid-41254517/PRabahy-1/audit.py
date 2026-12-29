"""Rebuild the printed results of PMID 41254517 from the numbers printed in its tables.

Standard library only. Usage: python audit.py
Every input below is typed from the paper's Tables 1 to 5.
"""
import math

# ---------- distributions ----------
def betainc(a, b, x):
    """Regularised incomplete beta function, continued fraction."""
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    if x > (a + 1) / (a + b + 2): return 1 - betainc(b, a, 1 - x)
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)) / a
    c, d, f = 1.0, 0.0, 1.0
    for i in range(400):
        m = i // 2
        if i == 0: num = 1.0
        elif i % 2 == 0: num = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m))
        else: num = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))
        d = 1 + num * d; d = 1 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1 + num / (c if abs(c) > 1e-300 else 1e-300)
        f *= c * d
        if abs(1 - c * d) < 1e-14: break
    return front * (f - 1)

def p_f(f, d1, d2): return betainc(d2 / 2, d1 / 2, d2 / (d2 + d1 * f))
def p_t(t, df): return p_f(t * t, 1, df)
def p_chi2(x, df):
    """Upper tail. Series form, exact for the small df used here."""
    if df % 2 == 0:
        return math.exp(-x / 2) * sum((x / 2) ** k / math.factorial(k) for k in range(df // 2))
    s = math.erfc(math.sqrt(x / 2)); t = math.sqrt(2 * x / math.pi) * math.exp(-x / 2)
    for k in range(1, (df + 1) // 2): s += t; t *= x / (2 * k + 1)
    return s

def chi2(table):
    r = [sum(x) for x in table]; c = [sum(x) for x in zip(*table)]; n = sum(r)
    return sum((o - r[i] * c[j] / n) ** 2 / (r[i] * c[j] / n) for i, row in enumerate(table) for j, o in enumerate(row)), (len(r) - 1) * (len(c) - 1)

def fisher(a, n1, b, n2):
    k, n = a + b, n1 + n2
    pr = lambda x: math.comb(n1, x) * math.comb(n2, k - x) / math.comb(n, k)
    return min(1.0, sum(pr(x) for x in range(max(0, k - n2), min(k, n1) + 1) if pr(x) <= pr(a) * (1 + 1e-9)))

def newcombe(a, n1, b, n2, z=1.959964):
    def w(x, n):
        p = x / n; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)); m = p + z * z / (2 * n); q = 1 + z * z / n
        return (m - h) / q, (m + h) / q
    p1, p2 = a / n1, b / n2; l1, u1 = w(a, n1); l2, u2 = w(b, n2)
    return p1 - p2, p1 - p2 - math.hypot(p1 - l1, u2 - p2), p1 - p2 + math.hypot(u1 - p1, p2 - l2)

# control calculations with textbook answers
assert abs(p_chi2(5.991, 2) - .05) < 1e-4 and abs(p_chi2(3.841, 1) - .05) < 1e-4 and abs(p_chi2(9.488, 4) - .05) < 1e-4
assert abs(p_t(1.9717, 204) - .05) < 1e-4 and abs(p_f(3.0402, 2, 204) - .05) < 1e-4
assert abs(fisher(3, 4, 1, 4) - 0.4857142857) < 1e-9          # Fisher's tea tasting

N = 69
print("1. Pulmonary complications, Table 2 (69 patients per group)")
for name, ev, printed in (("Atelectasis", (10, 4, 2), "7.045, P 0.030"), ("Infection", (7, 5, 2), "2.911, P 0.233"), ("Complications", (17, 9, 4), "10.058, P 0.007")):
    x, df = chi2([[e, N - e] for e in ev])
    print(f"  {name:<14} {ev} -> {', '.join(f'{100 * e / N:.2f}%' for e in ev)}; chi2 {x:.3f}, df {df}, P {p_chi2(x, df):.4f}  (printed {printed})")
print("  atelectasis + infection =", [a + b for a, b in zip((10, 4, 2), (7, 5, 2))], "= complications")

print("\n2. Pairs of groups, complications (the paper prints no pairwise test for this outcome)")
for name, a, b in (("control v combined", 17, 4), ("ACBT alone v combined", 9, 4), ("control v ACBT alone", 17, 9)):
    x, df = chi2([[a, N - a], [b, N - b]]); d, lo, hi = newcombe(a, N, b, N)
    print(f"  {name:<22} {a}/69 v {b}/69: difference {100 * d:.1f} points (95% CI {100 * lo:.1f} to {100 * hi:.1f}); chi2 P {p_chi2(x, df):.4f}; Fisher P {fisher(a, N, b, N):.4f}; Fisher x 3 = {min(1, 3 * fisher(a, N, b, N)):.4f}")

print("  Infection alone:")
for name, a, b in (("control v combined", 7, 2), ("ACBT alone v combined", 5, 2)):
    d, lo, hi = newcombe(a, N, b, N)
    print(f"  {name:<22} {a}/69 v {b}/69: difference {100 * d:.1f} points (95% CI {100 * lo:.1f} to {100 * hi:.1f}); Fisher P {fisher(a, N, b, N):.4f}")
p1, p2 = 9 / N, 4 / N; m = (p1 + p2) / 2
size = (1.959964 * math.sqrt(2 * m * (1 - m)) + .841621 * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2))) ** 2 / (p1 - p2) ** 2
print(f"  Patients per group to detect 9/69 v 4/69 with 80% power, two-sided 5%: {math.ceil(size)}")

print("\n3. Patients excluded after randomisation (71, 73 and 69 randomised; 2, 4 and 0 excluded)")
for name, c, t in (("none had a complication", 0, 0), ("all had a complication", 2, 4)):
    print(f"  {name:<26} control {17 + c}/71, ACBT {9 + t}/73, combined 4/69; control v combined Fisher P {fisher(17 + c, 71, 4, 69):.4f}; ACBT v combined Fisher P {fisher(9 + t, 73, 4, 69):.4f}")

print("\n4. Table 1: do the rows add up to 69?")
T = {"Gender": [(22, 47), (27, 42), (32, 37)], "Ethnicity": [(64, 5), (67, 2), (64, 5)], "Marital status": [(62, 2, 3), (61, 3, 5), (61, 2, 6)],
     "Occupation": [(11, 19, 39), (14, 18, 37), (13, 19, 37)], "Stage": [(65, 3, 2), (56, 7, 6), (61, 4, 4)], "Smoking": [(6, 63), (12, 57), (10, 59)],
     "Tumour type": [(66, 3), (65, 4), (66, 3)], "Surgery": [(65, 5), (63, 6), (63, 6)]}
P = {"Gender": (3.042, .218), "Ethnicity": (1.592, .451), "Marital status": (.538, .585), "Occupation": (.128, .880), "Stage": (1.990, .139), "Smoking": (2.223, .329), "Tumour type": (.182, .913), "Surgery": (.149, .928)}
for k, g in T.items():
    x, df = chi2(g); s, p = P[k]
    print(f"  {k:<15} totals {[sum(v) for v in g]}; chi2 {x:.3f} df {df} P {p_chi2(x, df):.3f}; printed {s:.3f}, P {p:.3f}; printed statistic as chi2 gives P {p_chi2(s, df):.3f}, as F(2, 204) gives P {p_f(s, 2, 204):.3f}")

print("\n5. Table 4 and Table 5: pairwise P values from the printed means and SDs")
def pooled(sds): return math.sqrt(sum(s * s for s in sds) / 3)
for name, m, sd, pr in (("Tube days", (3.74, 3.90, 2.74), (2.83, 3.25, 1.11), (.716, .023, .009)), ("Hospital days", (6.42, 6.39, 4.99), (3.76, 4.33, 1.24), (.960, .014, .016)), ("Satisfaction", (4.46, 4.66, 4.87), (.50, .48, .34), (.008, 0, .007))):
    se = pooled(sd) * math.sqrt(2 / N)
    for lab, i, j, q in (("control v ACBT", 0, 1, pr[0]), ("control v combined", 0, 2, pr[1]), ("ACBT v combined", 1, 2, pr[2])):
        p = p_t((m[i] - m[j]) / se, 204)
        print(f"  {name:<14} {lab:<19} difference {m[i] - m[j]:+.2f}; unadjusted P {p:.4f} (printed {q:.3f}); x 3 = {min(1, 3 * p):.4f}")
print(f"  Printed difference, hospital days, combined v ACBT: -1.41; from the printed means {4.99 - 6.39:+.2f}")

print("\n6. Table 3: one-way F from the printed means and SDs")
for d, m, sd, f in ((1, (95.13, 96.75, 97.81), (1.54, 1.25, .75), 83.569), (2, (96.07, 97.25, 98.80), (1.16, 1.46, .66), 99.356), (3, (96.65, 97.35, 98.46), (1.10, 1.28, .677), 52.374), (4, (98.1, 98.42, 98.59), (.789, .63, .67), 8.814), (5, (98.45, 98.59, 98.83), (.78, .63, .51), 5.939)):
    g = sum(m) / 3; F = N * sum((x - g) ** 2 for x in m) / 2 / pooled(sd) ** 2
    print(f"  day {d}: F {F:.2f} (printed {f}); combined minus ACBT {m[2] - m[1]:+.2f} points, combined minus control {m[2] - m[0]:+.2f}")
g = [(63.10, 11.63), (61.73, 11.91), (60.88, 11.26)]; a = sum(x for x, _ in g) / 3
F = N * sum((x - a) ** 2 for x, _ in g) / 2 / pooled([s for _, s in g]) ** 2; print(f"  age: F {F:.3f}, P {p_f(F, 2, 204):.3f} (printed 0.642, 0.527)")
