"""Recalculates the printed numbers in PMID 31574832. Standard library only.
Every input below was typed in from the paper's text, Table 1, Table 2 or Figure 3."""
from math import log, sqrt, exp, erfc, gamma

def chi_p(x, df):
    """Upper tail of chi-square, by series for the lower incomplete gamma."""
    a, h = df / 2, x / 2
    term = total = 1 / a
    k = a
    while term > 1e-15 * total:
        k += 1; term *= h / k; total += term
    return 1 - total * exp(-h) * h ** a / gamma(a)

def norm_p(z): return erfc(abs(z) / sqrt(2))

def t_p(t, df, steps=20000):
    """Two-sided t-test P by Simpson integration of the density."""
    c = gamma((df + 1) / 2) / (sqrt(df * 3.141592653589793) * gamma(df / 2))
    f = lambda x: c * (1 + x * x / df) ** (-(df + 1) / 2)
    h = abs(t) / steps
    s = f(0) + f(abs(t)) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, steps))
    return 1 - 2 * s * h / 3

def table_chi(rows):
    a = sum(r[0] for r in rows); b = sum(r[1] for r in rows); n = a + b
    x = sum((r[0] - (r[0]+r[1])*a/n)**2 / ((r[0]+r[1])*a/n) + (r[1] - (r[0]+r[1])*b/n)**2 / ((r[0]+r[1])*b/n) for r in rows)
    return x, len(rows) - 1

print("1. Table 1, chi-square rows (high of 25, low/negative of 66)")
T = [("sex", [(17,38),(8,28)], .824, .364), ("site", [(2,13),(3,12),(9,16),(7,15),(4,10)], 3.055, .549),
     ("differentiation", [(4,15),(19,44),(2,7)], .746, .689), ("T stage", [(3,4),(3,24),(19,38)], 5.442, .066),
     ("N stage", [(15,36),(5,22),(5,8)], 1.971, .373), ("TNM stage", [(15,36),(10,30)], .219, .64),
     ("nerve invasion", [(17,22),(8,44)], 8.898, .003), ("vascular thrombus", [(15,17),(10,49)], 9.325, .002),
     ("KRAS", [(14,36),(11,30)], .219, .64), ("BRAF", [(1,6),(24,60)], .662, .416), ("MSI", [(21,40),(4,26)], 1.910, .034)]
for name, rows, px, pp in T:
    assert sum(r[0] for r in rows) == 25 and sum(r[1] for r in rows) == 66, name
    x, df = table_chi(rows); p = chi_p(x, df)
    ok = abs(x - px) < .0015 and abs(p - pp) < .006
    print(f"  {name:18s} recomputed {x:.3f}, df {df}, P {p:.3f}; printed {px}, P {pp}  {'agrees' if ok else 'DIFFERS'}")

print("2. Table 1, t-test rows (P from the printed means and SDs, 89 degrees of freedom)")
for name, m1, s1, m2, s2, pt, pp in [("age",58.72,12.638,58.52,10.421,.079,.298),("BMI",22.55,2.875,22.65,2.983,-.137,.638),
        ("lymph nodes removed",27.44,25.213,20.70,10.141,1.829,.018),("positive lymph nodes",3.80,7.974,1.74,3.531,1.710,.001)]:
    n1, n2 = 25, 66
    sp = sqrt(((n1-1)*s1**2 + (n2-1)*s2**2) / (n1+n2-2)); t = (m1-m2) / (sp*sqrt(1/n1+1/n2))
    v1, v2 = s1**2/n1, s2**2/n2; tw = (m1-m2)/sqrt(v1+v2); dw = (v1+v2)**2/(v1**2/(n1-1)+v2**2/(n2-1))
    print(f"  {name:20s} t {t:.3f}, P {t_p(t,89):.3f}; unequal variances t {tw:.3f}, P {t_p(tw,round(dw)):.3f}; printed t {pt}, P {pp}")

print("3. Table 2, single-factor rows: P implied by the printed chi-square")
for name, x, df, pp in [("sex",.262,1,.609),("age",6.215,1,.067),("BMI",.331,1,.565),("site",3.764,4,.439),("F nucleatum",4.293,1,.014),
        ("differentiation",.015,2,.993),("T stage",.085,1,.770),("N stage",1.549,1,.213),("TNM stage",.007,1,.934),("MSI",9.378,1,.023),
        ("nerve invasion",7.369,1,.007),("vascular thrombus",1.39,1,.238),("BRAF",.534,1,.465),("KRAS",.175,1,.676),("lymph node metastasis",.007,1,.934)]:
    print(f"  {name:22s} chi-square {x}, df {df}: P {chi_p(x,df):.3f}; printed {pp}")

print("4. Table 2, Cox rows: an interval from a Cox model is centred on its estimate on the log scale")
for name, h, l, u, pp in [("F nucleatum",2.094,1.178,8.122,.032),("differentiation",.727,.161,3.289,.697),("T stage",.858,.361,2.037,.728),
        ("N stage",1.087,.466,2.533,.847),("MSI",2.243,1.136,5.865,.039),("nerve invasion",2.529,1.038,6.163,.051),
        ("vascular thrombus",.960,.405,2.274,.926),("BRAF",2.096,.503,8.742,.31),("KRAS",.903,.393,2.073,.809)]:
    c = sqrt(l*u); se = log(u/l) / (2*1.959964)
    print(f"  {name:18s} printed {h}, centre of interval {c:.3f}  {'centred' if abs(c/h-1)<.01 else 'NOT CENTRED'}; P from estimate and width {norm_p(log(h)/se):.3f}, from centre {norm_p(log(c)/se):.3f}; printed {pp}")

print("5. Figure 3, read step by step")
high = {15:1,18:1,20:2,22:1,24:1,28:1,34:1,40:1,54:1,55:1,67:1}
low = {16:1,19:1,20:2,25:4,26:1,28:2,29:1,30:1,31:1,38:1,39:1,53:1}
print(f"  deaths: high {sum(high.values())} of 25, low {sum(low.values())} of 66, total {sum(high.values())+sum(low.values())}")
print(f"  low curve ends at {49/66:.3f} (figure about 0.74); high at 14/25 = {14/25:.2f}, then x 3/4 = {14/25*.75:.2f} (figure 0.56, 0.42)")
print(f"  crude deaths: {12/25*100:.1f}% and {17/66*100:.1f}%")
def logrank(cl):
    ch = [60,60,61,61,62,64,64,65,65,65,68,68,70]
    O = E = V = 0
    for t in sorted(set(high)|set(low)):
        n1 = sum(v for k,v in high.items() if k>=t) + sum(c>=t for c in ch); n2 = sum(v for k,v in low.items() if k>=t) + sum(c>=t for c in cl)
        d1, d2 = high.get(t,0), low.get(t,0); d, n = d1+d2, n1+n2
        O += d1; E += d*n1/n
        if n>1: V += d*(n1/n)*(n2/n)*(n-d)/(n-1)
    x = (O-E)**2/V; b=(O-E)/V
    return x, chi_p(x,1), exp(b), exp(b-1.96/sqrt(V)), exp(b+1.96/sqrt(V)), n2
even = [54+25*i/48 for i in range(49)]
for label, cl in [("censoring marks spread evenly 54 to 79", even), ("most low marks before 67", [54+.26*i for i in range(47)]+[76,79]), ("most low marks after 67", [54]+[67+.25*i for i in range(48)])]:
    x,p,h,l,u,_ = logrank(cl)
    print(f"  log-rank, {label}: {x:.2f}, P {p:.3f}; approximate hazard ratio {h:.2f} ({l:.2f} to {u:.2f}). Text prints P .038, Table 2 chi-square 4.293 and P .014")
print("  deaths per factor in the 9-factor Cox model:", round(29/9,1))

print("6. Dates")
from datetime import date
a = date(2017,1,1)
for lab, d in [("received", date(2019,4,9)), ("revised", date(2019,8,5)), ("accepted", date(2019,8,24))]:
    print(f"  1 January 2017 to {lab} {d}: {(d-a).days/30.4375:.1f} months, {(d-a).days/7:.0f} weeks; 1 January 2019 to {lab}: {(d-date(2019,1,1)).days/7:.0f} weeks")
print("  Figure 3: shortest follow-up among survivors about 54, longest about 79, no unit on the axis")

print("7. Overall proportions")
print(f"  MSI-high {61}/91 = {61/91*100:.1f}%; the Discussion says about 15% is usual. BRAF 7/91 = {7/91*100:.1f}%")
print(f"  F. nucleatum-high 25/91 = {25/91*100:.1f}%; a split at the median of n positive tumours puts half of n in each group")

print("8. The 2021 meta-analysis (PMID 33613745, Figure 2A) without this paper")
S = [("de Carvalho",1.22190377,.56666349),("Kunzmann",.30133511,.20895092),("Bundgaard-Nielsen",.458458,.68874618),("Lee",.3120042,.24269476),
     ("Mima",.25586514,.10475193),("this paper",.52550842,.51422424),("Sun",.61371483,.45678529),("Yamaoka",.38335926,.47957915),("Wei",.68199271,.35193364)]
for lab, use in [("all nine", S), ("without this paper", [s for s in S if s[0] != "this paper"])]:
    w = sum(1/s[2]**2 for s in use); b = sum(s[1]/s[2]**2 for s in use)/w; se = 1/sqrt(w)
    print(f"  {lab}: hazard ratio {exp(b):.2f} ({exp(b-1.96*se):.2f} to {exp(b+1.96*se):.2f})")
w = sum(1/s[2]**2 for s in S); print(f"  this paper is entered as {exp(.52550842):.2f}, weight {100/.51422424**2/w:.1f}%; the paper prints 2.094")
