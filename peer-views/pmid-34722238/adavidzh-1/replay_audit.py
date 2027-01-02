"""Recalculates the printed numbers in PMID 34722238. Standard library only.
Inputs were typed in from the text, Tables 1 to 4 and Figures 2A and 2B."""
from math import log, sqrt, exp, erfc, lgamma

def chi_p(x, df):
    a, h = df/2, x/2
    if h == 0: return 1.0
    term = tot = 1/a; k = a
    while term > 1e-15*tot:
        k += 1; term *= h/k; tot += term
    return max(0.0, 1 - tot*exp(-h + a*log(h) - lgamma(a)))
def norm_p(z): return erfc(abs(z)/sqrt(2))
def wilson(k, n, z=1.96):
    p = k/n; c = (p+z*z/2/n)/(1+z*z/n); h = z*sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return 100*(c-h), 100*(c+h)

N = {"I": 1038, "II": 56, "III/IV": 69}; T = sum(N.values())
print("1. Stage at diagnosis"); print(f"  sum of stages {T}")
for s, n in N.items(): print(f"  stage {s}: {n}/{T} = {100*n/T:.1f}%")
print(f"  the printed 97.6% for stage I would need {round(.976*T)} patients; 97.6 + 4.8 + 5.9 = {97.6+4.8+5.9:.1f}")
print("2. Patient flow"); print("  1280 - 6 - 79 - 32 =", 1280-6-79-32, f"; excluded for no endoscopic follow-up {100*79/1280:.1f}%")

print("3. Deaths in Table 3 (stage, H. pylori, first treatment, months)")
D = [("IV","neg","CTx",51),("I","neg","Erad",14),("III","neg","CTx",21),("I","pos","Erad",137),("IV","neg","CTx",12),
     ("I","pos","Erad",41),("I","neg","Erad",91),("I","pos","Erad",44),("I","neg","CTx",95),("I","pos","Erad",51)]
adv = [d for d in D if d[0] != "I"]; pos = [d for d in D if d[1] == "pos"]
print(f"  total {len(D)}, stage I {len(D)-len(adv)}, stage II 0, stage III/IV {len(adv)}, H. pylori positive {len(pos)}, negative {len(D)-len(pos)}")
print(f"  within 10 years (120 months): {sum(d[3]<=120 for d in D)}")
print("4. Printed 10-year survival beside the plain share of patients not recorded as dead")
for lab, d, n, pr in [("all",10,1163,99.1),("stage I",7,1038,99.3),("stage II",0,56,100.0),("stage III/IV",3,69,94.6),("H. pylori positive",4,873,99.5),("H. pylori negative",6,288,97.9)]:
    a = 100*(n-d)/n; print(f"  {lab:20s} {n-d}/{n} = {a:.1f}%; printed {pr}  {'same' if abs(round(a,1)-pr)<.05 else 'different'}; range for that share {wilson(n-d,n)[0]:.1f} to {wilson(n-d,n)[1]:.1f}")

print("5. Follow-up"); print("  text: median 102 months. Table 1: total 38 (23-62); stage I 39, II 49, III/IV 42")
print("  the median of a whole group must lie between the smallest and largest medians of its parts, here 39 to 49")
print("  Table 1 puts the upper quartile at 62 months, so at most about", round(.25*T), "of", T, "were followed longer than that")

print("6. Death times read from Figure 2 by pixel position")
fb = lambda x: (x-75)/((532-75)/200); fa = lambda x: (x-82)/((597.5-82)/200)
print(f"  Figure 2B, stage III/IV: drops at about {fb(76):.0f}, {fb(133):.0f} and {fb(155):.0f} months. Table 3: 12, 21 and 51")
print(f"  Figure 2A, all patients: last drop at about {fa(477.5):.0f} months. Table 3: last death at 137")
print(f"  Figure 2A: marks for living patients continue to {fa(627):.0f} months. Figure 2B: after {fb(424):.0f} months only about three marks, near {fb(519.5):.0f} and {fb(558):.0f} (stage I) and 173 (stage III/IV)")

print("7. Table 4: is each estimate at the centre of its interval, and does P match?")
for v,h,l,u,p in [("age",1.006,.955,1.060,.816),("male sex",1.028,.290,3.649,.965),("H. pylori",.228,.064,.811,.022),("marrow",4.585,.511,41.137,.174),
                  ("stage III/IV",8.872,2.195,35.858,.002),("H. pylori, adjusted",.297,.080,1.102,.070),("stage III/IV, adjusted",6.197,1.466,26.184,.013)]:
    c = sqrt(l*u); se = log(u/l)/3.919928; print(f"  {v:24s} {h}, centre {c:.3f}, P {norm_p(log(h)/se):.3f}; printed {p}")
print(f"  crude deaths: stage III/IV 3/69 = {300/69:.1f}%, stage I and II 7/1094 = {700/1094:.1f}%")

print("8. Table 1 and 2 counts")
def tab(rows):
    cs = [sum(r[j] for r in rows) for j in range(len(rows[0]))]; n = sum(cs)
    return sum((r[j]-sum(r)*cs[j]/n)**2/(sum(r)*cs[j]/n) for r in rows for j in range(len(cs))), (len(rows)-1)*(len(cs)-1)
x, f = tab([(428,34,31),(610,22,38)]); print(f"  sex: chi-square {x:.2f}, P {chi_p(x,f):.3f}; printed .015")
x, f = tab([(799,38,36),(239,16,33)]); print(f"  H. pylori: chi-square {x:.2f}, P {chi_p(x,f):.6f}; printed <.001")
for a, n, pr in [(493,1163,42.4),(428,1038,41.2),(34,56,60.7),(31,69,44.9),(873,1161,75.2),(799,1038,77.0),(38,54,70.4),(36,69,52.2),(30,529,5.7),(10,288,3.5),(30,69,43.5),(30,56,53.6)]:
    assert abs(100*a/n-pr) < .06, (a, n, pr)
print("  12 percentages checked, all agree (stage II, middle location is printed as 53.63)")
t2 = [(26,3,1),(751,14,14),(12,8,16),(158,20,9),(13,3,20),(75,6,3),(1,0,5),(2,2,1)]
print("  Table 2 columns add to", [sum(r[i] for r in t2) for i in range(3)], "; eradication in any form, stage III/IV", 14+16+9+1, f"= {100*40/69:.0f}%, printed 58%")
print("  eradication only, all stages:", 751+14+14, "patients")

print("9. What 10-year survival would be under each stated follow-up (rough: straight lines between the printed quartiles)")
def at_risk(t, pts):
    for (t0,s0),(t1,s1) in zip(pts, pts[1:]):
        if t0 <= t <= t1: return T*(s0+(s1-s0)*(t-t0)/(t1-t0))
for lab, pts in [("Table 1: quartiles 23, 38, 62, last 211", [(0,1),(23,.75),(38,.5),(62,.25),(211,0)]), ("text: median 102, last 211", [(0,1),(102,.5),(211,0)])]:
    s = 1.0
    for m in sorted(d[3] for d in D if d[3] <= 120): s *= 1 - 1/at_risk(m, pts)
    print(f"  {lab}: about {100*s:.1f}% (still followed at 10 years: about {at_risk(120,pts):.0f})")
