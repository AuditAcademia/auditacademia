"""Recalculations for PMID 21639808 (BRIM-3, vemurafenib v dacarbazine, NEJM 2011).
Standard library only. Every input is typed from the article, its figures, or the registry record named beside it."""
from math import log, exp, sqrt, erf, comb, log1p, lgamma
Phi = lambda z: .5*(1+erf(z/sqrt(2)))
p2 = lambda z: 2*(1-Phi(abs(z)))
Z = 1.959964
assert abs(Phi(1.959964)-.975) < 1e-6

def wilson(x, n):
    p = x/n; d = 1+Z*Z/n; c = p+Z*Z/(2*n); h = Z*sqrt(p*(1-p)/n+Z*Z/(4*n*n)); return (c-h)/d, (c+h)/d
def newcombe(a, n, b, m):
    l1, u1 = wilson(a, n); l2, u2 = wilson(b, m); p, q = a/n, b/m
    return p-q, p-q-sqrt((p-l1)**2+(u2-q)**2), p-q+sqrt((u1-p)**2+(q-l2)**2)
def clopper(x, n):
    def cdf(k, p): return sum(exp(lgamma(n+1)-lgamma(i+1)-lgamma(n-i+1)+i*log(p)+(n-i)*log1p(-p)) for i in range(k+1))
    def bis(f):
        lo, hi = 1e-9, 1-1e-9
        for _ in range(80):
            m = (lo+hi)/2
            if f(m): lo = m
            else: hi = m
        return lo
    return bis(lambda p: 1-cdf(x-1, p) < .025), bis(lambda p: cdf(x, p) > .025)
def chi2(a, n, b, m):
    c, d = n-a, m-b; N = n+m
    return N*(a*d-b*c)**2/((a+b)*(c+d)*n*m)
def hr(est, lo, hi, label):
    se = (log(hi)-log(lo))/(2*Z); z = log(est)/se
    print(f"  {label}: HR {est} ({lo}-{hi}); centre of interval {sqrt(lo*hi):.3f}; z {z:.2f}; P {p2(z):.2g}; events implied by the interval {4/se**2:.0f}")
    return log(est), se

print("1. Response rates, text of Results")
for g, x, n in (("vemurafenib", 106, 219), ("dacarbazine", 12, 220)):
    l, u = clopper(x, n); print(f"  {g}: {x}/{n} = {100*x/n:.1f}%, exact 95% CI {100*l:.1f} to {100*u:.1f}")
d, l, u = newcombe(106, 219, 12, 220); print(f"  difference {100*d:.1f} points (95% CI {100*l:.1f} to {100*u:.1f}); chi-square {chi2(106,219,12,220):.1f}")
print("  2 complete + 104 partial =", 2+104)

print("2. Other printed percentages")
for t, x, n, r in (("dose change, vemurafenib", 129, 336, 38), ("dose change, dacarbazine", 44, 282, 16), ("skin tumours, vemurafenib", 61, 336, 18),
                   ("dacarbazine never treated", 48, 338, 14), ("evaluable for response", 439, 675, 65), ("evaluable for harms", 618, 675, 92), ("V600K responders", 4, 10, 40)):
    print(f"  {t}: {x}/{n} = {100*x/n:.2f}%, printed {r}, {'agrees' if round(100*x/n)==r else 'DIFFERS'}")

print("3. Table 1 columns: totals and printed percentages")
T1 = {"region": ([39,86,205,7],[38,86,203,11],[12,26,61,2],[11,25,60,3]), "ECOG": ([229,108],[230,108],[68,32],[68,32]),
      "stage": ([221,62,34,20],[220,65,40,13],[66,18,10,6],[65,19,12,4]), "LDH": ([142,195],[142,196],[42,58],[42,58]),
      "male": ([200],[181],[59],[54]), "white": ([333],[338],[99],[100])}
for k, (a, b, pa, pb) in T1.items():
    ok = all(round(100*x/337) == r for x, r in zip(a, pa)) and all(round(100*x/338) == r for x, r in zip(b, pb))
    print(f"  {k}: sums {sum(a)} and {sum(b)}; percentages {'all agree' if ok else 'differ'}")

print("4. Deaths by the December 2010 cutoff. ClinicalTrials.gov NCT01006980 results: 43 of 336 and 75 of 336")
print("  43 + 75 =", 43+75, "(the article prints 118 in total and no count per group)")
d, l, u = newcombe(75, 336, 43, 336); print(f"  {4300/336:.1f}% v {7500/336:.1f}%: {100*d:.1f} points (95% CI {100*l:.1f} to {100*u:.1f}), unequal follow-up not allowed for")
print("  progression or death: 104 of 275 and 182 of 274 =", round(10400/275,1), round(18200/274,1))

print("5. Hazard ratios")
b11, s11 = hr(.37, .26, .55, "overall survival 2011")
hr(.26, .20, .33, "progression-free 2011")
b12, s12 = hr(.70, .57, .87, "overall survival, Feb 2012 cutoff, censored at crossover (PMID 24508103)")
hr(.76, .63, .93, "overall survival, Feb 2012 cutoff, not censored (PMC4382632)")
b15, s15 = hr(.81, .68, .96, "overall survival, Aug 2015, not censored (PMID 28961848)")
hr(.81, .67, .98, "overall survival, Aug 2015, censored at crossover (PMID 28961848)")
print(f"  reduction in hazard: 2011 {100*(1-.37):.0f}%, 2012 {100*(1-.70):.0f}%, final {100*(1-.81):.0f}%")
print(f"  2011 upper limit .55 lies below the final lower limit .68: {.55 < .68}")

print("6. Person-months from the numbers at risk in Figure 1A (trapezoid rule)")
D = [336,283,192,137,98,64,39,20,9,1,1,0]; V = [336,320,266,210,162,111,80,35,14,6,1,0]
pm = lambda r: sum((r[i]+r[i+1])/2 for i in range(len(r)-1)); print(f"  vemurafenib {pm(V):.0f}, dacarbazine {pm(D):.0f}")
rr = (43/pm(V))/(75/pm(D)); s = sqrt(1/43+1/75); print(f"  deaths per 100 person-months {4300/pm(V):.2f} v {7500/pm(D):.2f}; rate ratio {rr:.2f} (95% CI {rr*exp(-Z*s):.2f} to {rr*exp(Z*s):.2f}); article 0.37")
print("7. Leaving the risk set in the first month, Figure 1A")
print(f"  dacarbazine {336-283} of 336 ({100*53/336:.1f}%), vemurafenib {336-320} of 336 ({100*16/336:.1f}%); chi-square {chi2(53,336,16,336):.1f}")
print("  Alive and in follow-up past 6 months:", 80, "and", 39)
print("8. How far early loss could move the result: 48 untreated dacarbazine patients, person-time from step 6")
for extra in (0, 2, 4, 6, 9):
    r2 = (43/pm(V))/(75/(pm(D)+48*extra)); print(f"  each given {extra} more death-free months: rate ratio {r2:.2f} (upper 95% limit {r2*exp(Z*s):.2f})")

l, u = clopper(4, 10); print(f"  V600K responders 4 of 10: exact 95% CI {100*l:.0f} to {100*u:.0f}")
print("9. Interim look")
print(f"  planned at 98 deaths of 196 (50%); done at 118 ({100*118/196:.0f}%). Boundary printed: P 0.028 or less. P from the interval above is far below it.")
print("  alpha split 0.045 + 0.005 =", round(.045+.005,3))
def need(h, a, b): return 4*(a+b)**2/log(h)**2
print(f"  deaths needed for HR 0.65, 80% power, two-sided 0.045: {need(.65,2.0047,.8416):.0f} (Schoenfeld, no interim look); planned 196")
print(f"  events needed for HR 0.55, 90% power, two-sided 0.005: {need(.55,2.8070,1.2816):.0f}; observed 104 + 182 = {104+182}")

print("10. Subgroups in Figure 1B")
S = {"<65":(512,.40,.25,.62),">=65":(160,.33,.16,.67),"<=40":(117,.53,.23,1.23),"41-54":(225,.25,.12,.55),"55-64":(170,.47,.22,.99),"65-74":(110,.12,.03,.47),">=75":(50,.60,.23,1.55),
 "female":(293,.49,.28,.86),"male":(379,.30,.18,.51),"N America":(172,.44,.20,.93),"W Europe":(405,.33,.20,.53),"Aus/NZ":(77,.59,.20,1.78),
 "ECOG 0":(457,.31,.18,.54),"ECOG 1":(215,.42,.25,.72),"IIIC":(33,.53,.07,3.76),"M1a":(74,.31,.07,1.47),"M1b":(126,.91,.33,2.52),"M1c":(439,.32,.21,.50),"IIIC/M1a/M1b":(233,.64,.29,1.38),
 "LDH normal":(390,.37,.19,.69),"LDH high":(282,.36,.22,.57)}
inc = [k for k, v in S.items() if v[3] >= 1]; print(f"  {len(S)} subgroups with an estimate; interval includes 1 in {len(inc)}: {', '.join(inc)}")
def inter(a, b):
    f = lambda k: (log(S[k][1]), (log(S[k][3])-log(S[k][2]))/(2*Z)); (x, s), (y, t) = f(a), f(b); z = (x-y)/sqrt(s*s+t*t); print(f"  {a} v {b}: ratio of HRs {exp(x-y):.2f}, interaction P {p2(z):.2f}")
for a, b in (("<65",">=65"),("female","male"),("ECOG 0","ECOG 1"),("IIIC/M1a/M1b","M1c"),("LDH normal","LDH high")): inter(a, b)
