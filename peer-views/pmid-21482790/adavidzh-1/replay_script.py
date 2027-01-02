"""Redo the checkable numbers in Danziger, Levav & Avnaim-Pesso (2011). Standard library only.
All inputs are typed from the paper (PMC3084045) and its supporting information."""
from math import sqrt, erfc
n=1112
print("A. Sample percentages")
for name,k,rep in(("Jewish men",727,65.3),("Arab men",326,29.3),("Jewish women",50,4.5),("Arab women",9,0.9)):
    print(f"  {name}: {k}/{n} = {100*k/n:.3f}, printed {rep}")
print("  sum of groups:",727+326+50+9)
unf=round(.642*n); fav=n-unf
print(f"B. Unfavourable {unf} (64.2% of {n}), favourable {fav} ({100*fav/n:.1f}%); deferrals about {.484*unf:.0f}")
print(f"C. Mean duration from the two group means: {(fav*7.37+unf*5.21)/n:.3f}, printed 5.98")
def t(m1,s1,n1,m2,s2,n2):
    return (m1-m2)/sqrt(((n1-1)*s1**2+(n2-1)*s2**2)/(n1+n2-2)*(1/n1+1/n2))
print(f"D. Pooled t, minutes: {t(7.37,5.11,fav,5.21,4.97,unf):.2f}, printed 6.86")
print(f"   Pooled t, words:   {t(89.61,65.46,fav,47.36,43.99,unf):.2f}, printed 12.82")
print(f"E. Rulings per day: {n}/50 = {n/50:.2f}, printed 22.58")
p=lambda b,s: erfc(abs(b/s)/sqrt(2))
T={"S1/d1":[(.850,.377),(.670,.370)],"S1/d2":[(1.366,.383),(1.236,.381),(1.409,.387),(1.268,.383)],
"S1/d3":[(.374,.351),(.270,.351),(.336,.354),(.261,.353)],"S2/d1":[(1.055,.355),(.789,.359),(1.064,.358),(.809,.362)],
"S2/d2":[(.259,.337),(.042,.341),(.221,.339),(.026,.343)],"S2/d3":[(.761,.337),(.592,.339),(.735,.339),(.583,.340)],
"S3/d1":[(2.873,.425),(2.677,.431),(2.805,.425),(2.642,.431)],"S3/d2":[(.888,.453),(.677,.460),(.818,.456),(.644,.462)],
"S3/d3":[(-.340,.660),(-.520,.666),(-.410,.662),(-.555,.667)]}
print("F. Table 1, first-three-cases terms, two-sided Wald P")
al=[x for v in T.values() for x in v]
for k,v in T.items(): print("  ",k," ".join(f"{b:+.3f} (P={p(b,s):.3f})" for b,s in v))
print(f"   positive with P<.05: {sum(b>0 and p(b,s)<.05 for b,s in al)} of {len(al)} (S3/d2 specification 1 is P={p(.888,.453):.5f}, counted because the paper stars it at .05)")
print("G. 'Quota' term, proportion favourable so far")
for k,b,s in(("Table 1 spec 3",.937,.333),("Table 1 spec 4",.631,.339),("Table S1 spec 3",.704,.407),("Table S1 spec 4",.423,.411),("Table S12 spec 4",.554,.328),("Table S12 spec 6",.584,.416)):
    print(f"   {k}: {b} ({s}) P={p(b,s):.3f}")
print("H. Overall decision count without the two most frequent judges (Table S2)")
for b,s in((-.034,.028),(-.043,.029)): print(f"   {b} ({s}) P={p(b,s):.3f}")
print(f"   those two judges made {n-653} of {n} rulings ({100*(n-653)/n:.1f}%)")
print(f"   within-session count in the same subset (Table S12 spec 5): P={p(-.194,.050):.5f}")
print(f"I. Table S15, proportion favourable -> break: 1.284 (0.518) P={p(1.284,.518):.3f}")
print(f"J. Agreed cases left out: 27.86-22.58 = {27.86-22.58:.2f} a day, about {(27.86-22.58)*50:.0f} over 50 days")
