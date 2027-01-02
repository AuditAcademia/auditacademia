"""Redoes the counts in Van Loo et al., PNAS 2010;107:16910-16915, and the
identifiability the paper itself describes.

Every input is a number printed in the paper, so this needs no data and no network.
Standard library only.

    python ascat_check.py
"""
from fractions import Fraction as F

OK = lambda b: "OK" if b else "DOES NOT MATCH"
pct = lambda a, b: 100 * a / b

print("1. The validation cascade, as the paper reports it")
steps = [("breast carcinomas assayed", 112, None, None),
         ("ASCAT profiles obtained", 91, 112, "81%"),
         ("no acceptable solution", 21, 112, "19%"),
         ("ploidy measured experimentally", 79, 91, None),
         ("ASCAT agrees with the measurement", 58, 79, "73.4%")]
for label, a, b, printed in steps:
    line = f"   {label:36s} {a:4d}"
    if b:
        line += f" / {b:3d} = {pct(a,b):5.1f}%" + (f"   paper prints {printed}" if printed else "")
    print(line)
print(f"   91 + 21 = {91+21}, the number assayed            {OK(91+21 == 112)}")
print(f"   agreement as a share of everything assayed: 58/112 = {pct(58,112):.1f}%.")
print("   The paper never states this figure. It is not wrong to report 73.4%, but the")
print("   denominator moves three times between 'assayed' and 'agrees', and the abstract")
print("   carries none of them.")

print("\n2. Do the four groups in Figure 2 account for all 79?")
groups = [("agree with measurement", 58, "73.4%"), ("measured above 5n", 3, "3.8%"),
          ("ASCAT near 2n, measured near 4n", 10, "12.7%"), ("ASCAT higher than measured", 8, "10.1%")]
tot = sum(n for _, n, _ in groups)
for label, n, printed in groups:
    print(f"   {label:34s} {n:3d}  = {pct(n,79):5.2f}%   paper prints {printed}")
print(f"   total {tot} of 79   {OK(tot == 79)}   percentages sum to {sum(pct(n,79) for _,n,_ in groups):.1f}%")

print("\n3. The molecular subtype groups")
subs = [("Luminal A", 45), ("Luminal B", 10), ("ERBB2", 12), ("Basal-like", 12), ("Normal-like", 8)]
for label, n in subs:
    print(f"   {label:12s} n = {n}")
s = sum(n for _, n in subs)
print(f"   sum = {s}, but the paper reports {91} ASCAT profiles: {91-s} cases are in neither group.")
print("   Every subtype comparison in the paper rests on these 87, and the gap is not explained.")

print("\n4. The allelic skewness example, rs6575883")
print(f"   15 losses + 4 gains + 2 copy-number-neutral = {15+4+2}")
print(f"   the Discussion calls it 21 aberrations   {OK(15+4+2 == 21)}")
print(f"   out of {30} germline heterozygous cases, so {pct(21,30):.0f}% of them carry one.")

print("\n5. The ambiguity the paper names, checked as algebra")
print("   The paper says tetraploid cases showing only even allele-specific copy numbers")
print("   'would be recognized as diploid, because the SNP array data do not provide any")
print("   information to distinguish such tetraploid samples from diploid samples'.")
print("   Written out from Eqs. 1 and 2, with rho the aberrant cell fraction and psi the")
print("   sample ploidy, the three observable ratios are")
print("     depth r_i = (rho*C_i + 2(1-rho)) / (rho*psi + 2(1-rho))")
print("     BAF   b_i = (rho*B_i + 1 - rho) / (rho*C_i + 2(1-rho))")

def signals(A, B, m, psi, rho):
    L = rho * (A + B) + 2 * (1 - rho)
    D = rho * psi + 2 * (1 - rho)
    return (L / D, (rho * B + 1 - rho) / L, rho * m / L)

bad = n = 0
for A in range(0, 7):
    for B in range(0, A + 1):
        for m in range(0, A + B + 1):
            for pn in range(1, 13):
                for rn in range(1, 20):
                    psi, rho = F(pn, 2), F(rn, 20)
                    if rho * (A + B) + 2 * (1 - rho) <= 0 or rho * psi + 2 * (1 - rho) <= 0:
                        continue
                    n += 1
                    if signals(A, B, m, psi, rho) != signals(2*A, 2*B, 2*m, 2*psi, rho / (2 - rho)):
                        bad += 1
print(f"   doubling every allele count and sending rho to rho/(2-rho):")
print(f"   {n} exact rational cases, mismatches: {bad}   {OK(bad == 0)}")
r = F(3, 4)
print(f"   worked example: 75% aberrant cells at ploidy 2 gives the same three ratios as")
print(f"   {float(r/(2-r))*100:.0f}% at ploidy 4, for every segment:")
for A, B in ((1, 0), (1, 1), (2, 1)):
    a = signals(A, B, 1, F(2), r)
    b = signals(2*A, 2*B, 2, F(4), r / (2 - r))
    print(f"     ({A},{B}) and ({2*A},{2*B}):  depth {a[0]}  BAF {a[1]}  VAF {a[2]}   identical: {a == b}")
print("   So the 10 of 79 disagreements at check 2 cannot be read as ASCAT being wrong,")
print("   and cannot be read as ASCAT being right either. The data do not say.")

print("\n6. The search grid, as printed in Materials and Methods")
print("   rho runs 0.10, 0.11, ... 1.05 and psi_t runs 1.00, 1.05, ... 5.40.")
print(f"   rho is a fraction of cells, so values above 1 are outside its definition:")
print(f"   {len([x for x in range(10, 106) if x > 100])} of the {len(range(10, 106))} grid points for rho exceed 1.")
print("   Accepted solutions are separately restricted to ploidy 1.6n-4.8n and rho >= 0.20.")
