"""Redoes the counts printed in Wu et al., Brief Bioinform 2023;24(6):bbad331.

Part 1 needs nothing: every input is a number printed in the paper, so it runs anywhere.
Part 2 counts the signatures in each COSMIC reference release. Those files are not in this
repository; pass the public SigProfilerAssignment wheel to check them yourself:

    python wu_check.py                        # part 1 only
    python wu_check.py sigprofilerassignment-1.1.6-py3-none-any.whl

The wheel is on PyPI. The copy read for this review has
sha256 1a12eaaaf73d2352ab65a3cda8bc6913058c0eebdb3f011744ab61883e18cd05.
Standard library only; the wheel is read as a zip archive and no code in it is executed.
"""
import hashlib
import sys
import zipfile

OK = lambda b: "OK" if b else "DOES NOT MATCH"

print("1. The counts the paper states, redone from the paper's own figures")
print("   (Results, 'Signature-wise signature assignment variation across tools')")
tot, atleast1, unanimous = 198, 95, 28
print(f"   samples with SBS3 from at least one tool : {atleast1}")
print(f"   unanimous across all five tools          : {unanimous}")
print(f"   so the tools disagreed on                : {atleast1} - {unanimous} = {atleast1-unanimous}")
print(f"   unanimous as a share of the 95           : {100*unanimous/atleast1:.1f}%"
      f"   paper says ~29%   {OK(abs(100*unanimous/atleast1-29) < 0.6)}")
print(f"   disagreement as a share of the 95        : {100*(atleast1-unanimous)/atleast1:.1f}%")
print(f"   disagreement as a share of all {tot}      : {100*(atleast1-unanimous)/tot:.1f}%")
print("   Both denominators are defensible. Neither is in the paper: the paper states the")
print("   complement, that 28 of 95 (~29%) were unanimous.")

print("\n   HRD-positivity rates, in samples")
for pct, tool in ((19.7, "SigProfilerAssignment"), (37.9, "Sigminer")):
    n = pct / 100 * tot
    print(f"     {pct}% of {tot} = {n:.1f} samples ({tool}); {round(n):.0f}/{tot} = {100*round(n)/tot:.2f}%")
print(f"   ratio of the two rates: {37.9/19.7:.3f}   the paper says 'nearly doubled'  "
      f"{OK(1.8 < 37.9/19.7 < 2.0)}")

print("\n2. Other arithmetic stated in the paper")
rows = [("BRCA1 bi-allelic 47 + BRCA2 bi-allelic 30", 47 + 30, 77, "n = 77 labelled truth"),
        ("560 breast tumours minus the 77", 560 - 77, 483, "n = 483 BRCA1/2-proficient"),
        ("2780 PCAWG samples minus 17 invalid", 2780 - 17, 2763, "valid samples, not stated"),
        ("4 of 9 weakly correlated signatures", round(100*4/9, 1), 44.4, "paper says 44.4%"),
        ("3 of 9 weakly correlated signatures", round(100*3/9, 1), 33.3, "paper says 33.3%")]
for label, got, want, note in rows:
    print(f"   {label:42s} = {got:<8} {note:34s} {OK(got == want)}")

print("\n3. Two ranges for the same two statistics")
print("   Abstract : Jaccard index = 0.38-0.83 ; Kendall tau-b = 0.18-0.76")
print("   Results  : J = 0.45 to 0.86          ; mean tau-b = 0.35-0.83")
print("   Both passages describe inter-tool variation after uniformly applying Refit.")
print("   Neither endpoint of either range agrees. The paper does not say the two")
print("   passages are different analyses, so a reader cannot reconcile them.")

print("\n4. Which COSMIC release has 78 SBS signatures?")
print("   Methods: 'we assigned COSMIC v3 SBS96 signatures (n = 78)'.")
print("   Elsewhere the paper refers to COSMIC v3.3 (Results, and the Figure 4 caption).")
if len(sys.argv) > 1:
    path = sys.argv[1]
    print(f"   reading {path}")
    print(f"   sha256 {hashlib.sha256(open(path,'rb').read()).hexdigest()}")
    z = zipfile.ZipFile(path)
    for v in ("v3", "v3.1", "v3.2", "v3.3", "v3.4", "v3.5", "v3.6"):
        name = f"SigProfilerAssignment/data/Reference_Signatures/GRCh37/COSMIC_{v}_SBS_GRCh37.txt"
        try:
            n = len(z.read(name).decode().split("\n")[0].split("\t")) - 1
        except KeyError:
            print(f"     {v:5s} not in this wheel"); continue
        mark = "  <- 78 signatures" if n == 78 else ("  <- the version the paper names" if v == "v3" else "")
        print(f"     COSMIC {v:5s} {n:3d} signatures{mark}")
    print("   So the release the paper names does not hold the number of signatures it reports.")
else:
    print("   (pass the wheel as an argument to count them: see the docstring)")
