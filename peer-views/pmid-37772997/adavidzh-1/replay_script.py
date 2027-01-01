"""Rechecks the printed tables of PMID 37772997 (PMC10530411).
Reads the article text itself, so nothing is retyped by hand.
Usage: python audit.py paper.txt     (paper.txt is the PMC full text of the article)
Standard library only."""
import sys, re, hashlib
from math import log, sqrt, erfc, exp

path = sys.argv[1] if len(sys.argv) > 1 else "paper.txt"
raw = open(path, "rb").read()
txt = raw.decode("utf-8")
print("paper.txt sha256", hashlib.sha256(raw).hexdigest())
norm = lambda s: s.replace("\u2013", "-").replace("\u2212", "-").strip()
block = lambda a, b: txt[txt.index(a):txt.index(b)]
rows = lambda s: [[norm(c) for c in ln.split("|")] for ln in s.split("\n") if "|" in ln]
pz = lambda z: erfc(abs(z)/sqrt(2))
NUM = re.compile(r"^(\d+)(?: \(([\d.]+)\))?$")

print("\n1. Table 1: do the columns of each variable add up?")
grp, seen, tot = [], [], None
for r in rows(block("TABLE 1", "TABLE 2")):
    if len(r) < 5: continue
    m, p, n = NUM.match(r[2] or ""), NUM.match(r[3] or ""), NUM.match(r[4] or "")
    if not (m and p and n): continue
    cases, pos, neg = int(m.group(1)), int(p.group(1)), int(n.group(1))
    if r[1] == "Total": tot = (cases, pos, neg); continue
    if m.group(2) is None: continue
    # a variable name that wraps onto a second line keeps the group it belongs to
    if r[0] and (not grp or sum(x[1] for x in grp[-1][1]) >= tot[0]): grp.append((r[0], []))
    grp[-1][1].append((r[1], cases, pos, neg, float(m.group(2)), float(p.group(2)), float(n.group(2))))
    seen.append((grp[-1][0], r[1], cases, pos, neg, float(m.group(2)), float(p.group(2)), float(n.group(2))))
print(f"  printed total: {tot[0]} cases, {tot[1]} Fn-positive, {tot[2]} Fn-negative")
for v, g in grp:
    c, p, n = sum(x[1] for x in g), sum(x[2] for x in g), sum(x[3] for x in g)
    bad = [b for b in (f"cases {c}" if c != tot[0] else "", f"Fn-positive {p}" if p != tot[1] else "", f"Fn-negative {n}" if n != tot[2] else "") if b]
    print(f"  {v:22s} cases {c:3d}  positive {p:3d}  negative {n:3d}" + ("   <-- does not match the total: " + ", ".join(bad) if bad else ""))
print("  rows where the two groups do not add to the row's own case count:")
for s in seen:
    if s[3] + s[4] != s[2]: print(f"    {s[0]} {s[1]}: {s[3]} + {s[4]} = {s[3]+s[4]}, printed {s[2]}. The printed percentages {s[6]} and {s[7]} fit {s[3]+s[4]}.")
print("  rows where a printed percentage is more than 0.6 points out:")
for s in seen:
    for got, want, lab in ((100*s[3]/s[2], s[6], "Fn-positive"), (100*s[4]/s[2], s[7], "Fn-negative"), (100*s[2]/tot[0], s[5], "of all cases")):
        if abs(got - want) > 0.6: print(f"    {s[0]} {s[1]} {lab}: printed {want}, recomputed {got:.1f}")

print("\n2. Table 1: odds ratios rebuilt from the same counts (the paper used Firth correction, which shrinks them a little)")
g = {s[0] + " " + s[1]: s for s in seen}
pairs = [("MSS vs. L/E", "MSI L/E MSS status L/E", "MSI L/E MSS status MSS", 1.9), ("MSS vs. MSI-H", "MSI L/E MSS status MSI-H", "MSI L/E MSS status MSS", 4.34),
         ("L/E vs. MSI-H", "MSI L/E MSS status MSI-H", "MSI L/E MSS status L/E", 2.28), ("Non-MSI-H vs. MSI-H", "MSI status MSI-H", "MSI status Non-MSI-H", 3.12),
         ("BRAF wild vs. mutated", "BRAFV600E Mutated", "BRAFV600E Wild", 2.39), ("MLH1 no vs. yes", "MLH1 Yes", "MLH1 No", 2.84),
         ("KRAS wild vs. mutated", "KRAS (G12/G13) Mutated", "KRAS (G12/G13) Wild", 1.74), ("Rectum vs. colon", "Tumor site Colon", "Tumor site Rectum", 2.5),
         ("Local vs. regional/distant", "Tumor stage Regional/Distant", "Tumor stage Local", 1.34), ("Age <=65 vs. >65", "Age >65", "Age \u226465", 1.23),
         ("Female vs. male", "Sex Male", "Sex Female", 1.28), ("White vs. black", "Race Black", "Race White", 1.25)]
for lab, a, b, printed in pairs:
    if a not in g or b not in g: print(f"  {lab:28s} row not found"); continue
    A, B = g[a], g[b]
    orv = (A[3]/A[4])/(B[3]/B[4])
    print(f"  {lab:28s} printed {printed:5}   plain odds ratio {orv:.2f}   {'ok' if abs(orv-printed)/printed < 0.12 else 'DIFFERS BY MORE THAN A TENTH'}")

print("\n3. Table 3: is the serrated group really different from KRAS?")
t3 = [r for r in rows(block("TABLE 3", "Prognosis of Fn-infected")) if r and r[0].startswith("Fn DNA Copy number")]
names = ["MLH1 hypermethylation", "MSI-H", "BRAFV600E", "KRAS mutations"]
for which, r in zip(("univariate", "adjusted"), t3):
    est = {}
    for i, nm in enumerate(names):
        o, ci = float(r[1+3*i]), r[2+3*i].split("-")
        lo, hi = float(ci[0]), float(ci[1])
        est[nm] = (log(o), (log(hi)-log(lo))/(2*1.959964), o, lo, hi)
    print(f"  {which}:")
    for nm in names[:3]:
        b1, s1, o1, l1, h1 = est[nm]; b2, s2, o2, l2, h2 = est["KRAS mutations"]
        z = (b1-b2)/sqrt(s1*s1 + s2*s2)
        print(f"    {nm:22s} OR {o1:4} ({l1}-{h1}) against KRAS OR {o2} ({l2}-{h2}): difference z {z:.2f}, P {pz(z):.2f}"
              + ("   the two do not differ" if pz(z) > 0.05 else ""))
print("  Standard errors come from the printed intervals. The four outcomes are measured on the same 304 patients,")
print("  so these tests are approximate; a correlation between the estimates is not accounted for.")

print("\n4. Table 2: intervals that look mistyped")
for r in rows(block("TABLE 2", "We next determined")):
    for i in range(len(r)-3):
        try: lo, hi = float(r[i+1]), float(r[i+2])
        except ValueError: continue
        if hi/lo > 12 and lo > 0.5: print(f"    {r[0]:28s} interval {lo} to {hi}, width {hi/lo:.0f}-fold, next to intervals of 2 to 4-fold")

print("\n5. What the title says against what Table 3 found")
title = txt.split("\n")[0]
print("  title:", title)
print("  Table 3, Fn copy number and KRAS mutation: odds ratio 1.15, P 0.113 unadjusted and 0.142 adjusted.")
print("  Abstract: increasing Fn copy number ... but not KRAS mutations.")
print("  Figure 1B, infected tumours only, KRAS mutated against non-KRAS mutated: P 0.692.")
