"""Rebuild the numbers in Gautret et al. 2020 from its Supplementary Table 1.
Standard library only. See README.md for the input files. Usage:
  pdftotext -layout mmc1.pdf table.txt; pdftotext -layout preprint.pdf preprint.txt
  python3 rebuild.py table.txt preprint.txt
The tables are read from the downloaded PDFs and are not copied into this folder."""
import re, sys
from itertools import product
from math import comb, erfc, exp, gamma, pi, sqrt
from statistics import mean, median, stdev

DAYS = range(7)
def rows(path):
    """Data rows as cells. The preprint prints the patient number on some rows only, so it is dropped."""
    out = []
    for line in open(path, encoding="utf-8"):
        t = re.sub(r"\(D\d\)", "", line).split()
        i = next((i for i in (1, 2) if len(t) == 13 + i and t[i] in ("M", "F")), None)
        if i and t[i - 1].isdigit():
            out.append(t[i - 1:])
    return out

pts = []
for n, t in enumerate(rows(sys.argv[1]), 1):
    t = [str(n)] + t
    pts.append(dict(id=int(t[0]), age=int(t[1]), sex=t[2], status=t[3].replace("LTRI", "LRTI"),
                    onset=None if t[4] in ("-", "Unknown") else int(t[4]), hcq=t[5] == "Yes",
                    conc=None if t[6] == "-" else float(t[6]), azi=t[7] == "Yes", d=t[8:15]))
assert [p["id"] for p in pts] == list(range(1, 37)) and all(len(p["d"]) == 7 for p in pts)

def fisher(a, n, b, m):
    """Two-sided Fisher exact test, summing tables no more likely than the observed one."""
    k = a + b
    pr = lambda x: comb(n, x) * comb(m, k - x) / comb(n + m, k)
    return sum(pr(x) for x in range(max(0, k - m), min(n, k) + 1) if pr(x) <= pr(a) * (1 + 1e-9))

def pearson(groups):
    """Pearson chi-square without continuity correction; 2 or 3 groups."""
    N = sum(n for _, n in groups); K = sum(a for a, _ in groups); x = 0
    for a, n in groups:
        for o, e in ((a, n * K / N), (n - a, n * (N - K) / N)):
            x += (o - e) ** 2 / e
    return x, erfc(sqrt(x / 2)) if len(groups) == 2 else exp(-x / 2)

def exact3(g):
    """Fisher-Freeman-Halton exact test for three groups."""
    K = sum(a for a, _ in g); N = sum(n for _, n in g)
    pr = lambda v: comb(g[0][1], v[0]) * comb(g[1][1], v[1]) * comb(g[2][1], v[2]) / comb(N, K)
    o = pr([a for a, _ in g])
    return sum(pr(v) for v in product(*(range(n + 1) for _, n in g)) if sum(v) == K and pr(v) <= o * (1 + 1e-9))

def t_test(x, y):
    n, m = len(x), len(y); df = n + m - 2
    sp = sqrt(((n - 1) * stdev(x) ** 2 + (m - 1) * stdev(y) ** 2) / df)
    t = (mean(x) - mean(y)) / (sp * sqrt(1 / n + 1 / m))
    c = gamma((df + 1) / 2) / (sqrt(df * pi) * gamma(df / 2)); N = 20000; h = abs(t) / N
    f = lambda u: c * (1 + u * u / df) ** (-(df + 1) / 2)
    area = h / 3 * (f(0) + f(abs(t)) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, N)))
    return t, df, 1 - 2 * area

def newcombe(a, n, b, m, z=1.959964):
    def w(x, k):
        p = x / k; c = (p + z * z / (2 * k)) / (1 + z * z / k)
        h = z * sqrt(p * (1 - p) / k + z * z / (4 * k * k)) / (1 + z * z / k)
        return c - h, c + h
    d = a / n - b / m; l1, u1 = w(a, n); l2, u2 = w(b, m)
    return d, d - sqrt((a/n - l1) ** 2 + (u2 - b/m) ** 2), d + sqrt((u1 - a/n) ** 2 + (b/m - l2) ** 2)

def compare(label, a, n, b, m):
    d, lo, hi = newcombe(a, n, b, m)
    print(f"  {label}: {a}/{n} ({100*a/n:.1f}%) vs {b}/{m} ({100*b/m:.1f}%); diff {100*d:.1f} pp "
          f"[{100*lo:.1f}, {100*hi:.1f}]; Fisher p={fisher(a,n,b,m):.4f}; Pearson p={pearson([(a,n),(b,m)])[1]:.4f}")

C = [p for p in pts if not p["hcq"]]; H = [p for p in pts if p["hcq"]]
A = [p for p in H if p["azi"]]; O = [p for p in H if not p["azi"]]
neg = lambda g, d: sum(p["d"][d] == "NEG" for p in g)
ND = ("ND", "NF")

print("== Table 1 rebuilt")
for name, g in (("HCQ", H), ("control", C), ("all", pts)):
    on = [p["onset"] for p in g if p["onset"] is not None]
    print(f"  {name}: n={len(g)} age {mean(p['age'] for p in g):.1f} ± {stdev([p['age'] for p in g]):.1f}; "
          f"male {sum(p['sex']=='M' for p in g)}; " + ", ".join(f"{s} {sum(p['status']==s for p in g)}" for s in ("Asymptomatic", "URTI", "LRTI"))
          + f"; onset {mean(on):.1f} ± {stdev(on):.1f} (n={len(on)})")
for k in ("age", "onset"):
    x, y = ([p[k] for p in g if p[k] is not None] for g in (C, H))
    t, df, p = t_test(x, y); print(f"  {k}: t={t:.2f} df={df} p={p:.2f}")
print(f"  male p={pearson([(9,20),(6,16)])[1]:.2f}; HCQ concentration {mean(p['conc'] for p in H):.2f} ± {stdev([p['conc'] for p in H]):.2f}")
print("  controls younger than 18:", [(p["id"], p["age"]) for p in C if p["age"] < 18], "| treated younger than 18:", [p["id"] for p in H if p["age"] < 18])

c6 = [p["conc"] for p in H]
print(f"  HCQ concentration, printed as 0.46 ± 0.2 (N=20): median {median(c6):.2f}; HCQ alone {mean(p['conc'] for p in O):.2f}; HCQ+AZ {mean(p['conc'] for p in A):.2f}")
print("  treated aged 85 or over:", [(p["id"], p["age"]) for p in H if p["age"] >= 85], "| treated aged 12-17:", sum(p["age"] < 18 for p in H))

print("== Cells not tested, D0-D6")
for name, g in (("HCQ", H), ("control", C)):
    print(f"  {name}: {sum(c in ND for p in g for c in p['d'])} of {7*len(g)}; by day", [sum(p['d'][d] in ND for p in g) for d in DAYS])
print("  untested on D6:", [(p["id"], p["d"]) for p in pts if p["d"][6] in ND])
print("  controls with any Ct value:", [p["id"] for p in C if any(c.isdigit() for c in p["d"])])

print("== Tables 2 and 3: observed NEG cells, then patient 29 carried forward as NEG")
p29 = lambda d: d >= 5
for d in (3, 4, 5, 6):
    h, a, o, c = neg(H, d) + p29(d), neg(A, d), neg(O, d) + p29(d), neg(C, d)
    x3, p3 = pearson([(c, 16), (o, 14), (a, 6)])
    print(f" D{d}: observed NEG {neg(H,d)} + carried {int(p29(d))} = {h}/20, control {c}/16; three-group chi2={x3:.2f}, p={p3:.4f}; exact p={exact3([(c, 16), (o, 14), (a, 6)]):.4f}")
    compare("HCQ (all) vs control ", h, 20, c, 16)
    compare("HCQ+AZ vs HCQ alone  ", a, 6, o, 14)
    compare("HCQ alone vs control ", o, 14, c, 16)

print("== Day 6 sensitivity")
compare("as published                            ", 14, 20, 2, 16)
compare("patient 29 dropped (untested D5, D6)    ", 13, 19, 2, 16)
compare("patient 29 counted positive             ", 13, 20, 2, 16)
compare("6 removed patients counted not cleared  ", 14, 26, 2, 16)
compare("same, patient 29 also not cleared       ", 13, 26, 2, 16)
compare("2 removed who left PCR-negative cleared ", 16, 26, 2, 16)
ct = [p for p in C if any(c.isdigit() for c in p["d"])]
compare("controls with Ct values only            ", 14, 20, neg(ct, 6), len(ct))
ad = [p for p in C if p["age"] >= 18]
compare("adult controls only                     ", 14, 20, neg(ad, 6), len(ad))
hs = [p for p in H if p["status"] != "Asymptomatic"]; cs = [p for p in C if p["status"] != "Asymptomatic"]
compare("symptomatic only                        ", neg(hs, 6) + 1, len(hs), neg(cs, 6), len(cs))
nx = [[p for p in g if p["d"][1] != "NEG"] for g in (H, C)]
compare("not already NEG on D1                   ", neg(nx[0], 6) + 1, len(nx[0]), neg(nx[1], 6), len(nx[1]))

print("  If five controls had no day 6 test, as three published critiques describe for an earlier supplement:")
compare("  those five dropped                    ", 14, 20, 2, 11)
compare("  those five negative                   ", 14, 20, 7, 16)
print("== Day 6, azithromycin added against hydroxychloroquine alone")
compare("as published                            ", 6, 6, 8, 14)
compare("patient 29 dropped                      ", 6, 6, 7, 13)
compare("6 removed, all on HCQ alone, not cleared", 6, 6, 8, 20)
compare("same, but 1 of the 6 was on both drugs  ", 6, 7, 8, 19)
compare("same, but 2 of the 6 were on both drugs ", 6, 8, 8, 18)
print("== Registered time points: day 4 is the only one the paper reports")
compare("day 4                                   ", 12, 20, 4, 16)
compare("day 4, six removed counted not cleared  ", 12, 26, 4, 16)

print("== Claim: effect higher in URTI/LRTI than asymptomatic (data not shown)")
ha = [p for p in H if p["status"] == "Asymptomatic"]; ca = [p for p in C if p["status"] == "Asymptomatic"]
compare("treated: symptomatic vs asymptomatic    ", neg(hs, 6) + 1, len(hs), neg(ha, 6), len(ha))
compare("asymptomatic: HCQ vs control            ", neg(ha, 6), len(ha), neg(ca, 6), len(ca))
# Zelen's exact test that the odds ratio is the same in both strata, given all margins.
T = neg(hs, 6) + 1 + neg(ha, 6); ks = neg(hs, 6) + 1 + neg(cs, 6); ka = neg(ha, 6) + neg(ca, 6)
w = {}
for x in range(max(0, ks - len(cs)), min(len(hs), ks) + 1):
    y = T - x
    if max(0, ka - len(ca)) <= y <= min(len(ha), ka):
        w[x] = comb(len(hs), x) * comb(len(cs), ks - x) * comb(len(ha), y) * comb(len(ca), ka - y)
print(f"  Zelen interaction test: possible tables {len(w)}, p={sum(v for v in w.values() if v <= w[neg(hs,6)+1]) / sum(w.values()):.2f}")
for s in ("URTI", "LRTI"):
    hh = [p for p in H if p["status"] == s]; cc = [p for p in C if p["status"] == s]
    compare(f"{s}: HCQ vs control                    ", neg(hh, 6) + any(p["id"] == 29 for p in hh), len(hh), neg(cc, 6), len(cc))

print("== Clinical deterioration among everyone enrolled (text, section 3.1)")
compare("ICU transfer or death, HCQ vs control   ", 4, 26, 0, 16)

print("== Viral flips: NEG followed by a positive")
for p in pts:
    s = p["d"]; i = [d for d in DAYS if s[d] == "NEG" and any(x not in ND and x != "NEG" for x in s[d+1:])]
    if i: print(f"  patient {p['id']} ({'HCQ' if p['hcq'] else 'control'}): {s}")

if len(sys.argv) > 2:
    print("== Preprint table against published table")
    a, b = rows(sys.argv[2]), rows(sys.argv[1])
    diff = [(i + 1, x, y) for i, (r, q) in enumerate(zip(a, b)) for x, y in zip(r, q) if x != y]
    print(f"  rows {len(a)} and {len(b)}; cells that differ: {len(diff)}", diff)
