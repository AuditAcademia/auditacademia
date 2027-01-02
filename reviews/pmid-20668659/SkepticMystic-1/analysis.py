"""Rebuild the pooled estimates of Holt-Lunstad et al. 2010 from its own Table 1.

Usage: python3 analysis.py PMC2910600.1.xml > output.txt
Needs numpy and scipy. Input is the PubMed Central XML (item m2 in review.json).
"""
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy import stats
from scipy.optimize import brentq

Z = 1.96


def table1(path):
    root = ET.parse(path).getroot()
    wrap = next(w for w in root.iter("table-wrap") if w.get("id", "").endswith("t001"))
    rows = {}
    for tr in wrap.iter("tr"):
        c = [" ".join("".join(x.itertext()).split()) for x in tr if x.tag in ("td", "th")]
        if c[0] == "Source":
            continue
        name = re.sub(r"\s*\[\d+\]", "", c[0])
        num = lambda s: float(s.replace("\u2212", "-").replace("\u2013", "-"))
        rows[name] = dict(n=int(c[1].replace(",", "")), cause=c[5], kind=c[6], metric=c[7], y=num(c[8]), s=num(c[9]))
    return rows


def from_or(o, lo, hi):
    return dict(y=np.log(o), s=(np.log(hi) - np.log(lo)) / (2 * Z))


# The only seven rows where the forest plots (Figures 3 to 5) print something other than Table 1.
FOREST = {
    "Berkman and Syme, 1979": (1.829, 1.390, 2.407),
    "Berkman et al., 2004": (4.998, 2.765, 9.033),
    "Brummet et al., 2005": (1.259, 1.076, 1.472),
    "Christensen et al., 1994": (3.511, 1.474, 8.367),
    "Cohen et al., 1987": (1.531, 0.852, 2.751),
    "Devins et al., 1990": (0.775, 0.372, 1.616),
    "Glass et al., 1999": (2.462, 1.961, 3.091),
}


def pool(rows):
    """DerSimonian-Laird random effects."""
    y = np.array([r["y"] for r in rows.values()])
    s = np.array([r["s"] for r in rows.values()])
    w, k = 1 / s**2, len(y)
    fixed = (w * y).sum() / w.sum()
    q = (w * (y - fixed) ** 2).sum()
    tau2 = max(0.0, (q - k + 1) / (w.sum() - (w**2).sum() / w.sum())) if k > 1 else 0.0
    v = 1 / (s**2 + tau2)
    m, se = (v * y).sum() / v.sum(), v.sum() ** -0.5
    half = stats.t.ppf(0.975, max(1, k - 2)) * (tau2 + se**2) ** 0.5
    return dict(k=k, m=m, lo=m - Z * se, hi=m + Z * se, q=q, i2=100 * max(0, (q - k + 1) / q) if q else 0, tau2=tau2, pi=(m - half, m + half))


def show(label, rows):
    r = pool(rows)
    print(f"{label:62s} k={r['k']:3d}  OR {np.exp(r['m']):.2f} ({np.exp(r['lo']):.2f} to {np.exp(r['hi']):.2f})  Q={r['q']:.0f} I2={r['i2']:.0f}% tau2={r['tau2']:.2f}")
    return r


def pick(rows, **kw):
    return {k: r for k, r in rows.items() if all(r[a] == b for a, b in kw.items())}


def drop(rows, *names):
    assert all(n in rows for n in names)
    return {k: r for k, r in rows.items() if k not in names}


def trim_fill(rows, missing):
    y = np.array([r["y"] for r in rows.values()])
    s = np.array([r["s"] for r in rows.values()])
    if missing == "right":
        y = -y
    o = np.argsort(y)
    y, s, n, k0 = y[o], s[o], len(y), 0
    for _ in range(100):
        m = pool({i: dict(y=a, s=b) for i, (a, b) in enumerate(zip(y[: n - k0], s[: n - k0]))})["m"]
        rank = stats.rankdata(abs(y - m))
        k = max(0, round((4 * rank[y > m].sum() - n * (n + 1)) / (2 * n - 1)))
        if k == k0:
            break
        k0 = k
    return k0


t1 = table1(sys.argv[1])
d = {k: dict(r) for k, r in t1.items()}
for name, v in FOREST.items():
    d[name].update(from_or(*v))

print("1. REBUILD")
show("Table 1 exactly as printed", t1)
allr = show("Table 1 with the seven forest plot values", d)
print("   paper: k=148 OR 1.50 (1.42 to 1.59), Q=790, I2=81%, tau2=0.07")
print(f"   95% prediction interval {np.exp(allr['pi'][0]):.2f} to {np.exp(allr['pi'][1]):.2f} (not in the paper)")
for kind, paper in (("Structural", "63 1.57 (1.46 to 1.70)"), ("Functional", "24 1.46 (1.28 to 1.66)"), ("Combined", "61 1.44 (1.32 to 1.58)")):
    show("  " + kind, pick(d, kind=kind))
    print("   paper:", paper)
loo = [np.exp(pool(drop(d, k))["m"]) for k in d]
print(f"   leaving out one study at a time: OR {min(loo):.2f} to {max(loo):.2f}")
print(f"   participants in Table 1: {sum(r['n'] for r in t1.values()):,}; the paper prints 308,849")
print("   rows by cause:", {c: len(pick(t1, cause=c)) for c in sorted({r['cause'] for r in t1.values()})})

print("\n2. ROWS WHERE TABLE 1 AND THE FOREST PLOTS DIFFER (lnOR, SE)")
for name in FOREST:
    print(f"   {name:28s} Table 1 {t1[name]['y']:6.3f} {t1[name]['s']:.2f}   forest plot {d[name]['y']:6.3f} {d[name]['s']:.2f}")

print("\n3. INPUTS CHECKED AGAINST THEIR SOURCES")
lehto = "Lehto et al., 2006"
a = {k: dict(r) for k, r in d.items()}
a[lehto]["y"] *= -1
show("Lehto 2006 with its published direction", a)
show("  Functional, as published", pick(d, kind="Functional"))
show("  Functional, Lehto direction corrected", pick(a, kind="Functional"))
show("  Functional, Lehto left out", drop(pick(d, kind="Functional"), lehto))
show("  Cancer mortality, as published", pick(d, cause="Cancer"))
can = show("  Cancer mortality, Lehto direction corrected", pick(a, cause="Cancer"))
print(f"     lower limit to three places {np.exp(can['lo']):.3f}, two-sided p = {2 * stats.norm.sf(can['m'] / ((can['hi'] - can['lo']) / (2 * Z))):.3f}")
b = drop(a, "La Cour et al., 2005", "Shmotkin et al., 2003", "Gellert et al., 1993")
show("+ two repeat samples and one support programme left out", b)
c = {k: dict(r) for k, r in b.items()}
c["Orth-Gomer and Johnson, 1987"].update(from_or(1.46, 1.25, 1.72))
c["Ceria et al., 2001"].update(from_or(1 / 0.52, 1 / 0.64, 1 / 0.43))
show("+ age-adjusted figures for Orth-Gomer 1987 and Ceria 2001", c)
show("    Structural only", pick(c, kind="Structural"))
seeman = "Seeman et al., 1993"
e = {k: dict(r) for k, r in c.items()}
e[seeman]["y"] = np.log(3.06)
show("+ Seeman 1993 at the top of its abstract's range (3.06)", e)
show("+ Seeman 1993 left out instead", drop(c, seeman))
dead = (0.157, 0.338)
odds = lambda p: p / (1 - p)
print(f"   Ceria 2001 crude OR from 15.7% and 33.8% dead: {odds(dead[1]) / odds(dead[0]):.2f}; entered {np.exp(d['Ceria et al., 2001']['y']):.2f}")

print("\n4. SMALL-STUDY CHECKS")
y = np.array([r["y"] for r in d.values()])
s = np.array([r["s"] for r in d.values()])
fit = stats.linregress(1 / s, y / s)
p = 2 * stats.t.sf(abs(fit.intercept / fit.intercept_stderr), len(y) - 2)
print(f"   Egger intercept {fit.intercept:.2f}, p = {p:.2f} (paper: p > 0.05)")
w = 1 / s**2
tau = stats.kendalltau((y - (w * y).sum() / w.sum()) / np.sqrt(s**2 - 1 / w.sum()), s**2)
print(f"   Begg rank test tau {tau.statistic:.2f}, p = {tau.pvalue:.4f} (not in the paper)")
print(f"   trim and fill: {trim_fill(d, 'left')} studies missing on the left (paper: none), {trim_fill(d, 'right')} on the right")
print(f"   Rosenthal fail-safe N: {(y / s).sum() ** 2 / 1.6449**2 - len(y):,.0f} (paper: 4,274, formula not named)")

print("\n5. WHAT AN ODDS RATIO OF 1.5 MEANS WITH 29% DEAD, TWO EQUAL GROUPS")


def split(ratio, died=0.29):
    surv = lambda weak: ratio * weak / (1 - weak + ratio * weak)
    weak = brentq(lambda x: (x + surv(x)) / 2 - (1 - died), 0.01, 0.99)
    return weak, surv(weak)


for ratio in (1.42, 1.50, 1.59, 1.30):
    weak, strong = split(ratio)
    print(f"   OR {ratio:.2f}: {100 * strong:.1f}% and {100 * weak:.1f}% alive, {100 * (strong - weak):.1f} points, survival ratio {strong / weak:.2f}, death ratio {(1 - weak) / (1 - strong):.2f}")
q1 = 2 * 0.29 / (1 + 1 / 1.5)
print(f"   if 1.5 is read as a ratio of death risks: {100 * (1 - q1 / 1.5):.1f}% and {100 * (1 - q1):.1f}% alive, survival ratio {(1 - q1 / 1.5) / (1 - q1):.2f}")

print("\n6. FIGURE 6 BARS, READ OFF THE IMAGE, AGAINST THE SOURCES (natural log)")
for label, bar, src, val in (
    ("Smoking under 15 a day", 0.53, "RR 1.47 men, 1.50 women", (np.log(1.47), np.log(1.50))),
    ("Quitting smoking, heart patients", 0.50, "RR 0.64", (-np.log(0.64),)),
    ("Alcohol, over 6 drinks", 0.31, "RR 1.37", (np.log(1.37),)),
    ("Physical activity", 0.22, "RR 0.80", (-np.log(0.80),)),
    ("BMI", 0.21, "RR 1.23", (np.log(1.23),)),
):
    print(f"   {label:34s} bar {bar:.2f}  source {src:24s} = {', '.join(f'{x:.2f}' for x in val)}")
rr, target = 1.48, np.exp(0.53)
base = (target - rr) / (rr * (target - 1))
print(f"   a risk ratio of {rr} becomes an odds ratio of {target:.2f} when {100 * base:.0f}% of non-smokers die")

print("\n7. TABLE 3, p FROM B / SE")
for label, B, se, printed in (("Constant", .535, .238, "0.02"), ("Living alone", -.265, .106, "0.013"), ("Complex measures", .255, .095, "0.007"), ("Statistically controlled", -.147, .058, "0.01"), ("Europe", .221, .134, "0.10"), ("North America", .057, .134, "0.69"), ("Initial health", -.103, .085, "0.23")):
    print(f"   {label:26s} {2 * stats.norm.sf(abs(B / se)):.3f} (printed {printed})")
print(f"   controlled against raw estimates: ratio {np.exp(-0.147):.2f}")

print("\n8. TABLE 4, DO THE SIX STRUCTURAL MEASURES DIFFER? (treats them as independent, which they are not)")
t4 = {"Living alone": (1.19, .99, 1.44), "Marital status": (1.33, 1.20, 1.48), "Social isolation": (1.40, 1.06, 1.86), "Social networks": (1.45, 1.32, 1.59), "Social integration": (1.52, 1.36, 1.69), "Complex measures": (1.91, 1.63, 2.23)}
q = pool({k: from_or(*v) for k, v in t4.items()})["q"]
print(f"   Q = {q:.1f} on 5 degrees of freedom, p = {stats.chi2.sf(q, 5):.3f}")
