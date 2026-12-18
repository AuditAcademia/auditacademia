"""Solves the saturable-repair equations (6A, 6B) of Brenner et al. 1998 and compares them with the LQ form (Eq. 7).
Standard library only. Run: python lq_check.py   (about a minute)
"""
import math

LN2 = math.log(2)


class Model:
    """d, e1, e2, l1, l2 are delta, epsilon 1 and 2, lambda 1 and 2 in the paper."""

    def __init__(s, d=14.3, e1=0.016, e2=0.0, ratio=119.0, lam=2.0):
        s.d, s.e1, s.e2, s.lam = d, e1, e2, lam
        s.l2 = lam / ratio
        s.l1 = lam - s.l2
        s.a = s.l2 * d / lam                                        # Eq. A12
        s.b = d * d * s.l2 * s.l1 * (e1 - e2) / (2 * lam * lam)     # Eq. A12

    def zeta(s, sign=1):                                            # sign=-1 is Eq. A13 as printed
        return s.d * (s.l2 * s.e1 + sign * s.l1 * s.e2) / s.lam

    def acute(s, dose, sign=1):                                     # Eq. A13
        z = s.zeta(sign)
        return (s.a + 2 * s.b / z) * dose - 2 * s.b / z ** 2 * math.log(1 + z * dose) if 1 + z * dose > 0 else float("nan")

    def lethal(s, plan, finish=True):
        """Lethal lesions after everything has been repaired or fixed, by solving Eqs. 6A and 6B (Runge-Kutta)."""
        u = total = 0.0
        for kind, *v in plan:
            if kind == "acute":
                u += s.d * v[0]
                continue
            rate, hours = (v[0], v[1]) if kind == "rate" else (0.0, v[0])

            def f(x):
                m = s.l2 * x / (1 + s.e2 * x)
                return s.d * rate - s.l1 * x / (1 + s.e1 * x) - m, m

            n = max(20, int(hours * s.lam * 100))
            h = hours / n
            for _ in range(n):
                k1, m1 = f(u)
                k2, m2 = f(u + h / 2 * k1)
                k3, m3 = f(u + h / 2 * k2)
                k4, m4 = f(u + h * k3)
                u += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                total += h / 6 * (m1 + 2 * m2 + 2 * m3 + m4)
        return total + s.acute(u / s.d) if finish and u > 1e-12 else total

    def lq(s, plan):
        g, dose = g_dose2(plan, s.lam)
        return s.a * dose + s.b * g


def g_dose2(plan, lam):
    """G times dose squared, straight from Eq. 3, and the total dose."""
    left = q = dose = 0.0
    for kind, *v in plan:
        if kind == "acute":
            q += v[0] ** 2 + 2 * left * v[0]
            left += v[0]
            dose += v[0]
        elif kind == "wait":
            left *= math.exp(-lam * v[0])
        else:
            r, t = v
            e = math.exp(-lam * t)
            q += 2 * r * (left * (1 - e) / lam + r / lam * (t - (1 - e) / lam))
            left = left * e + r * (1 - e) / lam
            dose += r * t
    return q, dose


def solve(f, target, lo, hi):
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < target else (lo, mid)
    return (lo + hi) / 2


def with_ab(ab, half_life, ratio=119.0, share=0.0):
    """Same delta as the paper, epsilon 1 chosen to give the alpha/beta asked for; share is epsilon 2 / epsilon 1."""
    lam = LN2 / half_life
    l1 = lam - lam / ratio
    e1 = 2 * lam / (14.3 * l1 * ab * (1 - share))
    return Model(e1=e1, e2=e1 * share, ratio=ratio, lam=lam)


def low_rate(m, rate, rate0=0.55, dose0=35.0):
    """Dose at `rate` that matches dose0 at rate0: saturable repair, LQ, and the paper's percentage difference."""
    ref = [("rate", rate0, dose0 / rate0)]
    sr = solve(lambda x: m.lethal([("rate", rate, x / rate)]), m.lethal(ref), 3, 45)
    lq = solve(lambda x: m.lq([("rate", rate, x / rate)]), m.lq(ref), 3, 45)
    return sr, lq, 100 * (lq - sr) / lq


def fractions(n, dose, gap):
    plan = []
    for i in range(n):
        plan += [("acute", dose)] + ([("wait", gap)] if i < n - 1 else [])
    return plan


def external(m, n, gap):
    ref = fractions(35, 2, 24)
    sr = solve(lambda x: m.lethal(fractions(n, x, gap)), m.lethal(ref), 0.2, 30)
    lq = solve(lambda x: m.lq(fractions(n, x, gap)), m.lq(ref), 0.2, 30)
    return f"saturable {sr:.2f} Gy, LQ {lq:.2f} Gy, difference {100 * (lq - sr) / lq:+.1f}%"


paper = Model()
print("1. The paper's own parameter set")
print(f" alpha {paper.a:.4f}, beta {paper.b:.5f}, alpha/beta {paper.a / paper.b:.2f} Gy")
print(" Fig. 1, single dose, % difference in survival:", ", ".join(f"{d} Gy {100 * (1 - math.exp(paper.acute(d) - paper.lq([('acute', d)]))):.2f}" for d in (4, 6, 8, 10)))
print(" Fig. 2, daily 2 Gy, % difference in survival:", ", ".join(f"{n} fractions {100 * (1 - math.exp(paper.lethal(fractions(n, 2, 24)) - paper.lq(fractions(n, 2, 24)))):.2f}" for n in (10, 20, 35)))
print(" Fig. 3, low dose rate, % difference in dose:", ", ".join(f"{r} Gy/h {low_rate(paper, r)[2]:.2f}" for r in (0.8, 1.0, 1.2, 1.4, 1.5, 1.6)))

print("\n2. Late-responding tissue, p. 87: alpha/beta 3 Gy, half-time 1 h, 35 Gy at 0.55 Gy/h moved to 1.5 Gy/h. The paper says 4%")
late = with_ab(3, 1.0)
sr, lq, diff = low_rate(late, 1.5)
print(f" saturable {sr:.1f} Gy, LQ {lq:.1f} Gy, difference {diff:.0f}%")
made, most = 1.5 * late.d, late.l1 / late.e1
print(f" lesions made at 1.5 Gy/h: {made:.1f} per hour; most that can be repaired: {most:.1f} per hour")
print(f" the paper's own limit for this tissue (Eq. 9): well below {3 / 2 * late.l1:.2f} Gy/h; for its main set: {paper.a / paper.b / 2 * paper.l1:.2f} Gy/h")
print(f" only alpha/beta changed: {low_rate(with_ab(3, LN2 / 2), 1.5)[2]:.0f}%; only the half-time changed: {low_rate(with_ab(paper.a / paper.b, 1.0), 1.5)[2]:.0f}%; moved only to 0.6 Gy/h: {low_rate(late, 0.6)[2]:.0f}%")
print(" other choices the paper does not mention. (l1+l2)/l2:", ", ".join(f"{r} gives {low_rate(with_ab(3, 1.0, ratio=r), 1.5)[2]:.0f}%" for r in (6, 10, 30, 119, 1000)))
print(" e2/e1:", ", ".join(f"{s} gives {low_rate(with_ab(3, 1.0, share=s), 1.5)[2]:.0f}%" for s in (0.05, 0.1, 0.15, 0.25)))

print("\n3. External beam: dose per fraction that matches 35 daily fractions of 2 Gy")
for name, m in (("alpha/beta 8.8 Gy, 0.35 h", paper), ("alpha/beta 3 Gy, 1 h", late), ("alpha/beta 2 Gy, 3 h (the paper's 'extreme', p. 87)", with_ab(2, 3.0))):
    print(" " + name)
    for label, n, gap in (("20 daily", 20, 24), ("5 daily", 5, 24), ("60, 6 h apart", 60, 6)):
        print(f"   {label}: {external(m, n, gap)}")
print(" alpha/beta 3 Gy, 1 h, when the misrepair step saturates too")
for s in (0.05, 0.1):
    print(f"   e2/e1 = {s}, 20 daily: {external(with_ab(3, 1.0, share=s), 20, 24)}; 5 daily: {external(with_ab(3, 1.0, share=s), 5, 24)}")

print("\n4. Formulas as printed")
for n, gap in ((1, 24), (2, 24), (30, 24), (30, 1)):
    t = math.exp(-2 * gap)
    printed = 2 * t / (1 - t) * (n - (1 - t ** n) / (1 - t))
    q, dose = g_dose2(fractions(n, 1, gap), 2)
    print(f" Eq. 5, {n} fractions {gap} h apart: printed {printed:.3g}, from Eq. 3 {q / dose ** 2:.4f}, (n + printed)/n^2 {(n + printed) / n ** 2:.4f}")
m = Model(e2=0.008)
for d in (2, 5, 10):
    print(f" Eq. A13 with e2 = 0.008, {d} Gy: solving Eq. 6 {m.lethal([('acute', d), ('wait', 30)], finish=False):.4f}, with a plus in zeta {m.acute(d):.4f}, as printed with a minus {m.acute(d, -1):.4f}")
print(f" Eq. A14 (and 8): 3/(2 zeta) = {3 / (2 * paper.zeta()):.0f} Gy, but the right-hand side printed as its equal = {paper.a / paper.b * 3 * paper.l1 / (2 * paper.l2):.0f} Gy")

print("\n5. 'The perturbation series ... would converge to the true solution' (p. 89): U(t) half a repair time after a single dose, partial sums / true value")


def series(dose, orders=40, tau=0.5, steps=400):
    u, true = [paper.d * dose] + [0.0] * orders, paper.d * dose
    h = tau / paper.lam / steps

    def f(x):
        v = []
        for n in range(orders + 1):
            v.append(x[n] - paper.e1 * sum(v[k] * x[n - 1 - k] for k in range(n)))
        return [-paper.l1 * v[n] - paper.l2 * x[n] for n in range(orders + 1)]

    def g(x):
        return -paper.l1 * x / (1 + paper.e1 * x) - paper.l2 * x

    for _ in range(steps):
        k = f([x + h / 2 * y for x, y in zip(u, f(u))])
        u = [x + h * y for x, y in zip(u, k)]
        true += h * g(true + h / 2 * g(true))
    return ", ".join(f"order {n}: {sum(u[:n + 1]) / true:.4g}" for n in (1, 5, 10, 20, 40))


for d in (2, 5, 6, 8):
    print(f" {d} Gy: {series(d)}")
print(f" the series for survival after a single dose converges only below 1/zeta: {1 / paper.zeta():.0f} Gy with e2 = 0, {1 / Model(e2=0.004).zeta():.0f} Gy with e2 = e1/4, {1 / m.zeta():.1f} Gy with e2 = e1/2")

print("\n6. Why single doses agree and low dose rates do not: the first term the paper leaves out")
share = paper.l1 / paper.lam
print(f" with x = epsilon 1 times the LQ lesion number, relative error of the quadratic term: single dose {2 / 3 * (share - 1):+.4f} x, steady low dose rate {2 * share - 1:+.4f} x, ratio {(2 * share - 1) / (2 / 3 * (1 - share)):.0f}")
x = 0.02
dose, rate, hours = x / (paper.e1 * paper.d), x * paper.lam / (paper.e1 * paper.d), 400 / paper.lam
steady = [("rate", rate, hours)]
print(f" from the solver at x = 0.02: single dose {(paper.acute(dose) - paper.lq([('acute', dose)])) / (paper.b * dose ** 2) / x:+.4f} x, steady {(paper.lethal(steady) - paper.lq(steady)) / (paper.b * g_dose2(steady, paper.lam)[0]) / x:+.4f} x (the next term is still included)")

print("\n7. Slow repair: alpha/beta 3 Gy, half-time 1.5 h, 35 Gy at a constant rate")
slow = with_ab(3, 1.5)
print(f" the rate at which repair is full: {slow.l1 / (slow.e1 * slow.d):.2f} Gy/h; Eq. 9 gives {1.5 * slow.l1:.2f} Gy/h")
for rate in (0.55, 1.0):
    a, q = slow.e1 * slow.d * rate / slow.lam, slow.l2 / slow.lam
    y = (a - 1 + math.sqrt((1 - a) ** 2 + 4 * q * a)) / (2 * q)
    plan = [("rate", rate, 35 / rate)]
    print(f" {rate} Gy/h: lesions after unlimited time {y / (a + (1 - q) * a * a):.1f} times LQ; lethal lesions from the actual 35 Gy {slow.lethal(plan) / slow.lq(plan):.2f} times LQ")
print(" daily fractions with slower repair, 20 fractions to match 35 x 2 Gy:", "; ".join(f"half-time {t} h {external(with_ab(3, t), 20, 24)}" for t in (1.5, 6)))

print("\n8. Randomness between cells, single dose. Lesion numbers start as Poisson and each cell repairs or dies one lesion at a time")


def one_cell(m, dose):
    """-ln(survival) when survival means no lethal lesion in that cell."""
    mean = m.d * dose
    p, ok, alive = math.exp(-mean), 1.0, 0.0
    for k in range(int(mean + 12 * math.sqrt(mean) + 30)):
        alive += p * ok
        p *= mean / (k + 1)
        repair = m.l1 / (1 + m.e1 * (k + 1))
        ok *= repair / (repair + m.l2)
    return -math.log(alive)


for name, m in (("paper's values", paper), ("alpha/beta 3 Gy, 1 h", late)):
    for d in (2, 5, 10):
        exact = one_cell(m, d)
        same = solve(m.acute, exact, 0.1, 40)
        print(f" {name}, {d} Gy: averaged {m.acute(d):.4f}, cell by cell {exact:.4f}, the same as a {100 * (same - d) / d:+.1f}% change in dose")

print("\n9. 'It can be proved that the perturbation series ... would converge' (p. 89): two pulses of 5 Gy, 4.2125 min apart")
import cmath
f, a5, al = paper.l2 / paper.lam, paper.d * paper.e1, paper.a


def H(v):
    return v * (1 + f * v) ** round((1 - f) / f)


phi, eta = 5 * math.pi / 6, math.pi / 708
q = 119 * math.sin(eta) / math.sin(phi - eta) * cmath.exp(1j * phi)
tau = math.log(abs(H(q)) / abs(H(-1)))
gap = tau / paper.lam
print(f" the gap is chosen so that exp(-tau) H(q) = H(-1): {cmath.exp(-tau) * H(q):.10f} and {H(-1):.10f}; gap {gap * 60:.4f} min")


def residual(p, y):
    """scaled lesions left just before the second pulse, from H(y) = exp(-tau) H(p), by Newton from y"""
    w = math.exp(-tau) * H(p)
    for _ in range(100):
        step = (H(y) - w) / ((1 + y) * (1 + f * y) ** (round((1 - f) / f) - 1))
        y -= step
        if abs(step) < 1e-15:
            break
    return y


y = 0j
for i in range(1, 100001):
    y = residual(i / 100000 * q, y)
print(f" following the solution from s = 0 to s = {abs(q) / (a5 * 5):.4f}, where the derivative of H is 0: residual {y:.6f}")
print(f" so the series in s has a branch point inside |s| < 1 and diverges at s = 1, the model as published")


def total(s, y):
    p = s * a5 * 5
    return 2 * al * 5 / f - al * (1 - f) / (f * f * s * a5) * (cmath.log(1 + f * p) + cmath.log(1 + f * (y + p)) - cmath.log(1 + f * y))


plan = [("acute", 5), ("wait", gap), ("acute", 5)]
yr = residual(a5 * 5, a5 * 5 * math.exp(-tau)).real
print(f" lethal lesions at s = 1: closed form {total(1, yr).real:.8f}, solving Eq. 6 {paper.lethal(plan):.8f}, LQ (first order) {paper.lq(plan):.8f}")
r, m, coef = 0.85, 512, []
vals = []
for j in range(m):
    s, yy = r * cmath.exp(2j * math.pi * j / m), 0j
    for i in range(1, 301):
        yy = residual(s * i / 300 * a5 * 5, yy)
    vals.append(total(s, yy))
coef = [sum(v * cmath.exp(-2j * math.pi * j * k / m) for j, v in enumerate(vals)).real / m / r ** k for k in range(151)]
print(" partial sums of the series at s = 1:", ", ".join(f"order {k}: {sum(coef[:k + 1]):.4f}" for k in (1, 2, 20, 60, 100, 120, 150)))

print("\n10. Order of two unequal doses, 30 min apart. LQ cannot tell them apart (Eq. 10); the saturable model can")
for name, plan in (("4 Gy then 2 Gy", [("acute", 4), ("wait", 0.5), ("acute", 2)]), ("2 Gy then 4 Gy", [("acute", 2), ("wait", 0.5), ("acute", 4)])):
    print(f" {name}: surviving fraction LQ {100 * math.exp(-paper.lq(plan)):.3f}%, saturable {100 * math.exp(-paper.lethal(plan)):.3f}%")

print("\n11. How long the dose takes. 5 Gy delivered at a constant rate, % difference in survival as in Fig. 1")
for minutes in (1, 2, 10, 30):
    plan = [("rate", 5 / (minutes / 60), minutes / 60)]
    print(f" {minutes} min: {100 * (1 - math.exp(paper.lethal(plan) - paper.lq(plan))):+.3f}%")

print("\n12. The 2008 paper's example and its dose range (Brenner 2008, Semin Radiat Oncol 18:234, p. 237)")
one = 100 * (1 - math.exp(paper.acute(5) - paper.lq([("acute", 5)])))
ten = 100 * (1 - math.exp(10 * (paper.acute(5) - paper.lq([("acute", 5)]))))
print(f" one 5 Gy dose: {one:.3f}% (printed: about 0.18%); ten separated 5 Gy doses: {ten:.2f}% (printed: about 1.8%)")
for minutes in (10, 20, 30):
    plan = [("rate", 18 / (minutes / 60), minutes / 60)]
    lq = solve(lambda x: paper.lq([("acute", x)]), paper.lq(plan), 5, 25)
    sr = solve(paper.acute, paper.lethal(plan), 5, 25)
    print(f" 18 Gy over {minutes} min, matching instant dose: LQ {lq:.2f} Gy, saturable {sr:.2f} Gy, difference {100 * (lq - sr) / lq:+.1f}%")

print("\n13. The late-tissue 4% with alpha, beta and half-time all held fixed: raise epsilon 1 and epsilon 2 by the same amount")
for e1, e2 in ((0.047015, 0.0), (0.051015, 0.004), (0.055668, 0.008653)):
    m = Model(e1=e1, e2=e2, lam=LN2)
    print(f" epsilon 1 {e1}, epsilon 2 {e2}: alpha/beta {m.a / m.b:.2f} Gy, difference {low_rate(m, 1.5)[2]:.1f}%")
