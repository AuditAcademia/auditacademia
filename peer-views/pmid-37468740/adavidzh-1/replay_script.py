"""Rebuild the published group comparisons and trace the change of denominator."""

from pathlib import Path
import re, sys, math, itertools as it, collections
from fractions import Fraction
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from bs4 import BeautifulSoup
import numpy as np
from scipy import stats as st
from scipy.stats.contingency import odds_ratio

base, later = map(Path, sys.argv[1:])


def table(path):
    x = BeautifulSoup((path / "article.xml").read_bytes(), "xml")
    return [
        [c.get_text(" ", strip=True) for c in row.select("th,td")]
        for row in x.select_one("table-wrap").select("tr")
    ]


def fisher(a, n, b, m):
    v = [[a, n - a], [b, m - b]]
    weights = {
        j: math.comb(n, j) * math.comb(m, a + b - j)
        for j in range(max(0, a + b - m), min(a + b, n) + 1)
    }
    denom = math.comb(n + m, a + b)
    assert sum(weights.values()) == denom
    two = sum(w for w in weights.values() if w <= weights[a]) / denom
    left = sum(w for j, w in weights.items() if j <= a) / denom
    assert abs(two - st.fisher_exact(v).pvalue) < 1e-10
    return two, left


def holm(d):
    high = 0
    out = {}
    for i, (pair, p) in enumerate(sorted(d.items(), key=lambda x: x[1])):
        high = max(high, min(1, (len(d) - i) * p))
        out[pair] = high
    return out


rows = table(base)
name = ["controls", "UC", "LGD", "HGD", "CAC", "sCRC"]
# Counts always (positive, total), first by diagnosis then by sex or age.
displayed = []
pairs = []
sex = np.zeros((6, 2, 2), int)
age = np.zeros((6, 5, 2), int)
both = np.zeros((6, 2, 5, 2), int)


def subrow(line):
    a, b = (int(e or 0) for e in line[4:6])
    return np.array([a, a + b])


names = ["<21", "21-40", "41-60", "61-80", ">80"]
for r in rows[3:-7]:
    if r[0]:
        i = len(pairs)
        assert r[0].startswith("Group " + str(i + 1))
        a, n = subrow(r)
        assert int(r[2]) == n
        pairs.append((int(a), int(n)))
        displayed.append(float(r[6]) / 100)
        continue
    if r[1]:
        s = ["Female", "Male"].index(r[1])
    j = names.index(re.sub(r"\s+", "", r[3]).replace("to", "-").replace("–", "-"))
    both[i, s, j] += subrow(r)
sex[1:] = both[1:].sum(axis=2)
age[1:] = both[1:].sum(axis=1)
# Margins for healthy controls by subtraction only. Joint age/sex unknown.
for v, rset in [(sex, rows[-7:-5]), (age, rows[-5:])]:
    v[0] = np.array(list(map(subrow, rset))) - v[1:].sum(axis=0)
    assert np.all(v >= 0) and np.array_equal(v.sum(axis=1), pairs)
a, n = map(int, np.sum(pairs, axis=0))
print(
    "All samples: Table 1 total row (n, positive, negative, percent)",
    *[rows[2][j] for j in (2, 4, 5, 6)],
)
print("Summed six rows", n, a, n - a, round(100 * a / n, 5))
print(
    "Diagnosis | events, total | 95% exact interval | female, male | age bands ascending"
)
for i, (a, n) in enumerate(pairs):
    ci = st.binomtest(a, n).proportion_ci()
    print(
        name[i], a, n, f"{ci.low:.5f} {ci.high:.5f}", sex[i].tolist(), age[i].tolist()
    )
assert pairs == [(0, 20), (1, 56), (1, 16), (5, 15), (15, 38), (18, 32)]
print(
    "All two-group contrasts | two-sided | one-sided lower in first | Holm across 15 | uncorrected Pearson"
)
pr = {p: fisher(*pairs[p[0]], *pairs[p[1]]) for p in it.combinations(range(6), 2)}
adj = holm({k: v[0] for k, v in pr.items()})
for (i, j), (p, left) in pr.items():
    a, n = pairs[i]
    b, m = pairs[j]
    v = [[a, n - a], [b, m - b]]
    print(
        name[i],
        name[j],
        f"{p:.9g} {left:.9g} {adj[i, j]:.9g} {st.chi2_contingency(v, correction=False).pvalue:.9g}",
    )
    if i == 2 and j in [3, 4]:
        print(
            "  conditional OR (second vs first), equal tails",
            odds_ratio(v[::-1]),
            odds_ratio(v[::-1]).confidence_interval(),
        )
        print(
            "  pooled Barnard, Boschloo",
            *(
                round(f(np.array(v).T).pvalue, 8)
                for f in (st.barnard_exact, st.boschloo_exact)
            ),
        )
        print(
            "  P if first +/-1, second +/-1",
            *[
                round(fisher(a + da, n, b + db, m)[0], 7)
                for da, db in [(-1, 0), (1, 0), (0, -1), (0, 1)]
            ],
        )
print(
    "LGD-HGD allocations: respective weights for 0 to 6 positives in LGD, denominator"
)
print([math.comb(16, k) * math.comb(15, 6 - k) for k in range(7)], math.comb(31, 6))
print("Two-sided Fisher across sex, overall and within disease")


def compare(v):
    a, n = map(int, v[0])
    b, m = map(int, v[1])
    print(f"{a}/{n} vs {b}/{m}  P={fisher(a, n, b, m)[0]:.9g}")


compare(sex.sum(axis=0))
compare(sex[2:].sum(axis=0))
for i in range(1, 6):
    print(name[i], end=" ")
    compare(sex[i])
for s in range(2):
    compare(sex[4:, s])
print("Alternative overall margins giving .206 (illustrations, not recovered records)")
compare([[22, 80], [18, 97]])
compare([[21, 79], [18, 98]])
for j in [2, 3]:
    print("Age", names[j], "LGD against HGD, CAC")
    for i in [3, 4]:
        compare(age[[2, i], j])


# Conditional score given all sample sizes and the positives within each stratum.
# Each unit has weight 1. All placements are equiprobable under exchangeability.
def score(strata):
    dist = {0: 1}
    mean = Fraction(0)
    obs = 0
    den = 1
    for cells in strata:
        counts, sizes = zip(*((int(a), int(n)) for a, n in cells))
        total = sum(counts)
        N = sum(sizes)
        if not N:
            continue
        obs += sum(i * v for i, v in enumerate(counts))
        mean += Fraction(total * sum(i * v for i, v in enumerate(sizes)), N)
        den *= math.comb(N, total)
        choices = {(0, 0): 1}
        for i, n in enumerate(sizes):
            z = collections.Counter()
            for (k, s), w in choices.items():
                for j in range(min(n, total - k) + 1):
                    z[k + j, s + i * j] += w * math.comb(n, j)
            choices = z
        nxt = collections.Counter()
        for (k, s), w in choices.items():
            if k == total:
                for a, b in dist.items():
                    nxt[a + s] += b * w
        dist = nxt
    assert sum(dist.values()) == den
    p = sum(w for k, w in dist.items() if k >= obs) / den
    tw = sum(w for k, w in dist.items() if abs(k - mean) >= abs(obs - mean)) / den
    print(
        f"observed={obs} expected={float(mean):.5f} right={p:.8g} absolute-distance={tw:.8g}"
    )


for start in [1, 2]:
    print(name[start], "through CAC. Unstratified, age and sex stratified, then both")
    score([pairs[start:5]])
    score(age[start:5].transpose((1, 0, 2)))
    score(sex[start:5].transpose((1, 0, 2)))
    score([both[start:5, s, j] for s in range(2) for j in range(5)])
print("Up to 40 vs older. All, LGD to sCRC, then conditional on diagnosis")
age2 = np.stack([age[:, :2].sum(1), age[:, 2:].sum(1)], axis=1)
print(age2.tolist())
compare(age2.sum(0))
compare(age2[2:].sum(0))
score(age2)

# PDF page 7, measure bar centerlines against the 0 and 100 ticks.
import fitz


def figs(folder):
    a = fitz.open(folder / "article.pdf")
    for r in a[6].get_images():
        w, h = r[2:4]
        pix = fitz.Pixmap(a, r[0])
        x = np.frombuffer(pix.samples, np.uint8).reshape(h, w)

        def spans(mask):
            p = np.where(np.diff(np.r_[0, mask, 0]))[0].reshape(-1, 2)
            return [(int(d), int(e - 1)) for d, e in p]

        yield h, x, spans


for h, x, sp in figs(base):
    for base_y, h100, xs, N in (
        [(431, 386, [198, 335, 472, 609, 746, 883], [n for a, n in pairs])]
        if h == 500
        else [
            (
                466,
                382,
                [172, 247, 396, 470, 620, 695, 843, 918],
                [11, 5, 9, 6, 25, 13, 12, 20],
            ),
            (
                1025.5,
                383,
                [172, 254, 396, 470, 620, 695, 843, 918],
                [5, 10, 4, 9, 19, 15, 8, 19],
            ),
        ]
    ):
        print(
            "Figure 3" if h == 500 else "Figure 4A" if base_y < 500 else "Figure 4B",
            "x, first dark pixel, percent, implied count, n, residual pixels from nearest whole count",
        )
        counts = []
        for col, n in zip(xs, N):
            assert x[int(base_y), col] < 220
            top = int(base_y)
            while top and x[top - 1, col] < 218:
                top -= 1
            # Correct approximately for the 2-pixel outline. Ignore the x axis itself.
            height = max(0, base_y - top - 1)
            y = height / h100
            count = round(n * y)
            counts.append(count)
            print(
                col,
                top,
                round(100 * y, 2),
                count,
                n,
                round(height - count * h100 / n, 2),
            )
        if h == 500:
            print(
                "sCRC top, measured minus expected pixel height at 18/32",
                round(height - 18 / 32 * h100, 2),
            )
            assert counts == [0, 1, 1, 5, 15, 17]
        elif base_y < 500:
            assert counts == sex[2:, ::-1, 0].flatten().tolist()
        else:
            assert counts == age[2:, 2:4, 0].flatten().tolist()


def normalize(s):
    return float(s.replace("±", "").replace(",", ".").strip())


doc = ET.fromstring(ZipFile(next(base.glob("*MOESM1*.docx"))).read("word/document.xml"))
tabs = doc.findall(".//{*}tbl")
S = [
    [["".join(c.itertext()) for c in r.findall("{*}tc")] for r in t.findall("{*}tr")]
    for t in tabs
]
assert len(S) == 5
print(
    "S1 ratios agreeing at the displayed precision",
    sum(
        abs(100 * normalize(a) / normalize(b) - normalize(c)) <= 0.05001
        for a, b, c in list(zip(*S[0][1:]))[1:]
    ),
    "of 9",
)
for k in [3, 4]:
    for col in list(zip(*S[k - 1]))[1:]:
        *v, u, s = map(normalize, col[1:])
        print(
            "S" + str(k),
            "mean difference (printed minus computed), SD difference using population then sample divisor",
            *(
                round(a, 5)
                for a in [u - np.mean(v), s - np.std(v), s - np.std(v, ddof=1)]
            ),
        )
for k in (2, 3):
    # First column in each row of the Word table spans multiple cells in summary rows.
    f = S[4]
    v = [normalize(r[k]) for r in f[2:8] if r[k]]
    weights = [p[1] for p in pairs] if k == 2 else [p[0] for p in pairs if p[0]]
    print(
        "S5",
        k - 1,
        "unweighted mean and population SD differences, sample-weighted mean and all-sample mean",
        round(normalize(f[8][k - 1]) - np.mean(v), 6),
        round(normalize(f[9][k - 1]) - np.std(v), 6),
        round(np.average(v, weights=weights), 6),
        normalize(f[10][k]),
    )
from scipy.stats import hypergeom, binom
from functools import lru_cache


@lru_cache(None)
def cuts(n, m):
    # For y in the second sample, reject if P(Y >= y | x+y) <= .05.
    # hypergeom.ppf gives smallest k with P(Y<=k)>=.95.
    t = np.arange(n + m + 1)
    k = hypergeom.ppf(0.95, n + m, t, m).astype(int)
    assert np.all(hypergeom.sf(k, n + m, t, m) <= 0.05 + 1e-12)
    assert np.all(hypergeom.sf(k - 1, n + m, t, m) >= 0.05 - 1e-12)
    xp = np.arange(n + 1)
    return np.argmax(
        np.c_[
            np.arange(m + 1) > k[xp[:, None] + np.arange(m + 1)],
            np.ones(n + 1, dtype=bool),
        ],
        axis=1,
    )


def power(n, m, p, q):
    return np.dot(binom.pmf(np.arange(n + 1), n, p), binom.sf(cuts(n, m) - 1, m, q))


print(
    "S2. Assumed equal n per arm. Printed n, shaded, power at n-1 and n, n-1 and n using displayed rates, power at actual unequal sizes. All powers assume the indicated positive fractions are the alternative."
)
for i, row in enumerate(tabs[1].findall("{*}tr")[1:], 1):
    for j, cell in enumerate(row.findall("{*}tc")[1 : i + 1]):
        sz = int(S[1][i][j + 1])
        gray = any("D9D9D9" in el.attrib.values() for el in cell.findall(".//{*}shd"))
        a, n = pairs[j]
        b, m = pairs[i]
        v = [
            power(sz - 1, sz - 1, a / n, b / m),
            power(sz, sz, a / n, b / m),
            power(sz - 1, sz - 1, displayed[j], displayed[i]),
            power(sz, sz, displayed[j], displayed[i]),
            power(n, m, a / n, b / m),
        ]
        print(name[j], name[i], sz, gray, *(round(item, 6) for item in v))
from scipy.special import expit
from scipy.stats import norm


def dl(data):
    v = np.array(data, dtype=float)
    n = v[:, 0]
    a = v[:, 1]
    b = n - a
    if min(a.min(), b.min()) == 0:
        mask = (a == 0) | (b == 0)
        a = a + mask * 0.5
        b = b + mask * 0.5
    y = np.log(a / b)
    V = 1 / a + 1 / b
    w = 1 / V
    df = len(a) - 1

    def fit(weight):
        mu = sum(y * weight) / sum(weight)
        se = sum(weight) ** -0.5
        return [
            *expit([mu, mu - 1.95996398454 * se, mu + 1.95996398454 * se]),
            mu / se,
            2 * norm.sf(abs(mu / se)),
        ]

    Q = sum(w * (y - np.average(y, weights=w)) ** 2)
    tau2 = max(0, (Q - df) / (sum(w) - sum(w * w) / sum(w)))
    return [
        sum(n),
        sum(v[:, 1]),
        *fit(w),
        Q,
        100 * max(0, (Q - df) / Q),
        tau2,
        *fit(1 / (V + tau2)),
    ]


t = table(later)[1:]
assert len(t) == 40
matches = [i for i, r in enumerate(t) if "Dregelies" in r[0]]
assert len(matches) == 1
k = matches[0]
v = [[int(r[3]), int(r[4])] for r in t]
assert v[k] == [177, 40]


def present(v):
    print(
        "Total n, positives, fixed estimate/CI/z/P, Q, I2, tau2, random estimate/CI/z/P"
    )
    out = dl(v)
    print(*(f"{item:.9g}" for item in out))
    print(
        "German N and positives",
        np.sum([x for x, r in zip(v, t) if r[2] == "Germany"], axis=0).tolist(),
    )
    return out[-5]


raw = present(v)
a, n = map(int, np.sum(pairs[4:], axis=0))
v[k] = [n, a]
change = present(v)
print(
    "Sameni et al. Table 1, isolated change in percentage points",
    round(100 * (change - raw), 6),
)
