"""Kim et al. 2021. Audit the public margins, plot geometry and event-time constraints.
Synthetic follow-up examples are feasibility witnesses, not patient records.
All data read from local files. Directory order is given in README.md.
"""

import sys, re, json, math
from pathlib import Path
from fractions import Fraction
from collections import Counter
import xml.etree.ElementTree as ET
from math import comb, prod, log, sqrt
import numpy as np
from scipy import stats
import fitz

source, registry, *forward = map(Path, sys.argv[1:])


def txt(e):
    return " ".join(" ".join(e.itertext()).split())


def table(doc, label):
    t = ET.parse(doc / "article.xml").find(f".//table-wrap[@id='{label}']")
    return [[txt(c) for c in r if c.tag in ("td", "th")] for r in t.findall(".//tr")]


def num(s):
    return int(re.search(r"\d+", s.replace(",", "")).group())


a, t, dead, cox = [table(source, "T" + str(i)) for i in range(1, 5)]
events = sorted([(int(x[5]), x[2], x[3], x[4], x[6]) for x in dead[1:]])
n = [int(s.split("=")[1].replace(",", "").replace(")", "")) for s in a[0][2:5]]
N = sum(n)
assert n == [1038, 56, 69] and N == 1280 - 6 - 79 - 32
print("Inclusion and exclusions", 1280, N, N / 1280, 117 / 1280)
print(
    "Stage sizes", n, "percent", [100 * i / N for i in n], "I+II", 100 * sum(n[:2]) / N
)
print(
    "Integer numerator for 97.6% of N",
    [j for j in range(N + 1) if 97.55 <= 100 * j / N < 97.65],
)
print(
    "Integer denominator for 1038 at 97.6%",
    [j for j in range(n[0], N + 1) if 97.55 <= 100 * n[0] / j < 97.65],
)
print("Male, positive, lesion counts, BM, fusion by stage")
for idx in [2, 3, 5, 6, 7, 8, 9]:
    r = a[idx]
    nums = [num(i) for i in r[2:5]]
    print(r[0], nums, sum(nums), num(r[1]), sum(nums) == num(r[1]))
male = np.array([num(x) for x in a[2][2:5]])
pos = np.array([num(x) for x in a[3][2:5]])
neg = np.array([239, 16, 33])  # Figure 1 (Stage I, II and advanced)
print("Missing infection tests", n - pos - neg)
print("Positive fractions", pos / (pos + neg), sum(pos) / sum(pos + neg), sum(pos) / N)
for group in [np.stack([male, n - male]), np.stack([pos, neg])]:
    print(
        "Pearson without correction",
        stats.chi2_contingency(group, correction=False)[:2],
    )
means = np.array([float(x.split(" ")[0]) for x in a[1][2:5]])
sd = np.array([float(x.split("(")[1][:-1]) for x in a[1][2:5]])
mean = np.average(means, weights=n)
within = ((np.array(n) - 1) * sd**2).sum()
between = ((means - mean) ** 2 * n).sum()
print(
    "Age from rounded summaries, sample SD and ANOVA",
    mean,
    sqrt((within + between) / (N - 1)),
    stats.f.sf(between / 2 / (within / (N - 3)), 2, N - 3),
)
tr = np.asarray([[num(s) for s in row[1:]] for row in t[1:]])
assert list(tr.sum(0)) == n
print("Treatment rows, counts, stage proportions")
for row, nums in zip(t[1:], tr):
    print(row[0], nums, nums.sum(), (100 * nums / n).round(3))
print(
    "Any eradication by stage",
    tr[[1, 2, 3, 7]].sum(0),
    "any chemotherapy",
    tr[[2, 4, 6, 7]].sum(0),
    "any radiotherapy",
    tr[[3, 5, 6, 7]].sum(0),
)
print(
    "Bone marrow involvement overall tested, advanced, positive share among all",
    30 / 529,
    30 / 69,
    30 / N,
)


# Stage-specific tested denominators for t(11;18) are absent. Enumerate solutions to
# 288 tested, observed 7,0,3, 3% (allow rounding to whole %), 0%, 8.8%, and P=.228.
def exact23(ns, hits):
    k = sum(hits)
    w0 = prod(comb(i, j) for i, j in zip(ns, hits))
    pr = 0
    for i in range(k + 1):
        for j in range(k + 1 - i):
            w = comb(ns[0], i) * comb(ns[1], j) * comb(ns[2], k - i - j)
            if w <= w0:
                pr += w
    return pr / comb(sum(ns), k)


found = []
tries = 0
for z in range(3, n[2] + 1):
    for y in range(1, n[1] + 1):
        x = 288 - z - y
        if not (2.5 <= 700 / x < 3.5 and 8.75 <= 300 / z < 8.85):
            continue
        tries += 1
        ns = np.array([x, y, z])
        obs = np.array([7, 0, 3])
        exact = exact23(ns.tolist(), obs.tolist())
        chi = stats.chi2_contingency([obs, ns - obs])[1]
        if any(0.2275 <= p < 0.2285 for p in [chi, exact]):
            found.append((ns.tolist(), exact, chi))
print(
    "Fusion candidate splits, compatible (denominators, exact P, Pearson P)",
    tries,
    found,
)
if len(found) == 1:
    ns = np.array(found[0][0])
    print(
        "conditional fraction tested per stage",
        ns / n,
        "Pearson P",
        stats.chi2_contingency([ns, n - ns])[1],
    )
print(
    "Fusion tested, untested, minimum and maximum prevalence if all other statuses unknown",
    288,
    N - 288,
    10 / N,
    (10 + N - 288) / N,
)
print("Event times", [x[0] for x in events])
print("Event causes", dict(Counter(x[4] for x in events)))
print(
    "Cross-classification stage / H. pylori / initial treatment",
    dict(Counter(x[1:4] for x in events)),
)


def times(test):
    return sorted(d for d, h, s, z, _ in events if test(h, s, z))


alltimes = times(lambda *_: True)
early = times(lambda h, s, z: s == "IE")
advanced = times(lambda h, s, z: s in ("III", "IV"))
hpminus = times(lambda h, s, z: h == "Negative")
hpplus = times(lambda h, s, z: h == "Positive")
erad = times(lambda h, s, z: z == "Eradication")


# A conventional KM multiplier at each death time. Group ties.
def km(size, death, censors=(), stop=120, details=False):
    before = 0
    pr = Fraction(1, 1)
    pairs = []
    for tm, d in sorted(Counter(death).items()):
        if tm > stop:
            break
        at = size - before - sum(k for u, k in censors if u < tm)
        assert at >= d
        pairs.append((tm, at, d))
        pr *= Fraction(at - d, at)
        before += d
    if details:
        print("time at-risk deaths", pairs)
    return 100 * float(pr)


print("10y maximum if censoring delayed until after 120 months")
for size, death in [
    (N, alltimes),
    (n[0], early),
    (n[2], advanced),
    (288, hpminus),
    (873, hpplus),
    (int(tr[1].sum()), erad),
]:
    print(size, death, km(size, death))


# For an observed follow-up median m at least ceil(n/2) intervals end by m.
# For Q3 use floor(3n/4), deliberately conservative under common definitions.
# Put needed censored subjects at the last allowable time. No delayed entry.
def cap(size, death, rules):
    cs = []
    for tm, must in rules:
        done = sum(k for _, k in cs) + sum(t <= tm for t in death)
        cs.append((tm, max(0, must - done)))
    return km(size, death, cs, details=True)


print("Table 1 maxima. Allow reported integer summaries up to an extra half month.")
for size, death, m, q in [
    (N, alltimes, 38, 62),
    (1038, early, 39, 61),
    (69, advanced, 42, 58),
]:
    print("median alone", cap(size, death, [(m + 0.5, (size + 1) // 2)]))
    print(
        "median and Q3",
        cap(size, death, [(m + 0.5, (size + 1) // 2), (q + 0.5, 3 * size // 4)]),
    )
print(
    "stage counts with follow-up <38.5 at most (medians round to 39,49,42, ordinary unrounded midpoint convention at boundary)",
    [s // 2 for s in n],
    "sum",
    sum(s // 2 for s in n),
    "pooled median rank",
    582,
)
print(
    "Upper reverse KM at Q3 if observed duration Q3=62, using at most ten deaths",
    1 - (3 * N // 4 - 10) / N,
)
print("Unadjusted complement for 10 known deaths", 100 * (N - 10) / N)
print(
    "Five deaths by month 120 at 99.5% would require starting n >=",
    math.ceil(5 / 0.0055),
)
# Alternative construction. No claim that these are actual risk sets.
# Censors before the last death at <=120 months all positive. Later censorings
# fill the middle rank to 102 months with the last observations at 211.
cs1 = [(1.5, 1), (32, 193)]
cs3 = [(31, 28)]
cs = cs1 + cs3
print("Hypothetical median-102 construction. Aggregate survival to month 120")
est = [
    km(N, alltimes, cs),
    km(n[0], early, cs1),
    km(56, []),
    km(n[2], advanced, cs3),
    km(873, hpplus, cs),
    km(288, hpminus),
]
print(est)
assert [round(x, 1) for x in est] == [99.1, 99.3, 100.0, 94.6, 99.5, 97.9]
# Count the sole post-120 death at 137 separately from late losses.
witness = alltimes + [m for m, q in cs for _ in range(q)] + [102] * 351 + [211] * 580
print(
    "Observed length and quantiles of witness",
    len(witness),
    np.percentile(witness, [0, 25, 50, 75, 100]),
)
assert len(witness) == N and np.median(witness) == 102
# Later review (PMID 39716946) attaches the advanced-stage figure to treated patients.
# Ascertain the literal chemotherapy option and a broader chemo-or-radiotherapy reading.
for label, inds in [
    ("initial CTx", [4]),
    ("any CTx", [2, 4, 6, 7]),
    ("any CTx or RTx", [2, 3, 4, 5, 6, 7]),
]:
    m = int(tr[inds, 2].sum())
    print(label, m, "max survival with all three advanced deaths", km(m, advanced))
print("minimum denominator for three deaths at a rounded 94.6%", math.ceil(3 / 0.0545))
print("Study follow-up summaries", a[-1][1:5])


def crude_stats(a, b, c, d):
    t = [[a, b - a], [c, d - c]]
    return [a, b, c, d, stats.fisher_exact(t).pvalue]


print(
    "Event count sensitivity checks. No time adjustment. Fisher P, probability ordering."
)
print("Stage III/IV vs I+II", crude_stats(3, 69, 7, 1094))
print("Stage III/IV vs I", crude_stats(3, 69, 7, 1038))
print("Negative vs positive", crude_stats(6, 288, 4, 873))
print("Negative vs positive in stage I", crude_stats(3, 239, 4, 799))
print("Negative vs positive in advanced", crude_stats(3, 33, 0, 36))


def exact_layers(groups):
    v = np.array([1], dtype=object)
    obs = 0
    for x, n, y, m in groups:
        obs += x
        k = x + y
        a = [comb(n, j) * comb(m, k - j) for j in range(k + 1)]
        v = np.convolve(v, np.array(a, dtype=object))
    return obs, sum(v[obs:]) / sum(v), sum(i for i in v if i <= v[obs]) / sum(v)


print(
    "Condition on stratum and death totals. Observed number, upper tail and probability-ordered two-sided"
)
print(
    "Infection negative, given stage",
    exact_layers([(3, 239, 4, 799), (0, 16, 0, 38), (3, 33, 0, 36)]),
)
print(
    "Advanced stage, given infection", exact_layers([(3, 33, 3, 255), (0, 36, 4, 837)])
)
# Wald checks. A displayed h and upper limit u imply se = log(u/h)/1.95996.
# Bound the p interval for rounding with h and u as independent boxes.
zcrit = stats.norm.ppf(0.975)


def interval(x):
    d = 0.5 * 10 ** (-len(x.split(".")[-1])) if "." in x else 0.5
    return float(x) - d, float(x) + d


def wald(h, u):
    return 2 * stats.norm.sf(abs(log(h)) * zcrit / log(u / h))


for row in cox[2:]:
    for j in (1, 3):
        if not row[j]:
            continue
        h, l, u = re.findall(r"[\d.]+", row[j])
        print(
            "Wald",
            row[0],
            j,
            "HR and CI",
            h,
            l,
            u,
            "implied lower",
            round(float(h) ** 2 / float(u), 7),
            "implied P",
            round(wald(float(h), float(u)), 6),
            "reported",
            row[j + 1],
        )
        if "11:18" in row[0]:
            vals = [wald(x, y) for x in interval(h) for y in interval(u)]
            print(
                "fusion bounds after rounding",
                min(vals),
                max(vals),
                "printed P rounding",
                interval(row[j + 1]),
            )


# Ordinary one-predictor Cox model with information-based Wald interval.
# Ten events in T3, four H. pylori positive. At fitted h, sum of q_i is 4.
# Observed information I = sum q_i*(1-q_i), so sum(q_i-.4)^2 = 2.4-I.
# If p_i is fraction positive at risk, p_i = q_i / (h + (1-h)*q_i).
def hr_bound(hr=(0.2275, 0.2285), upper=0.8115):
    h0, h1 = hr
    imin = (zcrit / log(upper / h0)) ** 2
    print("Minimum observed information, nine-event theoretical maximum", imin, 9 / 4)
    budget = 2.4 - imin
    # The difference between a tangent at q=.4 and p(q) is bounded by
    # (1-h)/(h+(1-h)*.4)^2 times (q-.4)^2 on 0 <= q <=1.
    expected = 4 / (0.4 + 0.6 * h1) - (1 - h0) / (0.4 + 0.6 * h0) ** 2 * budget
    print("Variance budget, lower bound on sum of expected positives", budget, expected)
    for delta in [0, 1 / 44]:
        # At the possible two-death tie one is positive and one negative. Before
        # that tie at least 3 negative subjects are present (51,91,95).
        # The Efron second fraction differs from the full fraction by
        # (p-.5)/(n-1) <= (.5-3/n)/(n-1) <= 1/44 for integer n >= 4.
        for k, obs in [(10, 4), (9, 3)]:
            # For the first nine events allow the omitted expectation to be 1.
            E = expected - delta - (10 - k)
            V = E * (1 - E / k)
            assert E > k / 2
            print(
                "tie allowance, events, minimum expected, maximum variance, maximum log-rank P",
                delta,
                k,
                E,
                V,
                2 * stats.norm.sf((E - obs) / sqrt(V)),
            )


hr_bound()
assert all((0.5 - 3 / i) / (i - 1) <= 1 / 44 + 1e-12 for i in range(4, 1164))
# Pixel checks use the embedded image pixels, zero based. Manual calibration from
# horizontal ticks. Red in panel 2B can be separated from both blue and green.
doc = fitz.open(source / "article.pdf")


def panel(page, width, height):
    (x,) = [v[0] for v in doc[page - 1].get_images() if v[2:4] == (width, height)]
    pix = fitz.Pixmap(doc, x)
    return (
        np.frombuffer(pix.samples, dtype=np.uint8)
        .reshape(height, width, 3)
        .astype(float)
        .transpose(2, 0, 1)
    )


def centers(ink, first, last, cut):
    yy = np.arange(first, last + 1)
    a = ink[yy].copy()
    a[a < cut] = 0
    return np.divide(
        yy @ a, a.sum(axis=0), out=np.full(a.shape[1], np.nan), where=a.sum(axis=0) > 0
    )


def split(centroid, lo, hi, mid):
    # This minimizes squared residuals between two fixed plateau heights.
    return lo + int(np.argmin(np.r_[0, np.nan_to_num(centroid[lo:hi] - mid).cumsum()]))


def bands(ctr, org, slope, windows):
    return [
        round(
            float(np.nanmedian(ctr[round(org + i * slope) : round(org + j * slope)])), 2
        )
        for i, j in windows
    ]


r, g, b = panel(5, 945, 612)
print("Figure 2b red. 0,200 month ticks at x~113,797 and y=35.4,513.4 for 1 and 0.")
for cut in [20, 34, 48]:
    center = centers(r - g, 38, 69, cut)
    levels = bands(
        center,
        113,
        3.42,
        [(1.5, 10), (13, 20), (22, 24), (27, 34), (37, 49), (53, 70), (90, 122)],
    )
    breaks = [split(center, 117, 342, mid) for mid in (47.5, 56.5)]
    print(
        cut,
        "red y levels",
        levels,
        "change pixels",
        breaks,
        "months",
        [(x - 113) / 3.42 for x in breaks],
    )
    print(
        "break ranges, axis centers ±2 px",
        [(round((x - 115) / 3.44, 2), round((x - 111) / 3.40, 2)) for x in breaks],
    )
    print(
        "exact time columns required by Table 3",
        [round(113 + 3.42 * x, 1) for x in advanced],
    )
print(
    "Advanced y predicted before month 12 and after month 51 given Table 3 and reported final percent",
    35.4,
    35.4 + 0.054 * 478,
)
# The first red plateau already appears by x=117. Assess the pooled line and
# both panels of Figure 3 descriptively. Neither hue nor ticks identify people.
r, g, b = panel(5, 945, 690)
windows = [(1, 10), (25, 34), (52, 85), (97, 119), (160, 195)]
print("month windows", windows)
print(
    "Figure 2a blue approximate y levels",
    bands(centers(b - g, 18, 56, 30), 123, 3.861, windows),
)
r, g, b = panel(6, 945, 575)
print(
    "Figure 3a blue approximate y levels",
    bands(centers(b - g, 18, 56, 30), 103, 3.273, windows),
)
r, g, b = panel(6, 1063, 578)
print(
    "Figure 3b blue approximate y levels",
    bands(centers(b - g, 18, 56, 30), 103.5, 3.292, windows),
)
for cut in [50, 60, 80]:
    c = centers(255 - b, 30, 51, cut)
    print(
        "Figure 3b dark trace, approximate breaks in months",
        cut,
        [round((split(c, 109, 345, mid) - 103.5) / 3.292, 2) for mid in [35, 39, 43]],
    )


# Check that the cited paper, PubMed identifier and journal pagination agree.
def references(folder, num_files):
    rec = {
        r.findtext(".//PMID"): r
        for i in range(1, num_files + 1)
        for r in ET.parse(folder / f"reference{i}.xml").findall(".//PubmedArticle")
    }

    def normalize(t):
        return "".join(c for c in t.lower() if c.isalnum())

    ids = []
    for i, r in enumerate(ET.parse(folder / "article.xml").findall(".//ref"), 1):
        no = r.findtext(".//pub-id[@pub-id-type='pmid']")
        if not no:
            continue
        ids.append(no)
        if no not in rec:
            print(i, "missing record", no)
            continue
        src = rec[no]
        p = src.findtext(".//MedlinePgn") or ""
        m = re.fullmatch(r"(\d+)-(\d+)", p)
        a = r.findtext(".//fpage")
        b = r.findtext(".//lpage")
        if m and a and b:
            x, y = m.groups()
            end = x[: max(0, len(x) - len(y))] + y
            if a != x or b != end:
                print("Pagination", i, no, a, b, p)
        d = r.findtext(".//pub-id[@pub-id-type='doi']")
        key = src.findtext(".//ArticleId[@IdType='doi']")
        if d and key and key.lower() != d.lower():
            print("DOI", i, no, d, key)
        if (
            r.find(".//article-title") is not None
            and src.find(".//ArticleTitle") is not None
        ):
            s = normalize(txt(r.find(".//article-title")))
            t = normalize(txt(src.find(".//ArticleTitle")))
            if min(len(s), len(t)) and (s not in t and t not in s):
                print("Title for manual check", i, no, s[:46], t[:46])
    print(
        "References with PMIDs, unique PMIDs, PubMed matches",
        len(ids),
        len(set(ids)),
        sum(no in rec for no in ids),
    )
    return rec


refs = references(source, 1)
print("Jeong 2020, registry five-year relative survival", table(registry, "T3")[-1])
print(
    "Citing papers. Reference IDs and matching strings at document level. Read the contexts separately."
)
for directory in forward:
    s = ET.parse(directory / "article.xml")
    ids = [
        e.get("id") for e in s.findall(".//ref") if "10.3389/fonc.2021.681689" in txt(e)
    ]
    text = txt(s.getroot())
    print(
        s.findtext(".//article-id[@pub-id-type='doi']"),
        ids,
        {v: text.count(v) for v in ["97.6%", "99.1%", "99.3%", "94.6%"] if v in text},
    )
    assert ids
    if s.findtext(".//article-id[@pub-id-type='pmid']") == "39716946":
        print(
            "Later wording in Korean",
            "항암 치료를 받은 stage III 및 IV 환자에서 94.6%" in text,
        )
        print(
            "Jointly cited PMIDs",
            [
                s.findtext(f".//ref[@id='ref{i}']//pub-id[@pub-id-type='pmid']")
                for i in [14, 71]
            ],
        )
for r in ET.parse(source / "forwardpairs.xml").findall(".//PubmedArticle"):
    print(
        "Secondary source",
        r.findtext(".//PMID"),
        r.findtext(".//Author/LastName"),
        r.findtext(".//JournalIssue/PubDate/Year"),
    )
reg = json.loads((source / "korea.json").read_text(encoding="utf-8"))
print(
    "Registry hits and entries with posted results",
    reg["totalCount"],
    sum(st.get("hasResults", False) for st in reg["studies"]),
)
