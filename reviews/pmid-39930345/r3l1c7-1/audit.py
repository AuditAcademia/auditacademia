"""Read only local public tables. All calculations are independent of the synthesis software."""

from pathlib import Path
import sys, re, math, itertools, collections
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from bs4 import BeautifulSoup
from scipy import stats
import openpyxl
import fitz

# All other paths are read relative to the directory containing drev/.
base = Path(sys.argv[1]).resolve().parent


def article(name):
    return BeautifulSoup((base / name / "article.xml").read_bytes(), "xml")


def tables(nm):
    return [
        [
            [cell.get_text(" ", strip=True) for cell in r.select("th,td")]
            for r in t.select("tr")
        ]
        for t in article(nm).select("table-wrap")
    ]


def docrows(f):
    with ZipFile(f) as z:
        x = ET.fromstring(z.read("word/document.xml"))
    return [
        [
            ["".join(c.itertext()).strip() for c in r.findall("{*}tc")]
            for r in t.findall("{*}tr")
        ]
        for t in x.findall(".//{*}tbl")
    ]


def say(*numbers):
    return " ".join(f"{v:.8g}" for v in numbers)


import numpy as np
from scipy.special import expit, logit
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


cty = {
    "America": ["Brazil", "Canada", "USA"],
    "Europe": [
        "Italy",
        "Denmark",
        "Germany",
        "France",
        "Spain",
        "Ireland",
        "Sweden",
        "Greece",
        "Turkey",
    ],
    "Oceania": ["New Zealand", "Australia"],
}


def geog(c):
    return next((k for k, v in cty.items() if c in v), "Asia")


ts = tables("drev")


def samrows(idx):
    return [
        (int(re.search(r"\[\s*(\d+)", r[0])[1]), r[2], int(r[3]), int(r[4]), r)
        for r in ts[idx][1:]
    ]


def vs(a):
    return [(n, x) for id, c, n, x, *_ in a]


# My transcription of Figure 3 in plot order, reference numbers as keys.
# 0 indicates the final diamond. Values in units of 1/100 (A) and 1/10000 (B).
A = """50 43 29 58 -92 36
48 23 17 30 -626 0
12 39 31 47 -261 1
51 5 1 26 -297 0
37 62 52 71 240 2
41 67 41 85 127 21
45 14 7 26 -452 0
56 49 36 62 -14 89
46 37 27 49 -213 3
64 17 10 27 -503 0
43 58 49 67 172 8
47 51 44 59 32 75
39 47 38 56 -74 46
40 20 15 27 -750 0
54 29 21 39 -399 0
2 15 9 24 -559 0
31 45 32 60 -60 55
60 42 33 52 -165 10
67 23 17 29 -685 0
42 69 52 82 214 3
11 23 12 41 -276 1
53 68 52 80 217 3
3 62 47 74 159 11
52 70 54 82 246 1
5 44 35 54 -120 23
59 36 23 51 -183 7
66 23 18 30 -695 0
35 50 29 71 0 100
38 57 32 79 53 59
36 55 49 61 150 13
49 22 17 28 -741 0
55 29 26 34 -889 0
58 39 31 49 -225 2
44 24 14 37 -357 0
62 58 47 68 142 16
57 47 35 60 -40 69
61 15 9 24 -597 0
68 60 30 84 63 53
63 68 47 84 167 10
65 24 20 27 -1213 0
0 36 34 38 -1712 0"""
B = """69 3191 2330 4197 -34243 6
79 1888 1328 2614 -68222 0
75 5833 4559 7005 12849 1988
76 3548 2086 5344 -15926 1112
77 4706 3557 5887 -4848 6278
70 6667 3759 8691 11319 2577
81 7222 4810 8794 18158 694
71 2174 935 4280 -25339 113
11 6667 4835 8103 17897 735
53 4500 3050 6040 -6314 5278
64 1408 775 2424 -53003 0
80 2308 1663 3109 -57837 0
72 7500 6517 8279 45629 0
78 5354 4370 6310 7029 4821
54 3636 2751 4625 -26785 74
74 5542 5049 6024 21539 313
35 5500 3362 7468 4465 6553
2 3086 2179 4170 -33528 8
73 5135 3565 6679 1644 8694
50 2381 1332 3886 -32106 13
0 4420 4161 4683 -43026 0"""


def check_forest(rows, printed, scale):
    target = {
        int(a[0]): np.array(a[1:], int) / scale
        for a in (s.split() for s in printed.splitlines())
    }
    assert set(target) == {r[0] for r in rows} | {0}

    def calc(n, x):
        mu = logit(x / n)
        se = (1 / x + 1 / (n - x)) ** 0.5
        return [
            x / n,
            *expit([mu - 1.95996398454 * se, mu + 1.95996398454 * se]),
            mu / se,
            2 * norm.sf(abs(mu / se)),
        ]

    est = {r[0]: calc(r[2], r[3]) for r in rows}
    est[0] = dl(vs(rows))[2:7]
    assert (
        "random effects model"
        in article("drev").select("fig caption")[2].get_text(" ", strip=True).lower()
    )
    alternative = np.array(dl(vs(rows))[10:15])
    rd = abs(alternative - target[0]) * scale
    assert (rd > 0.500001).sum() == (3 if scale == 100 else 5)
    print(
        "Figure 3 summary | printed | fixed | random | fields inconsistent with captioned random model"
    )
    print(
        say(*target[0]),
        "|",
        say(*est[0]),
        "|",
        say(*alternative),
        "|",
        int((rd > 0.500001).sum()),
    )
    err = []
    for i, raw in target.items():
        dif = abs(est[i] - raw)
        if max(dif) * scale > 0.500001:
            err.append((i, np.round(est[i], 7), raw))
    print(
        "Figure 3 | comparisons of rate, CI, Z and P including fixed diamond",
        len(est) * 5,
        "rows with discrepancies",
        err,
    )
    return err


# Reference | screen | independent extraction note. All source locations are in the material list.
# K count traced, C replacement for the named endpoint, S scope or sampling differs, U unresolved.
review = """F 35 U | Figure 4 reports log-normalized counts by tissue and weight. No documented binary rule for 10 cases found.
F 36 K | Results on 256 colorectal cancers report 140 detections.
F 37 K | Table 1. The 61 positive and 37 negative biopsies sum to 98. Invasive signal is the endpoint.
F 38 K | Figure 1B and text report 8 of 14 cancer samples, distinct from saliva.
F 39 K | Results give 54 of 116 in carcinoma and 60 in at least one of three tissues.
F 12 K | Results give 54 of 139 on the digital test. Methods link the series to reference 48 in this synthesis.
F 40 C | Tables 3 and 5 count 37 strong and 60 weak signals. Replace 184 enrolled by 97 evaluated.
F 41 S | Table 1 has two positive groups of five and a negative group of five. The composition is explicit. Prevalence sampling remains unclear.
F 42 K | Results give 24 of 35 in the cancer group and 11 of 45 in the comparison.
F 43 U | Table 2 gives 58.3% sensitivity for a bacterial assay. Methods and Figure 1C discuss two species. A 63-person single-species count remains unverified.
F 44 U | Supplemental workbook, species row 258. All 51 tumor fractions exceed zero. A decision rule selecting 12 is missing.
F 31 U | Abstract describes 46 cancers among 500. A species-specific analysis of 44 could be a subset. The exact row remains unverified.
F 45 U | Tables 4 to 7 report composition and differences in abundance. Could not trace seven positive people.
F 46 K | Abstract gives 26 of 70 in cancer. The 100 colitis patients are a separate group.
F 47 K | Results give 31 of 58 and 50 of 100 in separate specimen groups. Methods describe 158 patients.
F 48 K | Results give 35 of 152 in frozen tissue. The same series has 8 of 139 in fixed tissue. See reference 12.
F 49 S | Abstract includes 118 adenomas among 200 neoplasms. Only 82 were cancers. No substitute numerator assumed.
F 50 K | Screening results report 18 of 42 and seven positive for both species.
F 51 S | Tables 3 and 4 contain 24 lesions in 22 neoplasia cases. Most are adenomas. The single mucosal detection was in a polyp.
F 52 K | Results give 70% of 40 cancer samples.
F 5 K | Table 2. 28 high plus 16 low and 56 negative.
F 53 S | Table 3 calls 27 of 40 Fusobacterium spp. A species-specific interpretation needs clarification.
F 54 K | Figure 1a and the colored result cells in the first workbook agree on 29 of 99.
F 55 S | Figure S1 includes 212 healthy subjects among 499. The two cancer-stage columns sum to 180. Table S1 gives 147 positives among the healthy subjects.
F 56 S | Table 2 lists 60 cancer patients and 42 controls. The 51-person denominator and 25 positives remain unexplained.
F 3 U | Results report a mean of 29.16 and SD of 3.31 among 47. I could not verify 29 as a count.
F 57 K | Table 1 gives 27 of 57. The primary-care participants form a separate group.
F 11 K | Results describe seven positives among 30 cancers, four among the paired tissue samples.
F 58 K | Table 1 has 44 positives and 68 negatives.
F 2 C | Table 2 and patient supplement. 12 is the control count. Replace 12 with 57 of 81 cancers.
F 59 U | Bibliographic record and index abstract only. The quoted 15 of 42 could not be confirmed.
F 60 K | Results give 44 of 105 in stool. Table 1 assigns 75 participants to Germany and 30 to Utah.
F 61 S | Cited source is a 2014 narrative review. A separate 2024 study in Spain has 93 cases and 30 controls. No reassignment assumed.
F 62 U | Abstract confirms 83 cancers and distinguishes tumor and adjacent tissue. The exact 48 requires a source table.
F 63 C | Table 2 gives 13 positive abnormal tissues from 15 tested cancer cases, among 22 cases enrolled.
F 64 U | Figure 2 and Table S1 document relative abundance and 71 cancer patients. The count of 12 needs a binary calling rule.
F 65 S | ORIEN Methods and Table 1 identify 141 patients by radiotherapy exposure. No corresponding positive count among 595 verified.
F 66 S | Table 1 includes 25 cancers among 192 noncontrols. Matched tissue was available for a subset of 45. Antibodies are a separate endpoint.
F 67 C | Table 1 and Discussion give 33 of 70 cancers. The full series includes 107 controls, colitis cases or dysplasias.
F 68 U | Supplementary Tables S1 and S3 show ranges and medians for ten tumors. The count of six needs a detection definition.
B 50 K | Screening results give 10 of 42 and seven positive for both species.
B 69 S | Table 1 gives 30 of 94 for the toxin marker. The broader species endpoint is different.
B 70 U | Table 1 gives 12 cancer cases in a Singapore study. 25.8 is body mass index. Mean age is 63.8. Eight detections remain unverified.
B 71 U | Abstract alone cannot establish the stated 5 of 23 in the clinical sample.
B 64 U | Figure 2 and Table S1 give abundance and group sizes. The threshold yielding ten positives remains unclear.
B 72 U | Figure 2F reports relative abundance. A binary count of 69 in 92 remains unverified.
B 54 K | Figure 1a and the first workbook give 36 of 99.
B 73 K | Results on tissue detection give 19 positive tumors of 37.
B 2 C | Table 2 gives 50 of 81 for the species and 25 of 81 for the toxin-positive subset. Use 50 for the species.
B 74 K | Table 2 has 220 of 397 for the species marker measured in blood. Its meaning differs from colon tissue.
B 75 K | Table 1 shows 35 of 60 in the species row. The toxin subset is separate.
B 76 S | Table 2 shows 11 toxin-positive isolates among 36 isolates from the cancer group with 31 biopsies. A patient count needs deduplication.
B 77 C | Table 3 gives 15 species-positive cancers of 26. The 32 of 68 refer to the toxin marker across all lesions.
B 11 K | Results report 20 of 30 positive tumors and 18 positive adjacent samples.
B 53 S | Table 3 gives 18 of 40 for the toxin-positive subset.
B 35 U | Figure 4 shows normalized counts in 20 cancers. The threshold for selecting 11 is unverified.
B 78 S | Results identify 53 of 99 as F. nucleatum positive. I found no corresponding B. fragilis analysis in the article or four supplemental figures.
B 79 U | Abstract limits the 143 patients to those tested after a surgical leak. The species count needs the source table.
B 80 S | Table 1 gives 44 colorectal, 46 gastric and 40 esophageal cancers in China. The row uses all 130 and lists Korea.
B 81 C | Table 3 gives 77.8% of 18, which requires 14. The synthesis uses 13."""
screen = {}
for line in review.splitlines():
    head, why = line.split(" | ")
    group, ref, flag = head.split()
    key = (group, int(ref))
    assert key not in screen
    screen[key] = (flag, why)


def meta(v):
    return np.array(dl(v), float)


def infer(v):
    a = meta(v)
    return (
        "k=%d n=%d events=%d random [95%% CI] " % (len(v), a[0], a[1])
        + say(*a[10:13])
        + " I2 "
        + say(a[8])
    )


def bias(v):
    n, a = np.array(v).T
    y = logit(a / n)
    V = 1 / a + 1 / (n - a)
    sd = V**0.5
    reg = stats.linregress(1 / sd, y / sd)
    p = 2 * stats.t.sf(abs(reg.intercept / reg.intercept_stderr), len(y) - 2)
    adj = (y - np.average(y, weights=1 / V)) / (V - 1 / sum(1 / V)) ** 0.5
    tau = stats.kendalltau(adj, V, method="asymptotic")
    print(
        "Egger intercept and two-sided P, Begg adjusted Kendall tau and two-sided P:",
        say(reg.intercept, p, tau.statistic, tau.pvalue),
    )


def bounds(rows):
    # Study-specific Fréchet bounds on positive men. Vary the overlap, preserving every printed margin.
    ok = []
    wrong = []
    missing = []
    tot = np.zeros(2, int)
    for ref, c, n, a, r in rows:
        if not all(i.isdigit() for i in r[5:7]):
            missing.append(ref)
            continue
        m, f = map(int, r[5:7])
        tot += [m, f]
        if m + f != n:
            wrong.append((ref, m + f, n))
            continue
        ok.append((a, m, f, max(0, a - f), min(a, m)))
    a, m, f, low, high = map(int, np.sum(ok, axis=0))
    print(
        "All numeric male, female columns", tot.tolist(), "ratio", say(tot[0] / tot[1])
    )
    print("Missing sex data", missing, "mismatches (ref, sum, N)", wrong)
    print(
        "Internally adding rows",
        len(ok),
        "positive, men, women",
        a,
        m,
        f,
        "positive men bounds",
        low,
        high,
    )
    for x in [low, high]:
        print("  possible male and female rates", say(x / m, (a - x) / f))


def incidence(rows):
    print(
        "Continent | studies, N, positives, fixed, low, high, Z, P, Q, I2, tau2, random, low, high, Z, P"
    )
    results = {}
    for region in ["All", "Asia", "Europe", "America", "Oceania"]:
        t = [r for r in rows if region == "All" or geog(r[1]) == region]
        v = vs(t)
        if len(t) > 1:
            results[region] = meta(v)
            print(region, len(t), say(*results[region]))
        if region == "All":
            continue
        for country in sorted(set(r[1] for r in t)):
            n, a = np.sum(vs(r for r in t if r[1] == country), axis=0)
            print(
                "  ",
                country,
                a,
                n,
                "positive share vs own fraction",
                say(a / sum(x for _, x in v), a / n),
            )
    a = meta(vs(rows))
    print("Approximate 95% prediction interval, t(k-2), normal random logit model")
    mu = logit(a[10])
    se = (logit(a[12]) - mu) / norm.ppf(0.975)
    print(
        say(
            *expit(
                mu
                + np.array([-1, 1])
                * stats.t.ppf(0.975, len(rows) - 2)
                * np.sqrt(a[9] + se**2)
            )
        )
    )
    return results


def changes(group, rows):
    g = group
    repl = (
        {
            "F": {2: (81, 57), 40: (97, 37), 63: (15, 13), 67: (70, 33)},
            "B": {2: (81, 50), 77: (26, 15), 81: (18, 14)},
        }
    )[group]
    assert set(repl) == {
        k for (gr, k), (f, _) in screen.items() if gr == g and f == "C"
    }
    mod = lambda r: repl.get(r[0], r[2:4])
    orig = vs(rows)
    print("Single-row substitutions")
    for ref in repl:
        print(
            ref,
            mod(next(r for r in rows if r[0] == ref)),
            infer([mod(r) if r[0] == ref else r[2:4] for r in rows]),
        )
    joint = list(map(mod, rows))
    print("Joint substitutions only", infer(joint))
    print("All subsets of substitutions, random estimate")
    for size in range(len(repl) + 1):
        for ids in itertools.combinations(repl, size):
            print(ids, say(meta([mod(r) if r[0] in ids else r[2:4] for r in rows])[10]))
    print(
        "Joint substitutions, then exclude scope and sampling differences",
        infer([mod(r) for r in rows if screen[g, r[0]][0] != "S"]),
    )
    print(
        "Restrict to traced or replaced rows",
        infer([mod(r) for r in rows if screen[g, r[0]][0] in "KC"]),
    )
    print("Leave one out | reference, random estimate")
    deletions = {r[0]: meta(orig[:i] + orig[i + 1 :])[10] for i, r in enumerate(rows)}
    print(" ".join(str(k) + "=" + say(x) for k, x in deletions.items()))
    print("Leave-one-out range", say(min(deletions.values()), max(deletions.values())))
    if group == "F":
        for drop in [12, 48, 55, 65]:
            print(
                "Substitutions, omit",
                drop,
                infer([mod(r) for r in rows if r[0] != drop]),
            )
        print(
            "No published substitute for Narii. Sensitivity only, 0 through 180 positive of 180, other rows as printed. The two boundaries use the half-cell convention."
        )
        run = [
            (meta([(180, h) if r[0] == 55 else r[2:4] for r in rows])[10], h)
            for h in range(181)
        ]
        print("range min, max at counts", min(run), max(run))
    else:
        print(
            "Substitutions, omit reference 78",
            infer([mod(r) for r in rows if r[0] != 78]),
        )


def conduct():
    print("Selection", 762 + 989 + 1564, 3315 - 1572, 1743 - 1342, 401 - 330)
    refs = {}
    figures = {
        ("F", "All"): [
            40,
            0.360,
            0.345,
            0.375,
            -17.121,
            398.205,
            90.206,
            0.430,
            0.389,
            0.337,
            0.443,
            -3.952,
        ],
        ("B", "All"): [
            20,
            0.442,
            0.416,
            0.468,
            -4.303,
            175.228,
            89.157,
            0.519,
            0.425,
            0.344,
            0.511,
            -1.706,
        ],
        ("F", "Asia"): [
            24,
            0.413,
            0.393,
            0.434,
            -8.089,
            238.641,
            90.362,
            0.442,
            0.434,
            0.365,
            0.506,
            -1.791,
        ],
        ("F", "Europe"): [
            10,
            0.289,
            0.258,
            0.322,
            -11.277,
            57.094,
            84.237,
            0.360,
            0.328,
            0.243,
            0.427,
            -3.319,
        ],
        ("F", "America"): [
            4,
            0.260,
            0.232,
            0.290,
            -13.574,
            17.732,
            83.081,
            0.165,
            0.259,
            0.177,
            0.361,
            -4.290,
        ],
        ("B", "Europe"): [
            5,
            0.494,
            0.454,
            0.533,
            -0.319,
            23.180,
            82.744,
            0.230,
            0.450,
            0.336,
            0.570,
            -0.814,
        ],
        ("B", "Asia"): [
            13,
            0.421,
            0.384,
            0.459,
            -4.039,
            132.113,
            90.917,
            0.835,
            0.442,
            0.318,
            0.574,
            -0.858,
        ],
    }
    for idx, group in enumerate("FB"):
        rows = samrows(idx)
        print("\n", group, "reference | country | numerator/N | status | source check")
        refs[group] = {r[0]: r[2:4] for r in rows}
        assert len(refs[group]) == len(rows)
        for ref, c, n, a, r in rows:
            print(ref, c, f"{a}/{n}", *screen[group, ref], sep=" | ")
        print(collections.Counter(screen[group, ref][0] for ref in refs[group]))
        out = incidence(rows)
        for (g, k), target in figures.items():
            if g != group:
                continue
            n = sum(geog(r[1]) == k or k == "All" for r in rows)
            fitted = np.r_[n, out[k][[2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13]]]
            assert max(abs(fitted - target)) < 0.000501, (k, fitted)
            print("Summary matches at displayed precision", group, k)
        assert not check_forest(rows, *[(A, 100), (B, 10000)][idx])
        bias(vs(rows))
        bounds(rows)
        changes(group, rows)
        ages = [
            (float(t[7].split("±")[0]), n)
            for _, _, n, _, t in rows
            if re.match(r"^\d", t[7])
        ]
        print(
            "Reported numeric age rows, simple and nominal-N-weighted mean of printed values",
            len(ages),
            say(
                np.mean([r[0] for r in ages]),
                np.average(a=[x for x, n in ages], weights=[n for x, n in ages]),
            ),
        )
    assert len(screen) == sum(map(len, refs.values()))
    overlap = sorted(refs["F"].keys() & refs["B"].keys())
    print(
        "Shared references", overlap, "unique", len(refs["F"].keys() | refs["B"].keys())
    )
    print("Possible counts of both organisms under common-patient assumption")
    for r in overlap:
        n, a = refs["F"][r]
        m, b = refs["B"][r]
        assert n == m
        print(r, n, a, b, max(0, a + b - n), min(a, b))
    print("Repeated N", sum(refs["F"][r][0] for r in overlap))
    print("Table 3 | case papers, total participants, positives by organism")
    print(
        len(ts[2]) - 1,
        sum(int(r[3]) for r in ts[2][1:]),
        [
            sum(int(re.match(r"\d+", r[c])[0]) for r in ts[2][1:] if r[c] != "NR")
            for c in (4, 5)
        ],
    )
    print(
        "Table 4 | diagnosis/source, printed studies, events, percent of combined 5908 rows"
    )
    for r in ts[3][1:]:
        print(*r[-4:-1], say(int(r[-2]) / 5908 * 100))
    print(
        "Listed sources studies and entries",
        sum(int(r[-3]) for r in ts[3][-3:]),
        sum(int(r[-2]) for r in ts[3][-3:]),
    )
    print("Figure 5 visual bar counts", 17, 37, 2, 3, "sum", sum([17, 37, 2, 3]))


conduct()


def num(s):
    return int(re.search(r"\d+", s).group())


def compare(a, n, b, m):
    print(
        a,
        n,
        b,
        m,
        "difference, two-sided Fisher P",
        say(a / n - b / m, stats.fisher_exact([[a, n - a], [b, m - b]]).pvalue),
    )


def french():
    a = docrows(base / "sam2/Table_1.docx")[0][1:]
    assert len(a) == 129 and len(set(r[0] for r in a)) == 129
    h = tables("sam2")[1]
    assert [r[0] for r in h[5:8]] == ["FN", "BF", "ETBF"]
    print("Reference 2, reported controls and cancers by marker")
    for r in h[5:8]:
        print(r[0], num(r[3]), num(r[7]))
    print("Group | n, male, FN, ETBF, both")
    for lab in ["Control", "CRA", "CRC I/II", "CRC III", "CRC IV", "CRC"]:
        d = [r for r in a if r[1].startswith(lab)]
        if lab == "CRC":
            crc = d
        print(
            lab,
            len(d),
            sum(r[2] == "M" for r in d),
            *[
                sum(all(r[i] == "+" for i in ix) for r in d)
                for ix in [[7], [8], [7, 8]]
            ],
        )
    for col, idx in [(7, 5), (8, 7)]:
        assert sum(r[col] == "+" for r in crc) == num(h[idx][7])
        assert sum(r[col] == "+" and r[1] == "Control" for r in a) == num(h[idx][3])
    print("FN positives, cancers vs controls")
    compare(int(h[5][7]), 81, int(h[5][3]), 25)
    print("Among cancers, ETBF with vs without FN")
    compare(
        sum(r[7] == r[8] == "+" for r in crc),
        57,
        sum(r[7] != "+" and r[8] == "+" for r in crc),
        24,
    )
    print("Reference 2 by sex, positives and denominators by marker")
    for col in [7, 8]:
        counts = [
            c
            for sex in ["M", "F"]
            for c in (
                sum(r[col] == "+" and r[2] == sex for r in crc),
                sum(r[2] == sex for r in crc),
            )
        ]
        print(col, *counts)
        if col == 7:
            res = counts
    return res


def sex_examples():
    # These examples have different detection rules. They are an illustrative subset.
    data = {2: french()}
    a = tables("sam5")[1]
    data[5] = [v for r in [a[5], a[4][1:]] for v in (num(r[2]) + num(r[3]), num(r[1]))]
    a = tables("sam37")[0]
    data[37] = [v for r in [a[3], a[2]] for v in (num(r[2]), num(r[1]) + num(r[2]))]
    a = tables("sam39")[2]
    data[39] = [v for r in [a[2][1:], a[3]] for v in (num(r[4]), num(r[4]) + num(r[5]))]
    a = tables("sam40")[4]
    data[40] = [v for r in a[3:5] for v in (num(r[2]), num(r[0]))]
    a = tables("sam48")[0]
    data[48] = [v for r in [a[5], a[4]] for v in (num(r[3]) + num(r[4]), num(r[1]))]
    a = tables("sam58")[0]
    data[58] = [v for r in a[7:9] for v in (num(r[3]), num(r[1]))]
    a = tables("drprev")[0]
    counts = collections.defaultdict(lambda: [0, 0])
    for r in a[a.index(next(r for r in a if r[0].startswith("Group 5"))) :]:
        if r[0] == "All groups":
            break
        if r[0]:
            continue
        if r[1]:
            sex = r[1]
        v = counts[sex]
        v[0] += int(r[4] or 0)
        v[1] += int(r[2] or 0)
    data[67] = counts["Male"] + counts["Female"]
    print(
        "Selected references, positive/total in men then women, without adjustment for multiple comparisons"
    )
    for k, t in data.items():
        print(k, end=" ")
        compare(*t)

    def calc(rows):
        dist = [1.0]
        numer = denom = 0
        for a, n, b, m in rows:
            numer += a * (m - b) / (n + m)
            denom += b * (n - a) / (n + m)
            mv = stats.hypergeom(n + m, a + b, n)
            dist = np.convolve(dist, mv.pmf(range(n + 1)))
        A, N, B, M = np.sum(rows, axis=0)
        assert abs(sum(dist) - 1) < 1e-10
        print(
            "Totals M+, M, F+, F, MH odds ratio, two-sided probability-ordered exact conditional P",
            A,
            N,
            B,
            M,
            say(numer / denom, sum(dist[dist <= dist[A] * (1 + 1e-10)])),
        )

    calc(list(data.values()))
    for k in data:
        print("Omit", k, end=" ")
        calc([r for j, r in data.items() if j != k])


def denmark():
    fn = base / "sam54/12885_2019_5571_MOESM1_ESM.xlsx"
    s = openpyxl.load_workbook(fn, data_only=True).worksheets[0]
    key = s["A1"].fill.fgColor.value
    assert key == "FF92D050"
    ids = set()
    pairs = []
    rows = []
    for i in range(9, 108):
        sample = s.cell(i, 1).value
        assert sample.endswith("T") and sample not in ids
        ids.add(sample)
        pos = lambda j: s.cell(i, j).fill.fgColor.value == key
        x, y = pos(21), pos(25)
        stage = s.cell(i, 9).value
        assert stage in ("I", "II", "III", "IV")
        rows.append((x, y, x and y, stage in ("III", "IV")))
        partner = s.cell(i, 31).value
        if partner:
            assert partner[:-1] == sample[:-1] and partner.endswith("R")
            pairs.append((x and y, pos(43) and pos(47)))
    a, b, both, late = np.array(rows).T
    print("Reference 54, F, B, both, total", sum(a), sum(b), sum(both), len(both))
    print("B with vs without F")
    compare(sum(both), sum(a), sum(~a & b), sum(~a))
    print("Both by stage, late vs early")
    compare(sum(late & both), sum(late), sum(~late & both), sum(~late))
    x, y = np.array(pairs).T
    print(
        "Paired, both in tumor, both in adjacent tissue, tumor only, adjacent only and exact two-sided discordance P"
    )
    print(
        len(pairs),
        sum(x),
        sum(y),
        sum(x & ~y),
        sum(y & ~x),
        say(stats.binomtest(sum(x & ~y), sum(x ^ y)).pvalue),
    )
    print("Reference 50, manually read counts, B with vs without F")
    compare(7, 18, 10 - 7, 42 - 18)


def other_sources():
    print("Reference 55, Figure S1A, manual reading by diagnosis")
    group = [212, 51, 56, 109, 71]
    print(group, sum(group), "last two stages", sum(group[-2:]))
    with fitz.open(base / "drev/narii22535153.pdf") as doc:
        t = doc[0].get_text()
        m = t.split("Milk")[1].split("P for trend")[0]
        pairs = re.findall(r"\(\d+\.\d+\)\s+(\d+)\s+(\d+)\s+", m)
        assert len(pairs) == 3
        print(
            "Milk tertiles, positive and negative in healthy group",
            pairs,
            np.array(pairs, dtype=int).sum(0).tolist(),
        )
    w = openpyxl.load_workbook(
        base / "sam44/12967_2021_3154_MOESM2_ESM.xlsx", read_only=True, data_only=True
    )
    row = list(w.worksheets[5].iter_rows(min_row=258, max_row=258, values_only=True))[0]
    w.close()
    z = np.array(row[52:103], float)
    print(
        "Reference 44, row 258",
        row[0],
        len(z),
        "tumor fractions above zero",
        sum(z > 0),
        "range",
        say(min(z), max(z)),
    )
    r = tables("sam69")[0]
    f, m = [x for x in r if x[0] in ["Male", "Female"]][-2:]
    print("Reference 69, toxin marker positive in men vs women with cancer")
    compare(num(m[3]), num(m[1]), num(f[4]), num(f[1]))
    print(
        "Reference 81, compatible with 77.8% of 18",
        [x for x in range(19) if round(x * 100 / 18, 1) == 77.8],
    )
    print(
        "Table 3, printed male and female counts",
        [sum(int(r[j]) for r in ts[2][1:] if r[j].isdigit()) for j in (6, 7)],
    )


sex_examples()
denmark()
other_sources()


def follow_up():
    # No overlap is assumed for the add-row examples. The source screen is an audit, not a new search.
    f, b = [samrows(i) for i in range(2)]
    t = tables("sam81")[2]
    assert "Occurrence in CRC" in t[0][3]
    a, c = [
        float(next(r for r in t if r[0] == org)[3])
        for org in ("Fusobacterium nucleatum", "Bacteroides fragilis")
    ]
    assert (a, c) == (100.0, 77.8)
    assert all(r[0] not in (78, 81) for r in f)
    print(
        "F, append the 18/18 in Table 3 of ref 81 (0.5 to each cell in that row)",
        infer(vs(f) + [(18, 18)]),
    )
    print("F, append the 53/99 in ref 78", infer(vs(f) + [(99, 53)]))
    print("F, append both rows", infer(vs(f) + [(18, 18), (99, 53)]))
    print("B, remove ref 78 alone", infer(vs(r for r in b if r[0] != 78)))
    print("B, age, ref 70")
    q = tables("sam70")[0]
    assert q[5][0].startswith("Body mass index")
    age = float(q[1][1].split()[0])
    bmi = float(q[5][1].split()[0])
    ages = {
        r[0]: float(r[-1][7].split("±")[0]) for r in b if re.match(r"^\d", r[-1][7])
    }
    assert ages[70] == bmi
    print(
        "Age and BMI in the cited paper, review age, and simple mean after replacing just this field",
        age,
        bmi,
        ages[70],
        say((sum(ages.values()) - bmi + age) / len(ages)),
    )
    print(
        "Median age and BMI in ref 73, compared with review age",
        *[tables("sam73")[0][i][1] for i in (2, 4)],
        ages[73],
    )
    print(
        "Ref 65 Methods, Table 1, and unmatched patients",
        500 + 95,
        sum(map(int, tables("sam65")[0][1][1:4])),
        595 - sum(map(int, tables("sam65")[0][1][1:4])),
    )
    print(
        "Ref 77 lesions vs cancers, species vs toxin",
        tables("sam77")[2][-1][:4],
        tables("sam77")[2][-2][:4],
    )
    print(
        "B | Asia and Europe, all rows vs omitting reference 78 vs changing only France"
    )
    for reg in ("Asia", "Europe"):
        z = [r for r in b if geog(r[1]) == reg]
        print(reg, infer(vs(z)))
        print("omit 78", infer(vs(r for r in z if r[0] != 78)))
        print("change 2", infer([(81, 50) if r[0] == 2 else r[2:4] for r in z]))
    for g, rows in [("F", f), ("B", b)]:
        print(
            "Percentages where the F and B summaries are weighted by test entries vs equal rows",
            g,
            say(
                100 * sum(r[3] for r in rows) / sum(r[2] for r in rows),
                100 * np.mean([r[3] / r[2] for r in rows]),
            ),
        )
        print(
            "Heterogeneity between summarized regions, independent random effects estimates per region"
        )
        gs = ["Asia", "Europe"] + (["America"] if g == "F" else [])
        for aa, bb in itertools.combinations(gs, 2):

            def est(k):
                row = meta(vs(r for r in rows if geog(r[1]) == k))
                return logit(row[10]), (logit(row[12]) - logit(row[10])) / norm.ppf(
                    0.975
                )

            x, s = est(aa)
            y, t = est(bb)
            z = (x - y) / np.hypot(s, t)
            print(aa, bb, "Z and nominal two-sided P", say(z, 2 * norm.sf(abs(z))))


follow_up()
