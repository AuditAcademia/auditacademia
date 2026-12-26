"""Statistical audit of Saifon et al., BMC Cancer, PMID 36076157.
Only aggregate tables, published figure coordinates and anonymous labels.
"""

import sys, math, io, re, collections, itertools, zipfile, pathlib
from xml.etree import ElementTree as ET
import numpy as np
from PIL import Image
from bs4 import BeautifulSoup
import fitz
from scipy import stats as st
from scipy.ndimage import label, find_objects
from scipy.special import expit, logsumexp
from scipy.optimize import brentq
from scipy.spatial.distance import pdist, squareform

base = pathlib.Path(sys.argv[1])
pdf = fitz.open(base / "article.pdf")


def mainfig(i):
    p = pdf[[5, 8, 9, 11, 12, 13][i - 1] - 1]
    return np.array(
        Image.open(
            io.BytesIO(pdf.extract_image(p.get_images()[0][0])["image"])
        ).convert("RGB"),
        dtype=float,
    )


doc = zipfile.ZipFile(base / "12885_2022_10050_MOESM1_ESM.docx")


def suppfig(i):
    return np.array(
        Image.open(io.BytesIO(doc.read("word/media/image%d.jpg" % i))).convert("RGB"),
        dtype=float,
    )


docxml = ET.fromstring(doc.read("word/document.xml"))
s1 = [
    [
        "".join(u.text or "" for u in c.iter() if u.tag.endswith("}t"))
        for c in r.findall("{*}tc")
    ]
    for r in docxml.findall(".//{*}tbl/{*}tr")
]
article = BeautifulSoup((base / "article.xml").read_bytes(), "xml")
t1, t2, t3 = [
    [[v.get_text(" ", strip=True) for v in r.select("th,td")] for r in t.select("tr")]
    for t in article.select("table-wrap")
]


def say(*x):
    return " ".join("%.7g" % v for v in x)


def nums(x):
    return [float(w) for w in re.findall(r"-?[0-9]+(?:\.[0-9]+)?", x.replace("−", "-"))]


def count(x):
    return int(nums(x)[0])


def exact(x, y, u, v):
    return st.fisher_exact([[x, y - x], [u, v - u]])[1]


def fixed_two(group1, group2):
    # Probability-order test conditional on row and column totals, with two columns.
    total = np.array(group1) + np.array(group2)
    num = sum(group1)

    def ways(allocation):
        return math.prod(math.comb(int(n), int(a)) for n, a in zip(total, allocation))

    base = ways(group1)
    numer = 0
    for al in itertools.product(*(range(int(v) + 1) for v in total)):
        if sum(al) != num:
            continue
        w = ways(al)
        if w <= base:
            numer += w
    return numer / math.comb(sum(total), num)


def logistic_summ(t):
    (e, u), (h, w) = t
    n, m = e + u, h + w
    if min(e, h, u, w) == 0:
        return [float("nan")] * 5 + [exact(e, n, h, m)]
    beta = math.log(e * w / u / h)
    se = math.sqrt(1 / e + 1 / u + 1 / h + 1 / w)
    return [
        *np.exp([beta, beta - 1.959964 * se, beta + 1.959964 * se]),
        st.norm.sf(abs(beta / se)) * 2,
        st.chi2_contingency(t, correction=False, lambda_="log-likelihood").pvalue,
        exact(e, n, h, m),
    ]


def proportions():
    print(
        "Table 1 counts, all check sums across cohorts. Percent differences above 0.11 percentage points."
    )
    for rid, row in enumerate(t1):
        if not row[1] or not row[1][0].isdigit() or "(" not in row[1]:
            continue
        for offset in range(0, len(nums(row[1])), 2):
            triples = [nums(x)[offset : offset + 2] for x in row[1:4]]
            assert triples[0][0] == triples[1][0] + triples[2][0]
            for (a, p), n in zip(triples, [28, 13, 15]):
                if abs(100 * a / n - p) > 0.11:
                    print(row[0], a, n, p, say(100 * a / n))
    print(
        "Table 1. Published P, two-sided exact P by conditional probability, Pearson P, difference from nearest, and counts (WT, mutant)"
    )
    for i in [1, 9, 14, 18, 23, 24, 25, 28, 30, 31, 32, 33, 34, 35, 39, 44, 57]:
        if i in [44, 57]:
            u, v = [[int(z) for z in nums(t1[i + 1][col])[::2]] for col in [2, 3]]
        elif i in [1, 9, 14, 18, 35, 39]:
            u, v = [
                [
                    count(t1[i + j + 1][col])
                    for j in range({1: 2, 9: 4, 14: 3, 18: 3, 35: 3, 39: 4}[i])
                ]
                for col in [2, 3]
            ]
        else:
            u, v = [
                [w, n - w] for w, n in [(count(t1[i][2]), 13), (count(t1[i][3]), 15)]
            ]
        assert sum(u) == 13 and sum(v) == 15
        f = fixed_two(u, v)
        p = st.chi2_contingency([u, v], correction=False).pvalue
        reported = nums(t1[i][-1])[0]
        print(
            t1[i][0][:22],
            t1[i][-1],
            say(f, p, min(abs(f - reported), abs(p - reported))),
            u,
            v,
        )
    print(
        "Table 1, age, P Student, Welch using rounded means and SD",
        say(
            *(
                st.ttest_ind_from_stats(63, 9.7, 13, 64, 8.2, 15, equal_var=b).pvalue
                for b in [True, False]
            )
        ),
    )
    print(
        "Supplement Figure 1, screen and exclusions WT and mutant, exact P for exclusion"
    )
    print(25, 12, "WT reasons sum", 4 + 3 + 3 + 1, 17, 2, say(exact(12, 25, 2, 17)))
    print(
        "Supplement Table 1, rates and cohort comparisons. Mutant relative to WT. OR, Wald 95% limits, Wald P, likelihood-ratio P, two-sided Fisher P."
    )
    for row in s1[1:]:
        a, u, v = map(count, row[1:])
        assert a == u + v
        print(row[0], a, u, v, say(a / 28, u / 13, v / 15))
    for r, u, v in [
        ("ORR", 1, 10),
        ("disease control", 6, 14),
        ("Methods rule", 6, 10),
    ]:
        print(
            r,
            "WT and mutant rates, mutant minus WT, then OR comparison",
            say(
                u / 13,
                v / 15,
                v / 15 - u / 13,
                *logistic_summ([[v, 15 - v], [u, 13 - u]]),
            ),
        )
    print(
        "Table 2 crude odds ratios for every binary predictor. As printed, then from numerator and denominator. Row OR, 95%, Wald, likelihood-ratio, Fisher."
    )
    for a, b in zip(t2[2:26:2], t2[3:26:2]):
        q, v = (a, b) if a[-4] != "ref" else (b, a)
        e, n = map(int, q[-5].split("/"))
        h, m = map(int, v[-5].split("/"))
        print(
            a[0],
            e,
            n,
            h,
            m,
            "responders",
            e + h,
            q[-4],
            q[-3],
            say(*logistic_summ([[e, n - e], [h, m - h]])),
        )
    print(
        "Sensitivity using 8/24 for the other group",
        say(*logistic_summ([[3, 1], [8, 16]])),
    )
    print(
        "Enumerate non-user counts that match all four displayed statistics holding supplement users at 3 of 4."
    )
    found = []
    for m in range(2, 25):
        for h in range(1, m):
            r = logistic_summ([[3, 1], [h, m - h]])
            if (
                np.allclose(np.round(r[:3], 1), [5.6, 0.5, 63.3])
                and round(r[3], 2) == 0.16
            ):
                found.append((h, m))
    print("Compatible counts within those boundaries", found)
    assert found == [(8, 23)]
    print(
        "Sensitivity if stable WT cases moved from nonresponse to response, other counts fixed"
    )
    for i in range(6):
        print(1 + i, "of 13 vs 10 of 15", say(exact(i + 1, 13, 10, 15)))


proportions()


def conditional_margins(cells, obs):
    # Each triple is cohort size, group 1 size, number of responses.
    pm = np.array([1.0])
    for n, a, b in cells:
        pm = np.convolve(pm, st.hypergeom.pmf(np.arange(b + 1), n, a, b))
    assert abs(pm.sum() - 1) < 1e-10
    x = np.where(pm > 0)[0]
    p = pm[x]

    def dist(z):
        w = np.log(p) + z * x
        return np.exp(w - logsumexp(w))

    def invert(func):
        return np.exp(brentq(func, -50, 50))

    upper = p[x >= obs].sum()
    lower = p[x <= obs].sum()
    print("Attainable count distribution under no conditional association")
    print(*[(int(n), round(float(f), 8)) for n, f in zip(x, p)])
    print("Observed, expectation, upper, lower, probability-order P, two equal tails")
    print(
        say(
            obs,
            p @ x,
            upper,
            lower,
            p[p <= pm[obs] + 1e-14].sum(),
            min(1, 2 * min(upper, lower)),
        )
    )
    print("Conditional common OR estimate and central 95% limits by inversion")
    print(
        say(
            invert(lambda z: dist(z) @ x - obs),
            invert(lambda z: dist(z)[x >= obs].sum() - 0.025),
            invert(lambda z: dist(z)[x <= obs].sum() - 0.025),
        )
    )
    return upper


def restricted():
    # Margins identify two possible joint tables for albumin, cohort and response.
    print(
        "High albumin and response in WT, mutant. Entries are responders among 4 high and 9 low WT, 12 high and 3 low mutant."
    )
    rr = []
    for u in [0, 1]:
        high = np.array([u, 10 - u])
        low = np.array([1 - u, u])
        cases = np.c_[high, low]
        N = np.array([[4, 9], [12, 3]])
        rr.append(cases)
        print(cases.tolist())
        # In an additive logit model the score depends on these margins alone.
        X = np.array([[1, 1, 0], [1, 0, 0], [1, 1, 1], [1, 0, 1]])
        beta = np.zeros(3)
        for _ in range(30):
            pr = expit(X @ beta)
            J = X.T @ (X * (N.ravel() * pr * (1 - pr))[:, None])
            score = X.T @ (cases.ravel() - N.ravel() * pr)
            if max(abs(score)) < 1e-13:
                break
            beta += np.linalg.solve(J, score)
        assert max(abs(score)) < 1e-10
        se = np.sqrt(np.diag(np.linalg.inv(J)))
        for i, tag in enumerate(["intercept", "high albumin", "mutant cohort"]):
            if i:
                print(
                    "Additive model",
                    tag,
                    "OR, 95% limits and Wald P",
                    say(
                        *np.exp(beta[i] + se[i] * np.array([0, -1.96, 1.96])),
                        2 * st.norm.sf(abs(beta[i] / se[i])),
                    ),
                )
    print("Conditioning on cohort totals. High albumin among all 11 responders")
    upper = conditional_margins([(13, 4, 1), (15, 12, 10)], 10)
    # Independent integer check. Ten or more high-albumin responders come from (1,9), (1,10) or (0,10).
    c = math.comb
    num = 4 * c(12, 9) * 3 + 13 * c(12, 10)
    denom = 13 * c(15, 10)
    print("Exact independent event count, total, ratio", num, denom, say(num / denom))
    assert abs(num / denom - upper) < 1e-11
    print(
        "Reverse check. Conditioning on albumin totals. Mutant cohort among all 11 responders"
    )
    conditional_margins([(12, 3, 1), (16, 12, 10)], 10)
    print(
        "All possible numbers of high-albumin stable WT, among five stable cases. Could change the relation to the mixed endpoint."
    )
    for h in range(5):
        mixed = 10 + h
        print(h, mixed, 16 - mixed, say(exact(mixed, 16, 16 - mixed, 12)))
    print("Design rank for intercept, cohort and treatment class")
    zz = np.r_[np.zeros(13), np.ones(15)]
    print(np.linalg.matrix_rank(np.c_[np.ones(28), zz, zz]), "of 3")


restricted()


def margin_reg():
    # Rows of the design consist of intercept, male and mutant-cohort indicators.
    # X'X from Table 1. X'Y and Y'Y from the means and sample spreads in Results.
    G = np.array([[28, 14, 15], [14, 14, 10], [15, 10, 15]])
    inv = np.linalg.inv(G)
    u = np.array([3.86, 0.55, 3.21, 0.63, 3.79, 0.59, 3.25, 0.65])
    print(
        "Shannon two-predictor model from printed summaries. Central sex and mutant means imply WT mean 3.241 rather than 3.25 owing to rounding or different inputs."
    )

    def model(mm, ms, fm, fs, tm):
        q = 13 * (ms**2 + fs**2) + 14 * (mm**2 + fm**2)
        c = np.array([14 * (mm + fm), 14 * mm, 15 * tm])
        est = inv @ c
        rss = q - est @ c
        se = np.sqrt(np.diag(inv) * rss / 25.0)
        return np.r_[
            est[1:],
            se[1:],
            st.t.sf(abs(est[1:] / se[1:]), 25) * 2,
            (c[0] - c[2]) / 13.0,
        ]

    print("Male, mutant, SEs, P values and implied WT mean", say(*model(*u[:5])))
    # Conservative interval bounds over ALL rounding choices, ignoring redundant constraints.
    # Coefficients are linear in input means. The projection sum of squares c'inv c
    # is a positive semidefinite quadratic. Bound RSS from below with opposite corners.
    corners = np.array(
        [model(*(u[:5] + v)) for v in itertools.product([-0.005, 0.005], repeat=5)]
    )
    lo, hi = corners.min(0), corners.max(0)
    ca = [
        np.array([14 * (x + y), 14 * x, 15 * z])
        for x, y, z in itertools.product([3.855, 3.865], [3.205, 3.215], [3.785, 3.795])
    ]
    ymin = 13 * (0.545**2 + 0.625**2) + 14 * (3.855**2 + 3.205**2)
    lower = ymin - max(c @ inv @ c for c in ca)
    # Both sums depend on the same means. A sharper lower bound is obtained by
    # splitting the input intervals and recomputing both bounds inside each box.
    bounds = []
    for v in itertools.product(range(10), repeat=3):
        x, y, z = np.array([3.855, 3.205, 3.785]) + 0.001 * np.array(v)
        ca = [
            np.array([14 * (i + j), 14 * i, 15 * k])
            for i, j, k in itertools.product(
                [x, x + 0.001], [y, y + 0.001], [z, z + 0.001]
            )
        ]
        bounds.append(
            13 * (0.545**2 + 0.625**2)
            + 14 * (x**2 + y**2)
            - max(c @ inv @ c for c in ca)
        )
    print("RSS lower bounds coarse and subdivided", say(lower, min(bounds)))
    lower_se = np.sqrt(np.diag(inv)[1:] * min(bounds) / 25)
    print(
        "Mutant term estimate min max, conservative minimum two-sided P under conventional rounding, same people and ordinary least squares"
    )
    print(say(lo[1], hi[1], 2 * st.t.sf(max(abs(lo[1]), abs(hi[1])) / lower_se[1], 25)))
    # Illustrate why a zero coefficient cannot be inferred from similar printed means.
    print(
        "Table 3 BMI. Largest magnitude coefficient compatible with symmetric univariate CI endpoints rounding to -0.5 and 0.5 and P rounding to .96."
    )
    e = 0.55 / st.t.ppf(0.975, 26)
    print(
        say(e * st.t.isf(0.955 / 2, 26)),
        "versus absolute lower bound .05 for a printed -0.1",
    )
    print(
        "Table 3 all univariate rows, contrast of rounded means, estimate, 95%, P. Check if P for centered t interval could round to displayed P."
    )
    for a, b in zip(t3[3:27:2], t3[4:27:2]):
        y, z = (a, b) if a[-4] != "ref" else (b, a)
        m1, s1 = nums(y[-5])
        m2, s2 = nums(z[-5])
        beta, l, h = nums(y[-4])
        p = nums(y[-3])[0]
        lse = (h - l - 0.1) / (2 * st.t.ppf(0.975, 26))
        use = (h - l + 0.1) / (2 * st.t.ppf(0.975, 26))
        minabs = max(0, abs(beta) - (0.0005 if abs(beta) < 0.01 else 0.05))
        maxabs = abs(beta) + (0.0005 if abs(beta) < 0.01 else 0.05)
        can = (
            2 * st.t.sf(maxabs / lse, 26) <= p + 0.005
            and 2 * st.t.sf(minabs / use, 26) >= p - 0.005
        )
        print(a[0], say(m1 - m2, beta, l, h, p), can)


margin_reg()


# Anonymous numeric suffixes, read from the axes, in left-to-right order for WT then mutant.
a1 = [
    [4, 6, 7, 8, 9, 10, 11, 13, 1, 2, 3, 5, 12],
    [2, 3, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 17, 1, 4],
]
a2 = [
    [1, 3, 4, 5, 6, 8, 9, 10, 11, 13, 2, 7, 12],
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 17],
]
a4 = [
    [4, 6, 9, 1, 2, 3, 7, 8, 10, 11, 13, 5, 12],
    [5, 6, 8, 9, 10, 12, 14, 16, 1, 4, 2, 3, 7, 15, 17],
]
a5 = [11, 1, 2, 3, 12, 4, 6, 7, 8, 9, 10, 13, 5]


def dots(im, xlo, xhi, ylo, yhi, cuts, breaks, cutoff=42):
    r, g, b = im[ylo:yhi, xlo:xhi].transpose(2, 0, 1)
    keep = (abs(r - g) > cutoff) & (abs(r - b) > cutoff + 2)
    lbs, n = label(keep)
    pts = []
    for j, (v, u) in enumerate(find_objects(lbs), 1):
        if u.stop - u.start < 5 or v.stop - v.start < 4:
            continue
        ys, xs = np.where(lbs[v, u] == j)
        xx = xs.mean() + u.start + xlo
        yy = ys.mean() + v.start + ylo
        pts.append((xx, yy, np.mean((r - b)[v, u]) > 0))
    x, y, p = np.array(sorted(pts)).T
    assert len(y) == sum(cuts) and (p == np.repeat([1, 0], cuts)).all()
    slope, inter = np.polyfit(*np.asarray(breaks).T, 1)
    return y * slope + inter


def inputs(cut=42):
    m, s, a = mainfig(3), suppfig(4), mainfig(5)
    # Major grid lines in native pixels and printed axis values.
    v1 = dots(
        m,
        52,
        1099,
        75,
        682,
        [13, 15],
        [(82.5, 4.5), (205.5, 4), (328, 3.5), (451, 3), (573.5, 2.5)],
        cut,
    )
    v2 = dots(
        m,
        65,
        1099,
        882,
        1473,
        [13, 15],
        [(914.5, 4.5), (1038, 4), (1162, 3.5), (1285, 3), (1409, 2.5)],
        cut,
    )
    vs1 = dots(
        s,
        337,
        668,
        58,
        318,
        [6, 7],
        [(104.5, 4), (158.5, 3.5), (213, 3), (267.5, 2.5)],
        cut,
    )
    vs2 = dots(
        s,
        337,
        668,
        407,
        666,
        [10, 5],
        [(411.5, 4.5), (457.5, 4), (503.5, 3.5), (549.5, 3), (596.5, 2.5), (642.5, 2)],
        cut,
    )
    vae = dots(
        a,
        82,
        1050,
        87,
        742,
        [5, 8],
        [(206.5, 4), (344, 3.5), (481, 3), (618.5, 2.5)],
        cut,
    )
    return v1, v2, np.r_[vs1, vs2], vae


def align(vals, old, new):
    assert sorted(old) == sorted(new)
    return np.array([vals[old.index(i)] for i in new])


def twotests(m, u):
    # Results are conditional on coordinates read off the page.
    return [
        np.mean(m),
        np.std(m, ddof=1),
        np.mean(u),
        np.std(u, ddof=1),
        np.mean(m) - np.mean(u),
        st.ttest_ind(m, u).pvalue,
        st.ttest_ind(m, u, equal_var=False).pvalue,
        st.mannwhitneyu(m, u, method="exact").pvalue,
        st.kruskal(m, u).pvalue,
    ]


def plotstats():
    v1, v2, vs, va = inputs()
    print(
        "Figure 3 and supplement Figure 4, published patient-label order. Coordinates are approximations."
    )
    print(
        "Sample mean, SD, other mean, SD, difference, pooled t P, Welch P, exact rank P (assuming no ties), Kruskal-Wallis P"
    )
    for v, l in [(v1, "3A"), (v2, "3C"), (vs, "S4")]:
        print(l, "mutant-WT", say(*twotests(v[13:], v[:13])))
    for ct in [28, 38, 42, 45]:
        v, w, s, u = inputs(ct)
        dif = [np.max(abs(uu - vv)) for uu, vv in zip((v, w, s, u), (v1, v2, vs, va))]
        print(
            "Native RGB cutoff, maximum change in each set of estimates", ct, say(*dif)
        )
    print(
        "Figure 3A rank U values and exact P endpoints moving all centers up to 2 pixels in opposite directions"
    )
    for sign in [-1, 0, 1]:
        print(
            sign,
            say(
                *st.mannwhitneyu(
                    v1[:13] + sign * 2 / 245.5,
                    v1[13:] - sign * 2 / 245.5,
                    method="exact",
                )
            ),
        )
    print(
        "Figure 3B black diamonds. Center y ~316 and ~186. y=135 to 377 for 4 to 3, respectively."
    )
    print(say(*[4 - (y - 135) / 242 for y in [316, 186]]))
    ch = []
    for j, sl in enumerate([slice(0, 13), slice(13, 28)]):
        label = ["WT", "mutant"][j]
        k = [6, 10][j]
        print("S4", label, "responder vs other", say(*twotests(vs[sl][:k], vs[sl][k:])))
        x = align(v1[sl], a1[j], sorted(a1[j]))
        y = align(v2[sl], a2[j], sorted(a1[j]))
        v = align(vs[sl], a4[j], sorted(a1[j]))
        print(
            "Published label suffix (without time), main baseline, after, supplement by label, supplement minus main"
        )
        for code, *values in zip(sorted(a1[j]), x, y, v, v - x):
            print(label, code, say(*values))
        print(
            "Paired change, SD, two-sided paired t P, signed rank P",
            say(
                (y - x).mean(),
                (y - x).std(ddof=1),
                st.ttest_rel(y, x).pvalue,
                st.wilcoxon(y, x).pvalue,
            ),
        )
        ch.append(y - x)
        # A simple shift of the entire panel cannot remove the range of offsets.
        print(
            "Minimum largest residual after fitting any constant panel offset",
            say(np.ptp(v - x) / 2),
        )
        print("Figure 3A using S4 groups, if time suffix 1 denotes the same specimens")
        h = align(x, sorted(a1[j]), a4[j])
        print(say(*twotests(h[:k], h[k:])))
    print("WT minus mutant change", say(*twotests(*ch)))
    z = st.ttest_ind(*ch, equal_var=False)
    print("Welch interval for difference in changes", say(*z.confidence_interval()))
    print("Figure 5A grades under 2 vs 2 and over", say(*twotests(va[:5], va[5:])))
    print(
        "Same WT labels, maximum absolute distance between S4 and Figure 5A",
        say(np.max(abs(va - align(vs[:13], a4[0], a5)))),
    )
    print("Figure 3A by Figure 5A groups (if aligned)")
    v = align(v1[:13], a1[0], a5)
    print(say(*twotests(v[:5], v[5:])))


plotstats()


palette = np.array(
    [
        [68, 114, 196],
        [237, 125, 49],
        [165, 165, 165],
        [255, 192, 0],
        [91, 155, 213],
        [112, 173, 71],
        [38, 68, 120],
        [158, 72, 14],
    ]
)


def stacked(im, xs, top, bot, size, pal=palette, shift=0):
    # Each column measured in a central strip, then classified by distance to legend colors.
    v = np.stack(
        [
            np.median(
                im[top:bot, int(x) + shift - size : int(x) + shift + size + 1, :],
                axis=1,
            )
            for x in xs
        ]
    )
    cls = ((v[:, :, None, :] - pal) ** 2).sum(axis=3).argmin(axis=2)
    return (cls[:, :, None] == np.arange(len(pal))).mean(axis=1) * 100


def bars(sh=0):
    im = suppfig(3)
    return np.r_[
        stacked(im, np.linspace(293, 740, 13), 42, 238, 8, shift=sh),
        stacked(im, np.linspace(293, 814, 15), 400, 632, 8, shift=sh),
    ]


def bars1():
    return stacked(mainfig(1), [415, 1024, 1634], 14, 1110, 39)


def hbars(image, grid, y0, y100, off, w):
    # Baseline is the upper edge of the horizontal axis. Use the median of near-edge vertical strips to avoid the error bar.
    series = []
    for x in grid:
        vals = []
        for xa in [x, x + w]:
            v = image[:y0, xa + off : xa + off + int(w * 0.18)].mean(axis=2)
            hit = np.median(v, axis=1) < 196
            minus = np.flatnonzero(~hit)
            vals.append(100 * (y0 - minus[-1] - 1) / (y0 - y100))
        series.append(vals)
    return np.asarray(series)


def barset():
    im2 = mainfig(2)
    im4 = mainfig(4)
    s = suppfig(2)
    return [
        hbars(im2, [175, 436, 697, 958, 1219], 602, 14, 9, 62),
        hbars(im2, [170, 425, 679, 934, 1188], 1378, 726, 10, 61),
        hbars(s, [190, 343, 495, 648, 800], 305, 21, 5, 36),
        hbars(s, [188, 341, 494, 647, 800], 650, 382, 5, 36),
        hbars(im4, [215, 579, 943, 1305], 622, 47, 11, 87),
        hbars(im4, [211, 576, 941, 1307, 1673], 1514, 699, 10, 88),
    ]


def fit_ae(ae, z, tag, ddof=0, allcols=False):
    # Black is grade below 2. Test every allocation at the sample sizes in Table 1.
    n = 5 if tag == 0 else 7
    sd = [
        [[13.8, 19.8], [9.1, 17.3], [8.7, 6.7], [0, 4.7]],
        [[13.1, 21.4], [6.5, 14.3], [7.5, 8.4], [0.5, 0.5], [0.5, 3.9]],
    ][tag]
    rows1 = [0, 1, 2, 4] if tag == 0 else [0, 1, 2, 4, 3]
    ix = rows1 if allcols else [0, 1, 2]
    c = z[:, ix]
    combos = np.array(list(itertools.combinations(range(len(c)), n)))
    a = c[combos]
    mat = np.zeros((len(a), len(c)), bool)
    mat[np.arange(len(a))[:, None], combos] = True
    b = c[np.where(~mat)[1].reshape((len(a), -1))]
    mn = np.stack([a.mean(1), b.mean(1)], axis=2)
    sd0 = np.stack([a.std(1, ddof=ddof), b.std(1, ddof=ddof)], axis=2)
    e_mean = abs(mn - ae[: len(ix)]).max(axis=(1, 2))
    e_std = abs(sd0 - np.array(sd[: len(ix)])).max(axis=(1, 2))
    e_max = np.maximum(e_mean, e_std)
    return mat, mn, sd0, e_mean, e_std, e_max


def inspect_bars():
    z = bars()
    f1 = bars1()
    group = barset()
    print(
        "Percentages, measured in the published figures. File order Proteobacteria, Bacteroidota, Firmicutes, Fusobacteriota, Verrucomicrobiota, Desulfobacterota, Actinobacteriota, Synergistota."
    )
    for i, t in enumerate([z[:13], z[13:]]):
        k = [6, 10][i]
        s2 = group[i + 2]
        main = group[i]
        print("Cohort", i, "0 WT, 1 mutant. S3 individual bars left to right")
        for j, row in enumerate(t):
            print("R" if j < k else "NR", j + 1, say(*row))
        print("Figure 1", say(*f1[i]), "S3 mean", say(*t.mean(0)))
        print("S3 SD using population denominator", say(*t.std(0)))
        for idx, w in enumerate([t[:k], t[k:]]):
            print(
                "S2 group",
                idx,
                "estimated height",
                say(*s2[:, idx]),
                "S3 average",
                say(*w.mean(0)[:5]),
            )
            print("S3 SD", say(*w.std(0)[:5]))
        print(
            "Figure 2, columns as labeled. Last two are Verrucomicrobiota then Fusobacteriota in A and the reverse in B"
        )
        print("before", say(*main[:, 0]), "after", say(*main[:, 1]))
        print(
            "Figure 4, lower grade then higher grade, first three and minor bars as printed"
        )
        print(say(*group[i + 4][:, 0]), say(*group[i + 4][:, 1]))
        print(
            "S3 cohort mean vs weighted S2, largest gap in first three categories using S3 group sizes"
        )
        print(
            say(
                max(abs(t[:, :3].mean(0) - s2[:3] @ np.array([k, len(t) - k]) / len(t)))
            )
        )
    print("Full population Figure 1, S3 and patient-weighted figure 1")
    print(say(*f1[2]), say(*z.mean(0)), say(*(np.array([13, 15]) @ f1[:2] / 28)))
    print("Top five percentages in article", 53.9, 23.7, 16.4, 2.5, 1.5)
    for shift in [-6, 0, 6]:
        v = bars(shift)
        print(
            "Horizontal offset. Largest Desulfobacterota in WT, mean among first six. Maximum Actinobacteriota in the last five mutant samples, lowest Proteobacteria there."
        )
        print(
            shift,
            say(v[:13, 5].max(), v[:6, 5].mean(), v[-5:, 6].max(), v[-5:, 0].min()),
        )
    print(
        "Figure 6. LDA scores from measured bar widths using tick distance for 6 units. First three phyla then three classes, red positive."
    )
    X = mainfig(6)
    mk = np.ptp(X, axis=2) > 90
    labs, _ = label(mk[:, 418:1690])
    for y, x in find_objects(labs):
        if x.stop - x.start < 300:
            continue
        sign = 1 if x.start > 500 else -1
        print(
            y.start,
            x.start + 418,
            x.stop + 418,
            say(sign * (x.stop - x.start) * 6 / (559 if y.start < 1000 else 555)),
        )
    # Limited check for dispersion in a 2D projection. Dots overlap.
    im = mainfig(5)[880:, 475:1725]
    r, g, b = im.transpose((2, 0, 1))
    for tag, test in [
        ("lower grade", (r - g > 60) & (r - b > 58)),
        ("higher grade", (g - r > 76) & (b - r > 76)),
    ]:
        lab, n = label(test[:795, 125:1050])
        blobs = [
            (x.start + 125, x.stop + 125, y.start, y.stop)
            for y, x in find_objects(lab)
            if y.stop - y.start > 5 and x.stop - x.start > 7
        ]
        print("5C color regions, not a patient count", tag, blobs)
    # Second-axis tick centers at y=227 and 631 span 0.8 units.
    # At least two mild points are separated by about 238 pixels in y. Visible high-grade ink spans 45.
    print(
        "Vertical span in plotted units for separated mild dot centers and visible high-grade regions",
        say(238 * 0.8 / 404, 45 * 0.8 / 404),
    )
    print(
        "Illustrative sample SD bounds if the mild range is at least .45 and all 8 higher-grade centers lie within .105"
    )
    print(
        "Mild minimum and higher-grade maximum",
        say(0.45 / math.sqrt(2 * 4), 0.105 * 0.5 * math.sqrt(8 / 7)),
    )


inspect_bars()


def assignment_sensitivity():
    # Use only the first three phyla, which have wide colored bars and usable precision.
    # Match the mean heights, with a separate sensitivity using the printed spreads as population SDs.
    # The actual patient correspondence is not supplied in S3.
    for shift in [-6, 0, 6]:
        z = bars(shift)
        a = barset()[4:]
        for j, t in enumerate([z[:13], z[13:]]):
            mat, mn, sds, em, es, ex = fit_ae(a[j], t, j)
            n = mat[0].sum()
            m = len(t) - n
            print(
                "Shift, cohort, allocations, best max absolute error over six means and six spreads",
                shift,
                j,
                len(mat),
                say(ex.min()),
            )
            if shift == 0:
                print(
                    "Best fitting means, SDs for both grades",
                    say(*mn[ex.argmin()].ravel()),
                    say(*sds[ex.argmin()].ravel()),
                )
            u0 = n * m / 2
            null = mat @ np.arange(1, n + m + 1) - n * (n + 1) / 2
            # The reduced Bray-Curtis calculation is only a check of the eight plotted phyla.
            D = squareform(pdist(t, metric="braycurtis")) ** 2
            within = (mat @ D * mat).sum(1) / n + ((~mat) @ D * (~mat)).sum(1) / m
            for desc, threshold, err in [
                ("means alone", 1, em),
                ("means alone", 2, em),
                ("means and SD", 1, ex),
                ("means and SD", 2, ex),
            ]:
                ok = err <= threshold
                print(desc, threshold, "percentage point tolerance", ok.sum())
                if not ok.any():
                    continue
                # For smaller within sums the one-factor pseudo-F is larger.
                ps = [np.mean(within <= w + 1e-11) for w in within[ok]]
                print(
                    "Full enumeration P range under eight-phyla Bray-Curtis comparison",
                    say(min(ps), max(ps)),
                )
                for col in range(3):
                    vals = t[:, col]
                    ranks = st.rankdata(vals)
                    rankdev = abs(mat @ ranks - n * (n + m + 1) / 2)
                    ps = [np.mean(rankdev >= v - 1.0e-9) for v in rankdev[ok]]
                    # Independent shifts of +/- 1.05 percentage points bound U with any tie-free ordering.
                    margin = 1.05
                    ab = []
                    for subset in mat[ok]:
                        u = vals[subset][:, None]
                        v = vals[~subset]
                        ab.append(
                            min((u > v + 2 * margin).sum(), (v > u + 2 * margin).sum())
                        )
                    print(
                        "  Phylum column",
                        col,
                        "permutation P range with average ranks and smallest possible exact P bound at +/-1.05pp without ties",
                        say(min(ps), max(ps), np.mean(abs(null - u0) >= u0 - min(ab))),
                    )


assignment_sensitivity()
