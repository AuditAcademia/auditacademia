"""Check the public archive manifest, clinical tables, figures and citing papers.
No network access or raw sequence input. See README for file names and assumptions.
"""

import sys, csv, math, re, io, tempfile, subprocess, shutil, itertools, collections
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from functools import lru_cache
import pymupdf as fitz
import numpy as np
from PIL import Image
from scipy.stats import (
    chi2_contingency,
    fisher_exact,
    ttest_ind_from_stats,
    t,
    norm,
    mannwhitneyu,
)
from scipy import ndimage as nd

root, earlier, first, *later = [Path(s).resolve() for s in sys.argv[1:]]


def read(p):
    return p.read_text(encoding="utf-8-sig")


def doc_text(x):
    return " ".join("".join(x.itertext()).split())


def pdftext(f):
    return " ".join((" ".join(p.get_text() for p in fitz.open(f))).split())


def data(f, sep):
    return list(csv.DictReader(read(root / f).splitlines(), delimiter=sep))


def cells(r):
    s = ""
    for c in r.iter():
        if c.tag.endswith("}t"):
            s += c.text or ""
        if c.tag.endswith("}sym") and any(
            v.lower().endswith("b1") for v in c.attrib.values()
        ):
            s += "±"
    return " ".join(s.split())


main = ET.parse(root / "article.xml")
pdf = fitz.open(root / "article.pdf")
print("Article accession, sample sizes, dates and terminology")
print(
    *[
        (v, v in doc_text(main.getroot()))
        for v in [
            "PRJNA741774",
            "51",
            "August 2018",
            "August 2019",
            "unweighted",
            "weighted",
            "250-bp",
        ]
    ]
)
print(
    "Abbreviations supplement",
    cells(ET.fromstring(ZipFile(next(root.glob("*.docx"))).read("word/document.xml"))),
)
pr = fitz.open(root / "egfr-pre.pdf")
for pg, words in [
    (3, ("Granulicatella", "NAD salvage")),
    (8, ("Actinomyces", "NAD salvage", "0.547", "Veillonella", "exclusiv")),
    (14, ("PRJNA741774", "written informed consent")),
]:
    page = " ".join(pr[pg - 1].get_text().split())
    print("Preprint", pg, [(s, s in page) for s in words])
print(
    "Accession printed in 2022 article XML",
    "PRJNA741774" in read(earlier / "article.xml"),
)
print(
    "Reference 20, 2019 sputum subset of 52",
    *[
        w in pdftext(first / "article.pdf")
        for w in ("52 spontaneous", "November 2017", "March 2018")
    ],
)
study = ET.parse(root / "study.xml")
print("ENA project title", study.findtext(".//TITLE"))
print(
    "NCBI deposit",
    ET.parse(root / "bioproject.xml").find(".//Submission").get("submitted"),
)
runs = data("runinfo.csv", ",")
ena = data("extra-run.tsv", "\t")
bio = ET.parse(root / "sampleinfo.xml").findall(".//BioSample")
dates = {
    s.get("accession"): s.findtext('.//Attribute[@attribute_name="collection_date"]')
    for s in bio
}
print(
    "BioSample attribute names",
    sorted(
        set(s.get("attribute_name") for row in bio for s in row.findall(".//Attribute"))
    ),
)
print(
    "NCBI run rows, sample counts, BioSamples, ENA runs",
    len(runs),
    len(set(r["BioSample"] for r in runs)),
    len(bio),
    len(ena),
)
aa = {r["Run"]: (r["BioSample"], r["SampleName"], r["spots"], r["bases"]) for r in runs}
bb = {
    r["run_accession"]: (
        r["sample_accession"],
        r["sample_alias"],
        r["read_count"],
        r["base_count"],
    )
    for r in ena
}
print(
    "Run identifiers, sample identifiers, aliases and counts agree",
    *[all(k in aa and aa[k][i] == v[i] for k, v in bb.items()) for i in range(4)],
)
assert aa.keys() == bb.keys() and set(dates) == {r["sample_accession"] for r in ena}
assert all(dates[r["sample_accession"]] == r["collection_date"] for r in ena)
assert all(re.fullmatch(r"\d{4}-\d\d-\d\d", s) for s in dates.values())
windows = [
    ("2017-11-01", "2018-03-31"),
    ("2017-04-01", "2019-09-30"),
    ("2018-08-01", "2019-08-31"),
    ("2018-08-01", "2019-09-30"),
    ("2018-01-01", "2019-12-31"),
]
print("Matching dates including both endpoints. Windows", windows)
for pref in ("", "CA", "LC"):
    cd = sorted(
        dates[r["sample_accession"]] for r in ena if r["sample_alias"].startswith(pref)
    )
    print(
        pref or "all",
        len(cd),
        cd[0],
        cd[-1],
        [sum(a <= x <= b for x in cd) for a, b in windows],
    )
lo, hi = windows[2]
count = sum(lo <= d <= hi for d in dates.values())
print(
    "Before, within, after",
    sum(x < lo for x in dates.values()),
    count,
    sum(x > hi for x in dates.values()),
)
print(
    "Minimum shortfall assuming one correctly dated sample per participant. All 57, just 51 cases",
    57 - count,
    51 - count,
)
print(
    "Archive size, maximum number contained in any closed 13 consecutive calendar months"
)
months = [12 * int(v[:4]) + int(v[5:7]) for v in dates.values()]
print(len(months), max(sum(s <= v < s + 13 for v in months) for s in months))
# Legend manually read in S1, a label check only.
names = {f"LC{i:03d}" for i in range(1, 52)}
print("S1 matching literal aliases", len(names.intersection(v[1] for v in bb.values())))
print("Paired records", sum(v["LibraryLayout"] == "PAIRED" for v in runs))
print(
    "Base counts divided by spots, rounded to two decimals",
    sorted(
        collections.Counter(
            round(int(v[3]) / int(v[2]), 2) for v in aa.values()
        ).items()
    ),
)
print(
    "Runs with at most 500 bases per spot",
    sum(int(r["bases"]) <= 500 * int(r["spots"]) for r in runs),
)
print("Dataset search titles")
for fn in ["prsummary0.xml", "prsummary1.xml", "subset-pr.xml"]:
    for node in ET.parse(root / fn).findall(".//DocumentSummary"):
        print(
            node.findtext("Project_Acc"), (node.findtext("Project_Title") or "")[:104]
        )
# Extract the binary Word supplement with LibreOffice. Use a disposable profile.
word = next(root.glob("*.doc"))
raw = word.read_bytes()
print(
    "Occurrences in original binary Word file (UTF-16LE)",
    [
        (s, raw.count(s.encode("utf-16-le")))
        for s in ["50.80", "57.80", "60.61", "0.270", "0.217", "NLR_high"]
    ],
)
office = (
    shutil.which("soffice")
    or shutil.which("libreoffice")
    or "C:/Program Files/LibreOffice/program/soffice.com"
)
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp).resolve()
    subprocess.run(
        [
            office,
            "-env:UserInstallation=" + (tmp / "read-profile").as_uri(),
            "--headless",
            "--norestore",
            "--convert-to",
            "docx",
            "--outdir",
            str(tmp),
            str(word),
        ],
        capture_output=True,
        check=True,
        timeout=125,
    )
    with ZipFile(next(tmp.glob("*.docx"))) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
        figs = [z.read(f"word/media/image{n}.tif") for n in range(1, 5)]
tab = [None] + [
    [[cells(c) for c in r.findall("{*}tc")] for r in x.findall("{*}tr")]
    for x in doc.findall(".//{*}tbl")
]
print("Table rows", [len(v) for v in tab[1:]])
for p in doc.find("{*}body").findall("{*}p"):
    lab = cells(p)
    if lab.lower().startswith("supplementary table s"):
        print(lab[:104])


@lru_cache(maxsize=1)
def ig(n):
    if n < 0:
        im = figs[-n - 1]
    else:
        ref = max(pdf[n + 2].get_images(), key=lambda x: x[2] * x[3])[0]
        im = pdf.extract_image(ref)["image"]
    return np.asarray(Image.open(io.BytesIO(im)).convert("RGB")).astype(np.int16)


def probs(x, y):
    n, m = sum(x), sum(y)
    total = np.add(x, y)

    # All possible first rows with fixed margins, summing over no more probable tables.
    def weight(z):
        return math.prod(math.comb(a, int(b)) for a, b in zip(total, z))

    w = weight(x)
    num = 0
    for zz in itertools.product(*(range(1 + min(n, int(j))) for j in total[:-1])):
        k = n - sum(zz)
        if not 0 <= k <= total[-1]:
            continue
        v = weight(zz + (k,))
        if v <= w:
            num += v
    return np.array(
        [
            num / math.comb(n + m, n),
            *(
                float(chi2_contingency([x, y], correction=q).pvalue)
                for q in (False, True)
            ),
        ]
    )


def tcalc(n, m, data):
    x, s, y, z = data
    return np.array(
        [
            ttest_ind_from_stats(x, s, n, y, z, m, equal_var=q).pvalue
            for q in (True, False)
        ]
    )


def pool(s):
    N = sum(n for n, x, a in s)
    mu = sum(n * x for n, x, a in s) / N
    sd = math.sqrt(sum((n - 1) * a * a + n * (x - mu) ** 2 for n, x, a in s) / (N - 1))
    return np.array([N, mu, sd])


def reals(v):
    return [float(j) for j in re.findall(r"\d+\.?\d*", v)]


def pnumber(v):
    return float(re.search(r"\d*\.\d+", v).group())


def pct(row):
    x, p = reals(row[1])
    return int(x), p


def holm(v):
    v = np.array(v)
    m = len(v)
    i = np.argsort(v)
    ans = np.empty_like(v, dtype=float)
    ans[i] = np.minimum(1, np.maximum.accumulate(v[i] * np.arange(m, 0, -1)))
    return ans


print("S1 and S2. Printed count, recalculated percent, printed percent")
for r in (1, 2):
    print("Table", r)
    for nm, num in tab[r][1:]:
        if "%" in num:
            v, p = pct([nm, num])
            print(nm, v, round(100 * v / int(tab[r][1][1]), 3), p)
margins = {}
np.set_printoptions(precision=6, suppress=True)
for v in (3, 6, 9):
    tb = tab[v]
    n, m = map(int, tb[1][1:3])
    print("S", v, tb[0], n, m)
    for item in (2, 6):
        part = tb[item]
        a, b = reals(part[1])
        c, d = reals(part[2])
        meanvec = np.array([a, b, c, d])
        bounds = np.array(
            [
                meanvec + 0.005 * np.array(s)
                for s in itertools.product((-1, 1), repeat=4)
            ]
        )
        tset = np.array([tcalc(n, m, z) for z in bounds])
        ag = np.asarray([pool([(n, u, z), (m, w, k)]) for u, z, w, k in bounds])
        whole = pool([(n, a, b), (m, c, d)])
        print(
            part[0],
            meanvec,
            part[-1],
            "t/Welch",
            tcalc(n, m, meanvec),
            "range",
            tset.min(axis=0),
            tset.max(axis=0),
        )
        print(
            "pooled n,mean,SD",
            whole,
            "rounding corners",
            ag.min(axis=0),
            ag.max(axis=0),
        )
        if item == 2:
            print(
                "whole-year group totals allowing rounding to nearest .01",
                [
                    [
                        i
                        for i in range(round(n0 * v0) - 1, round(n0 * v0) + 2)
                        if abs(i / n0 - v0) < 0.00500001
                    ]
                    for n0, v0 in [(n, a), (m, c)]
                ],
            )
    for nm, ix, w in [
        ("sex", 4, 2),
        ("smoker", 8, 2),
        ("path", 11, 2),
        ("stage", 14, 5),
        ("antibiotics", 20, 2),
    ]:
        a, b = ([int(y[j]) for y in tb[ix : ix + w]] for j in (1, 2))
        assert sum(a) == n and sum(b) == m
        printed = pnumber(tb[ix - 1][3] or tb[ix][3])
        margin = np.add(a, b).tolist()
        margins[v, nm] = margin
        print(
            nm,
            a,
            b,
            margin,
            "printed",
            printed,
            "exact, Pearson, continuity adjustment (df 1)",
            probs(a, b),
        )
        if w == 5:
            print("drop unknown", probs(a[:-1], b[:-1]))
print("S1 and partition margins")
for nm, indices in [
    ("sex", [4, 5]),
    ("smoker", [8, 9]),
    ("path", [15, 14]),
    ("stage", range(17, 22)),
    ("antibiotics", [11, 12]),
]:
    print(
        nm, [pct(tab[1][i])[0] for i in indices], *(margins[s, nm] for s in [3, 6, 9])
    )
print("S3 antibiotic table. Range of Pearson P at fixed 19,32 and 17 exposed")
pp = [(x, probs([x, 19 - x], [17 - x, 15 + x])[1]) for x in range(18)]
print("nearest to .771", min(pp, key=lambda z: abs(z[1] - 0.771)))
print("S9 age. Values of high mean implied by S1 and lower mean, allowing rounding")
print(
    (51 * 59.24 - 26 * 60.61) / 25,
    [(51 * (59.24 + i * 0.005) - 26 * (60.61 - i * 0.005)) / 25 for i in (-1, 1)],
)
for x, y in [(50.80, 60.61), (57.80, 60.61), (57.80, 1576 / 26), (57.81, 60.61)]:
    print(x, y, pool([(25, x, 9.93), (26, y, 8.01)]), tcalc(25, 26, [x, 9.93, y, 8.01]))
print("One illustration with group totals 1445 and 1576 (S1 age totals near 3021)")
print("S3 sex margin after moving one woman to the men column, in high or low")
for a, b in ((11, 13), (10, 14)):
    print(a, b, probs([a, 19 - a], [b, 32 - b]))


# Sensitivity to uncertainty about BMI denominators. Search for compatible subgroup sizes.
def fits(v):
    tb = tab[v]
    n, m = map(int, tb[1][1:3])
    a, b = reals(tb[6][1])
    c, d = reals(tb[6][2])
    target = pnumber(tb[6][3])
    vout = {}
    for n0, m0 in itertools.product(range(2, n + 1), range(2, m + 1)):
        mu = (a * n0 + c * m0) / (n0 + m0)
        if abs(mu - 22.07) > 0.0100001:
            continue
        p0 = pool([(n0, a, b), (m0, c, d)])
        if abs(p0[2] - 2.20) < 0.012:
            vout[n0, m0] = [p0[1], p0[2], target]
    return vout


print(
    "BMI solutions near S1 (mean within .010, SD within .012, n no greater than group size)",
    *[len(fits(x)) for x in (3, 6, 9)],
)
print(
    "NLR clinical split uses 26 and 25, PLR 25 and 26. Pooled moments assume complete observations and sample SD."
)
print(
    "Correlations. Approximation using printed Spearman coefficients, conditional on n. No adjustment assumed."
)


def tp(r, n):
    return 2 * t.sf(abs(r) * np.sqrt((n - 2) / (1 - r * r)), n - 2)


cr = []
c0 = []
hits = []
for v in [4, 7, 10]:
    vals = []
    for name, coeff, px in tab[v][1:]:
        r0 = abs(float(coeff))
        p0 = float(px)
        ns = np.arange(3, 52)
        lo = tp(r0 + 0.0005, ns)
        hi = tp(r0 - 0.0005, ns)
        plausible = ns[(lo < p0 + 0.0005) & (hi > p0 - 0.0005)]
        closest = min(ns, key=lambda u: abs(tp(r0, u) - p0))
        print(
            "S" + str(v),
            name,
            r0,
            p0,
            "n=51",
            round(tp(r0, 51), 6),
            "closest n",
            closest,
            "compatible n at .001 precision",
            plausible,
        )
        hits.append((p0 < 0.05, bool(51 in plausible)))
        vals.append(p0)
        cr.append(p0)
        c0.append(tp(r0, 51))
    print("Holm within table", holm(vals))
print(
    "Counts by reported P below .05 and rounded t approximation compatible",
    sorted(collections.Counter(hits).items()),
)
print("Holm across 15, using printed P", holm(cr))
print("Holm across 15, rounded t approximation, complete 51", holm(c0))
print(
    "Rounding interval of smallest reported P times 15",
    [(min(cr) + x) * 15 for x in (-0.0005, 0.0005)],
)
print("Pathways. Only shown rows, prediction labels without direction")
pa = {}
for v in (5, 8, 11):
    d = {r[0].strip().lower(): float(r[1]) for r in tab[v][1:]}
    pa[v] = set(d)
    print(
        v,
        "rows",
        len(d),
        "minimum P and Holm minimum",
        min(d.values()),
        min(holm(list(d.values()))),
        "min at lower rounding boundary",
        (min(d.values()) - 0.0005) * len(d),
    )
    for y0, p0 in zip(d, holm(list(d.values()))):
        if y0.find("propionate") != -1 or "helicobacter" in y0:
            print(y0, d[y0], round(p0, 6))
print(
    "Pathway union, intersection",
    len(set.union(*pa.values())),
    sorted(set.intersection(*pa.values())),
)
print(
    "Pairwise common pathways",
    [(i, j, len(pa[i] & pa[j])) for i, j in itertools.combinations(pa, 2)],
)

import math, collections, itertools
from scipy.stats import t


def sumsquares(s, n, sdev):
    lo = (sdev - 0.005) ** 2 * (n - 1) + s * s / n
    hi = (sdev + 0.005) ** 2 * (n - 1) + s * s / n
    return [v for v in range(math.ceil(lo), math.ceil(hi)) if (v - s) % 2 == 0]


def solve(n, s, xsd, ysd):
    m = 51 - n
    bs = 3021 - s
    pairs = collections.defaultdict(set)
    for a, b in itertools.product(sumsquares(s, n, xsd), sumsquares(bs, m, ysd)):
        d = s / n - bs / m
        v = (a + b - s * s / n - bs * bs / m) / 49
        p0 = 2 * t.sf(abs(d) / (v * (1 / n + 1 / m)) ** 0.5, 49)
        pairs[a + b].add(round(p0, 6))
    print(
        "n,age sum, pooled sums of squares with P",
        n,
        s,
        {v: sorted(z) for v, z in pairs.items()},
    )
    return set(pairs)


allq = set(sumsquares(3021, 51, 9.03))
print(
    "Integer-age sensitivity, total 3021, sample SDs, nearest hundredth, S1",
    sorted(allq),
)
ss_3, ss_6, ss_9 = (
    solve(19, 1094, 10.91, 7.72),
    solve(26, 1564, 10.14, 7.78),
    solve(25, 1445, 9.93, 8.01),
)
print(
    "Intersection S1/S3/S6",
    sorted(allq & ss_3 & ss_6),
    "S1/S3/S9 illustration",
    sorted(allq & ss_3 & ss_9),
)
# P values in Results. First column Chao1, then Shannon, Simpson, Bray-Curtis and weighted UniFrac.
div = np.array(
    [
        [0.042, 0.045, 0.177, 0.014, 0.228],
        [0.463, 0.043, 0.046, 0.112, 0.009],
        [0.273, 0.011, 0.004, 0.273, 0.04],
        [0.701, 0.084, 0.095, 0.209, 0.023],
    ]
)
print("Diversity P, cancer vs nodule, CRP, NLR, PLR", div)
print("Holm by marker over all five outcomes", np.stack([holm(v) for v in div]))
print(
    "Holm by metric across three inflammation markers",
    np.stack([holm(v) for v in div[1:].T]).T,
)
print(
    "Holm within alpha nine and beta six",
    holm(div[1:, :3].ravel()).reshape(3, 3),
    holm(div[1:, 3:].ravel()).reshape(3, 2),
)
print("Holm across 15", holm(div[1:].ravel()).reshape(3, 5))
print(
    "All three UniFrac P pass Holm across those three alone. Rounding minimum for all 15",
    15 * (div[1:].min() - 0.0005),
)


def rankp(n, m, u):
    return float(
        2
        * norm.sf(
            max(0, abs(u - n * m / 2) - 0.5) / math.sqrt(n * m * (n + m + 1) / 12)
        )
    )


@lru_cache(maxsize=None)
def distribution(n, m):
    # Integer counts for rank allocations with no ties. Recurrence for a new largest rank.
    q = [[1] for k in range(n + 1)]
    for b in range(1, m + 1):
        for a in range(1, n + 1):
            r = q[a] + [0] * a
            for k, x in enumerate(q[a - 1]):
                r[k + b] += x
            q[a] = r
    assert sum(q[n]) == math.comb(n + m, n)
    return q[n]


def exactu(n, m, u):
    counts = distribution(n, m)
    return min(1, 2 * sum(counts[: min(u, n * m - u) + 1]) / sum(counts))


# Integer U values for smaller tail in each printed rank test. A diagnostic, not recovered ranks.
for nr, (n, m) in enumerate([(51, 6), (19, 32), (26, 25), (25, 26)]):
    for i in range(3):
        pv = div[nr, i]
        approx = [
            u for u in range(1, (n * m) // 2 + 1) if round(rankp(n, m, u), 3) == pv
        ]
        exact = [
            (u, round(exactu(n, m, u), 6))
            for u in range(
                max(0, int(n * m / 2 - 4 * np.sqrt(n * m * (1 + m + n) / 12))),
                n * m // 2 + 1,
            )
            if round(exactu(n, m, u), 3) == pv
        ]
        print(
            "rank",
            n,
            m,
            i,
            pv,
            "asymptotic with continuity, exact, no ties",
            approx,
            exact,
        )
print("Three reported Venn partitions. Low-only, common, high-only, union")
for trip in [(3886, 1325, 1587), (3604, 1412, 1782), (3518, 1378, 1902)]:
    print(trip, sum(trip))
print(
    "Counts within low-only region, percentage",
    [
        [round(v * 100 / base, 2) for v in counts]
        for counts, base in [
            ([854, 124], 3886),
            ([544, 140, 126], 3604),
            ([410, 130], 3518),
        ]
    ],
)

for y, nn in [
    ([0.042, 0.045, 0.177], [6]),
    ([0.463, 0.043, 0.046], [19]),
    ([0.273, 0.011, 0.004], [25]),
    ([0.701, 0.084, 0.095], [24, 25]),
]:
    print("No-ties compatibility sorted group sizes, rounded U then truncated U", y)
    for n in nn if nn == [6] else range(1, 26):
        m = 57 - n if nn == [6] else 51 - n
        c = distribution(n, m)
        p = 2 * np.cumsum(c[: n * m // 2 + 1]) / sum(c)
        fit = lambda f: [[int(i) for i in np.flatnonzero(f(p) == v)] for v in y]
        a = fit(lambda p: np.round(p, 3))
        b = fit(lambda p: np.floor(p * 1000) / 1000)
        if all(a) or all(b) or n in nn:
            print(n, m, a, b)


# If marker thresholds move one person from group 27 to group 24, what rank effects are possible?
# An outcome rank r moves the small-group U by r-25 via the rank-sum definition.
# Check attainable ranks by carrying a bitset of achievable rank sums at each subset size.
def attainable(r):
    s = [1] + [0] * 24
    for y in range(1, 52):
        if y == r:
            continue
        for a in range(24, 0, -1):
            s[a] |= s[a - 1] << y
    return s[24]


achievable = [attainable(r) for r in range(1, 52)]
for name, u in [("Chao1", 303), ("Shannon", 232), ("Simpson", 235)]:
    print("Recorded P as exact rank compatibility scenario", name, u, exactu(24, 27, u))
    ok = [r for r, bits in enumerate(achievable, 1) if bits & (1 << (u + 300))]
    vals = [exactu(25, 26, u + r - 25) for r in ok]
    print(
        "Move one numbered outcome rank from 27 to 24. Number of possible ranks, minimum P, maximum P and ranks with P below .05",
        len(ok),
        min(vals),
        max(vals),
        [r for r, v in zip(ok, vals) if v < 0.05],
    )
print(
    "Sensitivity within the proposed 25/26 split, smaller-tail U values consistent with truncation"
)
for u in [304, 233, 236]:
    print(u, exactu(25, 26, u))
for label, r0, w in [
    ("sex", 4, 2),
    ("smoking", 8, 2),
    ("histology", 11, 2),
    ("stage", 14, 5),
    ("prior antibiotics", 20, 2),
]:
    r9 = tab[9]
    a, b = (np.array([int(y[j]) for y in r9[r0 : r0 + w]]) for j in [1, 2])

    def small(x, y):
        if len(x) == 5:
            x, y = x[:-1], y[:-1]
        return float(chi2_contingency([x, y], correction=False).pvalue)

    print(
        "S9 move one high to low",
        label,
        "original",
        round(small(a, b), 5),
        "possible",
        [
            (i, round(small(a - e, b + e), 5))
            for i, e in enumerate(np.eye(w, dtype=int))
            if a[i] >= 1
        ],
    )


def runs(b, minlen=1):
    ind = np.nonzero(b)[0]
    return [
        (i[0], i[-1])
        for i in np.split(ind, np.flatnonzero(np.diff(ind) > 1) + 1)
        if len(i) >= minlen
    ]


def rgbm(p, th=55):
    r, g, b = p.transpose(2, 0, 1)
    return (
        g - np.maximum(r, b) > th,
        r - np.maximum(g, b) > th,
        np.max(p, axis=2) < 88,
    )


axes = {
    1: [158, 749, 1408],
    3: [187, 754, 1420],
    5: [204, 789, 1446],
    -2: [555, 1287, 2121],
}


def recover(i, level=55, dark=100, off=False):
    a = ig(i)
    h = int(len(a) * 0.45)
    m = (np.max(a[:h], axis=2) < dark) & (np.ptp(a[:h], axis=2) < 45)
    r, g, b = a[:h].transpose(2, 0, 1)
    masks = [
        b - np.maximum(r, g) > level if i == -2 else g - np.maximum(r, b) > level,
        r - np.maximum(g, b) > level,
    ]
    ranges = [runs(c.sum(0) > 40, 40) for c in masks]
    assert all(len(v) == 3 for v in ranges)
    out = []
    for j, (x, mx) in enumerate(zip(axes[i], [2000 if i in [1, -2] else 2500, 8, 1.5])):
        tickcodes = np.array(
            [
                np.mean(z)
                for z in runs(m[:h, x - 15 : x - 4].sum(1) > 8)
                if (300 if i == -2 else 60) < z[0] < (975 if i == -2 else 503)
            ]
        )
        ticks = round(mx / [500, 2, 0.5][j]) + 1
        assert len(tickcodes) == ticks, tickcodes
        res = []
        for q, c in enumerate(masks):
            lo, hi = ranges[q][j]
            a0 = []
            for rel in [0.24, 0.31, 0.69, 0.76]:
                w = round(lo + (hi - lo) * rel)
                y0, y1 = max(runs(c[:, w]), key=lambda z: z[1] - z[0])
                t0, t1 = max(
                    [z for z in runs(m[:, w]) if z[0] < y0 + 2], key=lambda z: z[1]
                )
                b0, b1 = min(
                    [z for z in runs(m[:, w]) if z[1] > y1 - 2], key=lambda z: z[0]
                )
                a0.append(((t0 + t1) / 2, (b0 + b1) / 2))
            top, bot = np.median(a0, axis=0)
            height = bot - top
            res.append(
                [(height + d) * mx / (tickcodes[-1] - tickcodes[0]) for d in [-2, 0, 2]]
            )
            if off:
                print(i, j, q, tickcodes, lo, hi, top, bot)
        out.append(res)
    return np.array(out)


# Chao1, Shannon, Simpson. First high then low, except S2 (cancer then benign).
textstats = {
    -2: [[509.31, 408.42], [5.26, 4.24], [0.907, 0.855]],
    1: [[731.2, 903.7], [4.763, 5.337], [0.8746, 0.9259]],
    3: [[476.2, 522.6], [4.747, 5.379], [0.9182, 0.9462]],
}
sizes = {1: [19, 32], 3: [26, 25], 5: [25, 26]}
print(
    "Published levels, raster estimates, two-pixel height sensitivity. Negative IDs indicate supplementary figures."
)
for n in [-2, 1, 3, 5]:
    print("Figure number", n)
    estimates = recover(n, off=True)
    mid = estimates[:, :, 1]
    others = np.array([recover(n, s, c)[:, :, 1] for s, c in [(36, 75), (80, 137)]])
    print("bars [lower,center,upper]", np.round(estimates, 4))
    print(
        "max center change across color and outline cutoffs",
        np.max(abs(others - mid), axis=(0, 2)),
    )
    if n in textstats:
        txts = np.array(textstats[n])
        print("text", txts, "figure less text", np.round(mid - txts, 4))
        print(
            "height shift in pixels to reach text",
            np.round(2 * (txts - mid) / (estimates[:, :, 2] - mid), 3),
        )
        if n > 0:
            print(
                "pooled assuming printed values are means",
                txts @ np.array(sizes[n]) / 51,
            )
    if n > 0:
        print("pooled assuming bars are means", mid @ np.array(sizes[n]) / 51)
print(
    "If same patient scores and medians, cancer median must be within each pair of group medians"
)
for i in [1, 3]:
    print(i, [min(ab) <= z[0] <= max(ab) for ab, z in zip(textstats[i], textstats[-2])])
# Manual tick-label transcriptions from the original panels D, E. Axis 1 cropped in 3E.
print(
    "PCoA, Figures 1, 3, 5. Bray-Curtis axis 1",
    [12.69, 12.65, 12.64],
    "weighted UniFrac axis 2",
    [14.22, 13.17, 15.11],
)
print(
    "Figure 3D Bray-Curtis and 3E weighted UniFrac labels. Results refers to D as weighted and E as Bray-Curtis."
)


def disk_peaks(mask, radius, cutoff=0.5, gap=None):
    from scipy.signal import fftconvolve

    y, x = np.ogrid[-radius : radius + 1, -radius : radius + 1]
    disk = (x * x + y * y <= radius**2).astype(float)
    coverage = fftconvolve(mask.astype(float), disk / disk.sum(), mode="same")
    records = []
    # sort candidates by covered fraction and suppress a second fit to the same dot.
    near = nd.maximum_filter(coverage, size=5)
    for y1, x1 in sorted(
        np.argwhere((coverage == near) & (coverage >= cutoff)),
        key=lambda z: -coverage[tuple(z)],
    ):
        if all(
            (xi - x1) ** 2 + (yi - y1) ** 2 >= (gap or radius * 1.45) ** 2
            for yi, xi, c in records
        ):
            records.append((y1, x1, round(float(coverage[y1, x1]), 3)))
    return records


# The outline, grid and legend were read from the original S4A TIFF.
p = ig(-4)[430:1865, 197:1466]
r, g, b = p.transpose(2, 0, 1)
blue = b - np.maximum(r, g) > 55
orange = (r - g > 96) & (g - b > 35)
for radius in [12, 13, 14]:
    pts = []
    for mask in (blue, orange):
        a = disk_peaks(mask, radius, 0.3, 15)
        pts.extend(a)
        print(
            "S4A fitted disk count",
            radius,
            len(a),
            "lowest coverage",
            min(z for y, x, z in a),
        )
    coords = np.array([[x + 197, y + 430] for y, x, c in pts])
    print("mean center, origin near (721,1141)", np.mean(coords, axis=0))
print("S4A variance labels, first two axes", 2.592, 1.149, 2.592 + 1.149)
# Arrow coordinates by visual transcription. Use tick spacing to allow for unequal scales.
for label, point in [("NLR", [1183, 1232]), ("CRP", [875, 1532]), ("PLR", [822, 1232])]:
    v = np.array(point) - [721, 1141]
    print(
        label,
        "pixel length and length in plotted units",
        round(np.linalg.norm(v), 3),
        round(np.linalg.norm(v / [475, 414]), 3),
    )


def classes(m):
    im, c = nd.label(m, np.ones((3, 3)))
    return sorted(
        np.bincount(im.ravel())[1:][np.bincount(im.ravel())[1:] > 40], reverse=True
    )


def pear(i, cut, th):
    # Connected components at three color thresholds. Overlapping markers may merge.
    a = ig(i)
    for half in [a[651:, :cut], a[651:, cut:]]:
        out = []
        for mask in rgbm(half, th)[:2]:
            cc = classes(mask)
            out.append([len(cc), int(np.median(cc)), int(cc[0]), int(cc[1])])
        print(
            i, th, "green then red components [count,median area,largest,second]", out
        )


for i in (1, 3, 5):
    for threshold in [40, 55, 75]:
        pear(i, 922, threshold)


def fit_diamonds(th=55):
    # Model the largest red component of 5D. Compare a single diamond to a union of two.
    # Fit the three neighboring locations in the same color-free crop via isolated component.
    a = ig(5)[651:, :922]
    red = rgbm(a, th)[1]
    idx, num = nd.label(red, np.ones((3, 3)))
    areas = np.bincount(idx.ravel())[1:]
    mx = np.argmax(areas) + 1
    y0, x0 = np.min(np.argwhere(idx == mx), axis=0)
    patch = (idx == mx)[y0 - 9 : y0 + 29, x0 - 9 : x0 + 29]
    yy, xx = np.mgrid[-9:29, -9:29]
    candidates = []
    for x in np.arange(5.5, 13.6, 0.5):
        for y in np.arange(5.5, 13.6, 0.5):
            for r in [7.25, 7.5, 7.75, 8]:
                trial = (np.abs(xx - x) + np.abs(yy - y)) <= r
                if trial.sum() < 97 or trial.sum() > 139:
                    continue
                candidates.append(
                    (
                        int((trial != patch).sum()),
                        (float(x0 + x), float(651 + y0 + y)),
                        trial,
                    )
                )
    candidates.sort(key=lambda q: q[0])
    best = candidates[0]
    pair = (1000, None, None)
    for i, (err, pt, trial) in enumerate(candidates):
        if np.sum(trial & ~patch) > pair[0]:
            continue
        for err2, pt2, trial2 in candidates[:i]:
            diff = int(((trial2 | trial) != patch).sum())
            if diff < pair[0]:
                pair = diff, pt, pt2
    print(
        "5D red threshold",
        th,
        "area",
        int(patch.sum()),
        "best one error, center",
        best[:2],
        "best two error, centers",
        pair,
    )


for th in [40, 55, 75]:
    fit_diamonds(th)


def diamond_sets(img, th):
    mask = rgbm(img, th)[1]
    c, n = nd.label(mask, np.ones((3, 3)))
    sizes = np.bincount(c.ravel())[1:]
    start = 0
    centers = 0
    for ix, box in enumerate(nd.find_objects(c), 1):
        h, w = box[0].stop - box[0].start, box[1].stop - box[1].start
        if sizes[ix - 1] <= 40:
            continue
        if max(h, w) <= 19 and sizes[ix - 1] < 178:
            start += 1
            continue
        pad = 10
        target = np.pad(c[box] == ix, pad)

        def tobits(a):
            return int.from_bytes(np.packbits(a).tobytes(), "little")

        u = tobits(target)
        y, x = np.mgrid[-pad : h + pad, -pad : w + pad]
        candidates = {}
        for dx in np.arange(5.0, w - 4.0, 0.5):
            for dy in np.arange(5.0, h - 4.0, 0.5):
                for rx, ry in [
                    (8.0, 9.0),
                    (8.25, 9.0),
                    (7.75, 9.0),
                    (8.0, 8.75),
                    (8.0, 9.25),
                    (8.25, 8.75),
                ]:
                    m = tobits(np.abs(x - dx) / rx + np.abs(y - dy) / ry <= 1.0)
                    if 120 <= m.bit_count() <= 155:
                        candidates.setdefault(
                            m,
                            (
                                float(922 + box[1].start + dx),
                                float(651 + box[0].start + dy),
                            ),
                        )
        singles = sorted(candidates, key=lambda m: (m ^ u).bit_count())
        sol = min(((u ^ m).bit_count(), m) for m in singles)
        sol2 = (9999, 0, 0)
        # A high-overlap two-diamond fit bounds the residual. Candidates below are still tested against it.
        for i, v in enumerate(singles):
            if (v & ~u).bit_count() > sol2[0]:
                continue
            for w2 in singles[:i]:
                if (w2 & ~u).bit_count() > sol2[0]:
                    continue
                err = (u ^ (v | w2)).bit_count()
                if err < sol2[0]:
                    sol2 = (err, v, w2)
        selected = sol2
        rr = [sol[0], sol2[0]]
        if sizes[ix - 1] > 315:
            # One possible three-marker solution suffices. Retain strongest single template fits.
            ss = singles[:160]
            sol3 = min(
                ((u ^ (v | w0 | w1)).bit_count(), v, w0, w1)
                for v, w0, w1 in itertools.combinations(ss, 3)
            )
            rr.append(sol3[0])
            selected = sol3
        centers += len(selected) - 1
        print("5E", th, sizes[ix - 1], rr, [candidates[m] for m in selected[1:]])
    print("5E singles, fitted total", start, start + centers)


for th in [40, 55, 75]:
    diamond_sets(ig(5)[651:, 922:], th)


def txt(e):
    return " ".join("".join(e.itertext()).split())


# Check that the cited paper, PubMed identifier and journal pagination agree.
def references(folder, num_files):
    rec = {
        r.findtext(".//PMID"): r
        for i in range(1, num_files + 1)
        for r in ET.parse(folder / f"reference{i}.xml").findall(".//PubmedArticle")
    }

    def normalize(t):
        return "".join(c for c in t.lower().replace("γδ", "gammadelta") if c.isalnum())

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
            if a != x or b not in (y, end) and x[: max(0, len(x) - len(b))] + b != end:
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


refs = references(root, 2)
print(
    "Linked references 20, 21",
    [
        (i, main.findall(".//ref")[i - 1].findtext(".//pub-id[@pub-id-type='pmid']"))
        for i in (20, 21)
    ],
)
print(
    "Manual context checks required. Keywords in paragraph or table row with direct citation"
)
for folder in later:
    doc = ET.parse(folder / "article.xml")
    pmid = doc.findtext(".//article-id[@pub-id-type='pmid']")
    ids = [
        a.get("id")
        for a in doc.findall(".//ref")
        if re.search(
            "39875410|86231-4|Association between airway microbiota and systemic",
            txt(a),
            re.I,
        )
    ]
    ss = [
        txt(p)
        for p in doc.findall(".//body//p") + doc.findall(".//body//tr")
        if any(
            ref in a.get("rid", "").split() for a in p.findall(".//xref") for ref in ids
        )
    ]
    keywords = [
        "prognosis",
        "inflammation",
        "antibiotic",
        "predicted",
        "hospital",
        "diagnos",
        "diversity",
        "baseline",
        "nodule",
    ]
    print(pmid, ids, len(ss), [q for q in keywords if any(q in s.lower() for s in ss)])
    if pmid == "41122169":
        for j0 in range(37, 43):
            node = doc.find(f".//ref[@id='B{j0}']")
            print(
                "Ma",
                j0,
                [
                    q
                    for q in [
                        "lung",
                        "renal",
                        "colorectal",
                        "gastric",
                        "hepatocellular",
                        "ovarian",
                    ]
                    if q in node.findtext(".//article-title", "").lower()
                ],
            )
print("Huang search for prognostic outcome in Results")
for sec in main.findall("./body/sec"):
    if sec.findtext("title", "").lower().strip() == "results":
        print(
            "Survival, follow-up, hazard ratio, death and selection of a cut-off for prognosis",
            *[
                s in txt(sec).lower()
                for s in ["survival", "follow-up", "hazard ratio", "death", "prognos"]
            ],
        )
