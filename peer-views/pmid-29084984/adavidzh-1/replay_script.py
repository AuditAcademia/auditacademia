"""Independent audit of Kuo et al. 2017. Local public documents only.
Counts come from JATS tables unless a transcription is identified.
No outcome, overlap, test or patient identity is imputed in the primary checks.
"""

import collections
import math
from pathlib import Path
import re
import sys
import json
import xml.etree.ElementTree as ET
import fitz
import numpy as np
from scipy import stats
from math import comb

base, kim, gong, review, xie, later, clinical, lv = map(Path, sys.argv[1:])


def txt(e):
    return " ".join(" ".join(e.itertext()).split())


def body(b):
    return ET.parse(b / "article.xml")


def tab(b, id):
    block = body(b).find(f".//table-wrap[@id='{id}']")
    return [
        [txt(c) for c in row if c.tag in ("td", "th")] for row in block.findall(".//tr")
    ]


def val(t):
    return int(re.search(r"\d+", t).group())


def pair(t):
    return tuple(map(int, re.search(r"(\d+)/(\d+)", t).groups()))


def counts(a, n, b, m):
    return [[a, n - a], [b, m - b]]


def exact(a, n, b, m):
    # Fisher probability ordering, compare integer numerators so ties are exact.
    obs = comb(n, a) * comb(m, b)
    weights = [
        comb(n, j) * comb(m, a + b - j)
        for j in range(max(0, a + b - m), min(a + b, n) + 1)
    ]
    p = sum(w for w in weights if w <= obs) / comb(n + m, a + b)
    assert abs(p - stats.fisher_exact(counts(a, n, b, m)).pvalue) < 1e-10
    return p


def holm(p):
    order = np.argsort(p)
    out = np.empty(len(p))
    out[order] = np.minimum(
        1, np.maximum.accumulate(np.asarray(p)[order] * np.arange(len(p), 0, -1))
    )
    return out


def interval(a, b):
    r = stats.binomtest(a, b).proportion_ci()
    return round(100 * r.low, 3), round(100 * r.high, 3)


pts = tab(base, "Tab1")[1:]
t = tab(base, "Tab2")
u = tab(base, "Tab3")
assert [int(r[0]) for r in pts] == list(range(1, 26))
resp = [r for r in pts if r[3] in ("CR", "PR")]
non = [r for r in pts if r[3] in ("SD", "PD")]
cr = [r for r in resp if r[3] == "CR"]
print(
    "Screened, positivity counts, classified, negative fractions",
    93,
    63,
    29,
    63 + 29,
    29 / 93,
    29 / 92,
    "contrast cited as 11.2%",
    117 / 1146,
)
print(
    "Table 1",
    dict(collections.Counter(r[3] for r in pts)),
    "exact 95% CI response and CR (%)",
    interval(len(resp), len(pts)),
    interval(len(cr), len(pts)),
)
print(
    "Response Wald intervals (%)",
    np.round((0.36 + np.array([-1, 1]) * 1.96 * math.sqrt(0.36 * 0.64 / 25)) * 100, 4),
)
for name, rows in [("all", pts), ("CR or PR", resp), ("SD or PD", non), ("CR", cr)]:
    ages = [val(r[1]) for r in rows]
    fu = [val(r[8]) for r in rows]
    print(
        name,
        len(rows),
        "ages range median mean",
        min(ages),
        max(ages),
        np.median(ages),
        round(np.mean(ages), 3),
        "men",
        sum(r[1][0] == "M" for r in rows),
        "stage labels",
        dict(collections.Counter(r[2] for r in rows)),
        "follow-up",
        min(fu),
        np.median(fu),
        max(fu),
        "IFE",
        dict(collections.Counter(r[-1] for r in rows)),
    )
print(
    "Confirmed complete remission by months 7 and 24 as fractions of the original cohort",
    sum(val(r[4]) <= 7 for r in cr) / len(pts),
    len(cr) / len(pts),
)
print(
    "SD under observation, case and months",
    [(int(r[0]), val(r[8])) for r in non if r[3] == "SD" and r[5] == "Observation"],
)
salvage = [r for r in non if r[5] != "Observation"]
print(
    "Salvage after SD, months from diagnosis",
    sorted(float(r[5].split("/")[-1].split()[0]) for r in salvage if r[3] == "SD"),
)
print(
    "Response to salvage",
    dict(collections.Counter(r[6] for r in salvage)),
    "CR relapses",
    sum(bool(r[7]) and r[6] == "CR" for r in salvage),
)
print("Observed PR", [(r[0], r[8]) for r in resp if r[3] == "PR"])
print("Gammopathy any class and lambda alone", exact(0, 8, 3, 12), exact(0, 8, 2, 12))


def comparison(i):
    return [val(t[i][1]), 9, val(t[i][2]), 16]


def males(g):
    return sum(r[1].startswith("M") for r in g)


tests = {
    "sex": [males(resp), len(resp), males(non), len(non)],
    "stage": comparison(7),
    "appearance": comparison(9),
    "site": comparison(12),
    "depth": [*pair(t[15][1]), *pair(t[15][2])],
    "fusion": comparison(19),
    "BCL10": comparison(22),
    "NF-kB": comparison(25),
}
ps = [exact(*r) for r in tests.values()]
print(
    "Table 2. Fisher probability ordering, doubled smaller tail, Holm over 8. Last column from T2."
)
for (lab, row), p, h, i in zip(
    tests.items(), ps, holm(ps), [4, 5, 8, 11, 14, 17, 20, 23]
):
    tails = [
        stats.fisher_exact(counts(*row), alternative=side).pvalue
        for side in ("less", "greater")
    ]
    print(
        lab, row, round(p, 8), round(min(1, 2 * min(tails)), 8), round(h, 8), t[i][-1]
    )
print(
    "Marker Holm over 3",
    np.round(holm(ps[-3:]), 7),
    "Yates BCL10",
    stats.chi2_contingency(counts(*tests["BCL10"]))[1],
)
for name, v in list(tests.items())[-3:]:
    a, n, b, m = v
    print(
        name,
        "observed marker (%)",
        100 * a / n,
        100 * b / m,
        "nonresponse sensitivity, specificity",
        b / m,
        (n - a) / n,
        "exact intervals (%)",
        interval(b, m),
        interval(n - a, n),
    )
    print(
        "omit case 24, negative then positive",
        *[round(exact(a, n, b - i, m - 1), 8) for i in (0, 1)],
    )
    print(
        "CR vs rest, PR marker unknown except fusion",
        [
            (i, round(exact(a - i, n - 1, b + i, m + 1), 8))
            for i in range(min(1, a) + 1)
        ],
    )
    print(
        "omissions giving P>=.05 (response,positive,count,P)",
        [
            (j, k, cnt, round(exact(a - j * k, n - j, b - (1 - j) * k, m - (1 - j)), 8))
            for j, k, cnt in [(1, 1, a), (1, 0, n - a), (0, 1, b), (0, 0, m - b)]
            if cnt and exact(a - j * k, n - j, b - (1 - j) * k, m - (1 - j)) >= 0.05
        ],
    )
    if name == "fusion":
        continue
    print(
        "fusion-negative stratum, 6/7 fusion positives nuclear",
        a,
        n,
        b - 6,
        m - 7,
        round(exact(a, n, b - 6, m - 7), 8),
        "marker vs fusion",
        round(exact(6, 7, b + a - 6, 18), 8),
    )
    # Under no residual association within nuclear strata, bound the inference for the fusion.
    # Six of the seven fusion carriers are nuclear positive and the other is nuclear negative.
    # All seven are nonresponders. Condition on these margins separately for each stain.
    print(
        "One-sided chance all fusion carriers unresponsive given this stain",
        comb(b, 6) / comb(a + b, 6) * comb(m - b, 1) / comb(n + m - a - b, 1),
    )


# Joint status is not published. Bound it within responders, nonresponders with and without fusion.
def overlaps(n, a, b):
    return range(max(0, a + b - n), min(a, b) + 1)


joints = [
    (a, b + c)
    for a in overlaps(9, 1, 1)
    for b in overlaps(7, 6, 6)
    for c in overlaps(9, 8, 6)
]
print(
    "Both markers nuclear, compatible (responsive,unresponsive) counts",
    sorted(set(joints)),
)
print("Either marker nuclear", sorted(set((2 - a, 26 - b) for a, b in joints)))

pdf = fitz.open(base / "article.pdf")
sup = fitz.open(base / "41598_2017_14102_MOESM1_ESM.pdf")
print(
    "PDF cross-check",
    len(pdf),
    "pages",
    len(sup),
    "supplement pages",
    "HP-dependent" in sup[1].get_text(),
)
print(
    "Table strings also in PDF",
    [
        (s, s in pdf[i - 1].get_text())
        for i, s in [
            (7, "6-Mar"),
            (7, "4-Dec"),
            (8, "2-Jan"),
            (8, "24-Jan"),
            (8, "Mar-36"),
            (8, "0/7"),
            (8, "13/16"),
            (8, "11/16"),
        ]
    ],
)
(img,) = [r[0] for r in pdf[5].get_images() if r[2:4] == (850, 1343)]
pix = fitz.Pixmap(pdf, img)
rgb = np.frombuffer(pix.samples, dtype=np.uint8).reshape((1343, 850, 3)).astype(float)


def digitize(n, channel, origin, end, maxtick, bottom, top, cut):
    # Read x where each event midpoint intersects the line, including ties.
    ink = rgb[:, :, channel] - rgb[:, :, 2 - channel]
    xs = []
    for j in range(n):
        y = round(bottom - (bottom - top) * (j + 0.5) / n)
        band = ink[y - 2 : y + 3].copy()
        band[band < cut] = 0
        xs.append(np.average(np.arange(850), weights=band.sum(axis=0)))
    return np.array(xs), (np.asarray(xs) - origin) * maxtick / (end - origin)


known = sorted(val(r[4]) for r in cr)
print(
    "Table 1 CR months",
    known,
    "first >=.5",
    known[3],
    "ordinary median",
    np.median(known),
)
for n, ch, x0, x1, months, bottom, top in [
    (8, 2, 144.65, 807.5, 27, 549, 35),
    (26, 0, 142.35, 807.75, 39, 1241.7, 725.9),
]:
    group = []
    for cut in (45, 70, 85, 110):
        xs, z = digitize(n, ch, x0, x1, months, bottom, top, cut)
        group.append(z)
    print("Figure 3, n", n, "x (px)", xs.round(2))
    print(
        "months",
        z.round(2),
        "threshold spread max months",
        round(np.ptp(group, axis=0).max(), 4),
    )
    half = n // 2 - 1
    print(
        "first 50% step",
        z[half].round(2),
        "nearest tenth",
        z[half].round(1),
        "ordinary median interpolated",
        np.median(z).round(2),
    )
    if n == 8:
        print("differences from Table 1", (z - known).round(2))
present = {
    i: (val(r[5]), int(r[2]))
    for i, r in enumerate(u)
    if len(r) == 10 and r[2].isdigit() and r[0] != "Overall"
}
print("Table 3. All data rows with row header, CR, n and printed percent")
for i, (hits, total) in present.items():
    print(
        i,
        " ".join(u[i][0].split()[:2]),
        u[i][1],
        hits,
        total,
        round(100 * hits / total, 2),
        u[i][5],
    )


def summary(ex):
    sel = [r for i, r in present.items() if i not in ex]
    a, n = np.array(sel).sum(axis=0)
    return len(sel), int(a), int(n), round(100 * a / n, 4)


assert summary([5])[:3] == (22, 68, 244)
print(
    "All, later series only once, previous only",
    summary([]),
    summary([5]),
    summary([5, 27]),
)
print("Nozaki row counted as 0/1 or excluded", 67 / 244, summary([5, 8]))
timing = [14, 7, 21, 24, 25, 27]
ncr = sum(present[r][0] for r in timing)
print(
    "CR counts in Fig 3b references 9,16,55,57,58 and current",
    [present[i][0] for i in timing],
    ncr,
)
print(
    "Conditional bound for first 50% crossing at rank 18 after adding ten unconstrained cases",
    z[17 - (ncr - 26)].round(1),
    z[17].round(1),
)
assert abs(z[12] - 6.1) < 0.06
print(
    "prior studies timing fields",
    next(r[:3] for r in tab(kim, "tab2") if "Median time to achieve" in r[0]),
    next(r[:4] for r in tab(gong, "t2-gnl-10-706") if r[0].startswith("Time to CR")),
)
# Transcribe t(11;18) cells in their order, with PR kept separate for Raderer.
groups = {
    2: (0, 0, 2, 2),
    4: (0, 0, 2, 5),
    6: (0, 1, 3, 3),
    9: (0, 0, 3, 3),
    10: (1, 2, 7, 15),
    13: (0, 0, 4, 9),
    15: (1, 1, 6, 9),
    18: (0, 2, 2, 3),
    21: (0, 5, 2, 7),
}
for i, v in groups.items():
    s = u[i][7] + (" " + u[16][0] if i == 15 else "")
    for a, b in [v[:2], v[2:]]:
        if b:
            assert f"{a}/{b}" in s, (i, s, v)
assert "1/1" in u[21][7]
print("Table 3 marker data. Listed fusion fractions, omit rows without counts.")
prev = np.sum(list(groups.values()), axis=0)
print("Prior no PR", prev, "Raderer PR 1/1 separate")
small = [int(x) for f in re.findall(r"(\d+)/(\d+)", u[27][7])[2:4] for x in f]
assert small == [0, 7, 6, 13]
print("Taiwan row", small, exact(*small), "complete 25 patients", tests["fusion"])
for ku, ra, name in [
    (small, [0, 0, 1, 1], "table as listed, PR among non-CR"),
    ([0, 8, 7, 17], [0, 0, 1, 1], "25 Taiwan CR vs non-CR"),
    ([0, 9, 7, 16], [1, 1, 0, 0], "25 Taiwan any response and Raderer PR responsive"),
]:
    comp = (prev + ku + ra).tolist()
    print(name, comp, round(exact(*comp), 8))
print("Printed pooled non-CR percent calculated", 100 * 39 / 74)
print("Table 3 last marker counts", re.findall(r"\d+/\d+", u[27][7]))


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


allrecords = references(base, 2)
pm = {
    r.findtext(".//PMID"): " ".join(txt(a) for a in r.findall(".//AbstractText"))
    for r in allrecords.values()
}
for id, phrase in [
    ("16299027", "four complete responses"),
    ("16952043", "no major morphological changes"),
    ("25579756", "one partial remission"),
    ("19745757", "88.8%"),
]:
    print(id, phrase, phrase in pm[id])
assert exact(0, 9, 7, 16) < 0.05 < exact(0, 8, 7, 17)
assert present[27] == (8, 25)
assert (prev + [0, 8, 7, 17] + np.array([0, 0, 1, 1])).tolist() == [2, 19, 39, 74]
print("2019 review 68/244", "68/244" in txt(body(review).getroot()))
laterrow = next(
    r for r in tab(later, "cancers-14-01005-t001") if r[0].startswith("Kuo")
)
print("2022 Table 1", laterrow[2:6], laterrow[8])
print("2022 denominator", "of 92 patients" in txt(body(later).getroot()))
print(
    "Later screening denominator",
    next(r[:7] for r in tab(lv, "T1") if r[0].startswith("Kuo")),
)
for b in (review, xie, later, clinical, lv):
    s = body(b)
    print(
        s.findtext(".//article-id[@pub-id-type='doi']"),
        [
            (r.get("id"), r.findtext("label"))
            for r in s.findall(".//ref")
            if "10.1038/s41598-017-14102-8" in txt(r)
        ],
    )


# Xie 2020 Fig 1 (the overall forest plot). Transcribe 14 study counts and weights.
def forest(k, n0):
    a, n = np.array(
        [
            [2, 8],
            [1, 2],
            [1, 9],
            [5, 6],
            [1, 4],
            [0, 9],
            [3, 3],
            [5, 17],
            [5, 9],
            [3, 6],
            [2, 4],
            [6, 18],
            [16, 28],
            [k, n0],
        ]
    ).T
    # Freeman-Tukey double arcsine with a factor 1/2 and DerSimonian-Laird heterogeneity.
    z = (np.arcsin(np.sqrt(a / (n + 1))) + np.arcsin(np.sqrt((a + 1) / (n + 1)))) / 2
    w = 4 * n + 2
    q = (w * (z - np.average(z, weights=w)) ** 2).sum()
    tau2 = max(0, (q - 13) / (w.sum() - np.inner(w, w) / w.sum()))
    hm = len(n) / (1 / n).sum()
    print(
        "Xie Fig 1 Taiwan row",
        k,
        n0,
        "total events and patients",
        sum(a),
        sum(n),
        "tau^2",
        round(tau2, 6),
        "I^2",
        round(1 - 13 / q, 6),
    )

    def back(y):
        v = math.sin(2 * y)
        return (
            1
            - math.copysign(
                math.sqrt(max(0, 1 - (v + (v - 1 / v) / hm) ** 2)), math.pi / 4 - y
            )
        ) / 2

    for wt in (w, 1 / (1 / w + tau2)):
        mu = np.average(z, weights=wt)
        print(
            "weights",
            np.round(wt * 100 / wt.sum(), 1),
            "estimate, lower, upper",
            *[
                round(back(mu + r / math.sqrt(wt.sum())), 6)
                for r in (0, -1.959964, 1.959964)
            ],
        )


forest(9, 25)
forest(8, 25)
forest(9, 24)

reg = json.loads((base / "registry.json").read_text(encoding="utf8"))
print(
    "Trial search count, posted results",
    reg["totalCount"],
    sum(s.get("hasResults", False) for s in reg["studies"]),
)
print(
    "NTUH protocol IDs and start dates",
    [
        (
            x["identificationModule"]["nctId"],
            x["identificationModule"]["orgStudyIdInfo"]["id"],
            x["statusModule"]["startDateStruct"]["date"],
        )
        for trial in reg["studies"]
        if (x := trial["protocolSection"])["sponsorCollaboratorsModule"]["leadSponsor"][
            "name"
        ].startswith("National Taiwan University")
    ],
)
printed = body(base).findtext(".//ref[@id='CR59']//pub-id[@pub-id-type='doi']")
letter = ET.parse(base / "letter.xml")
assert printed == letter.findtext(".//ArticleId[@IdType='doi']")
print(
    "Ref 59 DOI matches", letter.findtext(".//PMID"), letter.findtext(".//ArticleTitle")
)
