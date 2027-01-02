"""Recount public tables and digitize colored points in Omran et al., 2025.

Usage: python -I audit.py PATH_TO_2025_FILES PATH_TO_2024_FILES
See README for versions, labels and limits. Aggregate outputs only.
"""

from pathlib import Path
import sys, numpy as np, pymupdf as fitz, cv2

src = Path(sys.argv[1])
doc = fitz.open(src / "article.pdf")


def embedded(pg):
    page = doc[pg - 1]
    item = page.get_images()[0]
    im = doc.extract_image(item[0])
    return cv2.imdecode(np.frombuffer(im["image"], dtype=np.uint8), 1)[
        :, :, ::-1
    ].astype(np.int16)


def components(img, mask):
    _, lab, stats, cent = cv2.connectedComponentsWithStats(mask.astype("uint8"))
    return np.c_[cent[1:], stats[1:, 2:]]


def fig2(im):
    R, G, B = im.transpose(2, 0, 1)
    red = (R - G > 87) & (R - B > 76)
    blue = (B - R > 77) & (B - G > 66)
    pts = components(im, red | blue)
    return pts[pts[:, 4] > 50]


import openpyxl as xl, math, itertools
from scipy.stats import (
    norm,
    t,
    fisher_exact,
    chi2_contingency,
    false_discovery_control as bh,
)

book = xl.load_workbook(src / "Table1.xlsx", data_only=True, read_only=True)
de = {
    str(k).strip(): [fc, p, q]
    for k, fc, p, q, *_ in list(book["Table 3"].values)[2:]
    if k
}
corr = {
    label.split()[-1].strip("*"): [
        r,
        p,
        str(ci).replace(",", "."),
        label.strip().endswith("*"),
    ]
    for label, r, ci, p, *_ in list(book["Table 4"].values)[3:]
    if label
}

from scipy.stats import rankdata, spearmanr
from bs4 import BeautifulSoup
import collections

soup = BeautifulSoup((src / "article.xml").read_bytes(), "xml")
tbls = [
    [
        [c.get_text(" ", strip=True) for c in row.select("th,td")]
        for row in table.select("tr")
    ]
    for table in soup.select("table-wrap")
]
rows = tbls[1][2:]
assert len(rows) == len({r[0] for r in rows}) == 25
assert [(i, r[2]) for i, r in enumerate(rows) if len(r) == 9] == [
    (0, "High"),
    (13, "Low"),
]


def col(f):
    return np.array([f(r) for r in rows])


high = np.arange(25) < 13
msi = col(lambda r: r[-3] == "MSI High")
braf = col(lambda r: r[-5] == "V600E")
kras = col(lambda r: r[-6] != "Neg")
pik = col(lambda r: r[-4] != "Neg")
animalis = col(lambda r: "F. animalis" in r[1])


def cross(a, b):
    return np.array([[sum(x & y) for y in (b, ~b)] for x in (a, ~a)])


def holm(probs):
    x = np.array(probs)
    order = x.argsort()
    return np.minimum(1, np.maximum.accumulate(x[order] * np.arange(len(x), 0, -1)))[
        order.argsort()
    ]


print("TABLE 2. Rows high and low, columns present and absent. Two-sided Fisher.")
screen = []
for marker, v in [
    ("MSI-H", msi),
    ("BRAF V600E", braf),
    ("KRAS", kras),
    ("PIK3CA", pik),
    ("F. animalis", animalis),
]:
    counts = cross(high, v)
    p = fisher_exact(counts).pvalue
    screen.append(p)
    print(marker, counts.tolist(), round(p, 7))
print("Holm sensitivity across first four only", holm(screen[:4]).round(6).tolist())
print(
    "MSI Pearson, no continuity correction",
    round(chi2_contingency(cross(high, msi), correction=False).pvalue, 7),
)
print("BRAF within MSI-H and other tumors", cross(msi, braf).tolist())
print(
    "High and KRAS positive, species field",
    list(col(lambda r: r[1])[high & kras].astype(object)),
)
print("MSI by F. animalis entry", cross(animalis, msi).tolist())
omit = []
for i in range(len(rows)):
    keep = np.arange(len(rows)) != i
    omit.append(round(float(fisher_exact(cross(high[keep], msi[keep])).pvalue), 7))
print(
    "MSI all individual omissions (P, number of omissions)",
    sorted(collections.Counter(omit).items()),
)
print("MSI omissions losing P < .05", sum(p >= 0.05 for p in omit))
old = Path(sys.argv[2])


def earlier(k):
    wb = xl.load_workbook(old / f"Table_{k}.xlsx", data_only=True, read_only=True)
    vals = list(wb.worksheets[0].values)[2:]
    wb.close()
    return vals


patients = {r[0]: r for r in earlier(3) if r[0] in {a[0] for a in rows}}
assert len(patients) == 25
print(
    "Assumed same sample keys as 2024. Mean age, sex and site counts",
    round(np.mean([v[1] for v in patients.values()]), 2),
    sorted(collections.Counter(v[2].strip(",") for v in patients.values()).items()),
    sorted(collections.Counter(v[3] for v in patients.values()).items()),
)
proximal = col(
    lambda r: patients[r[0]][3] in ["Cecum", "Ascending colon", "Transverse colon"]
)
# Conditional exact test. Under independence within each location stratum,
# draw MSI cases among high-load tumors with fixed stratum margins.
from scipy.stats import hypergeom

prob = np.array([1.0])
for name, m in [("proximal", proximal), ("other", ~proximal)]:
    table = cross(high[m], msi[m])
    print(name, "high and low by MSI", table.tolist())
    prob = np.convolve(
        prob,
        hypergeom.pmf(np.arange(sum(msi[m]) + 1), sum(m), sum(msi[m]), sum(high[m])),
    )
obs = sum(msi & high)
print(
    "Site-stratified conditional probability-ordered P",
    round(sum(prob[prob <= prob[obs] + 1e-14]), 7),
)
print("Site-stratified upper tail", round(sum(prob[obs:]), 7))

print("\nTABLE 3 and supplementary Tables 3 and 4")
key = lambda s: "IL8" if s == "CXCL8" else s
de = {key(k): v for k, v in de.items()}
star = {k for k, v in corr.items() if v[3]}
print(
    "DE list, correlations, starred, final",
    len(de),
    len(corr),
    len(star),
    len(tbls[2]) - 2,
)
assert len(de) == 84 and len(corr) == 82 and len(star) == 34
assert set(de) & set(corr) == star and all(a[2] < 0.05 for a in de.values())
earlier_hits = {
    r[3] for r in earlier(1) if r[3] and isinstance(r[4], (int, float)) and r[4] < 0.05
}
final = {key(row[-7].split()[0]) for row in tbls[2][2:]}
print(
    "Final vs earlier hit intersection, symmetric difference",
    sorted(final ^ (star & earlier_hits)),
)
assert len(final) == 25 and final == star & earlier_hits
print("Omitted in last step", sorted(star - final))
for subset in [set(corr), star, final]:
    ps = [corr[k][1] for k in sorted(subset)]
    print(
        "one-tail < .05, doubled < .05, doubled = .05, positive r",
        sum(p < 0.05 for p in ps),
        sum(2 * p < 0.05 for p in ps),
        sum(2 * p == 0.05 for p in ps),
        sum(corr[k][0] > 0 for k in subset),
    )
print(
    "Final genes missing .05 after doubling",
    sorted(k for k in final if corr[k][1] * 2 >= 0.05),
)
print(
    "95% intervals spanning zero in final",
    sorted(
        k
        for k in final
        if float(corr[k][2].split()[0]) < 0 < float(corr[k][2].split()[-1])
    ),
)


def tp(r, n):
    return t.sf(r * np.sqrt((n - 2) / (1 - r**2)), n - 2)


rv = np.abs([r for r, p, ci, s in corr.values()])
pv = np.array([p for r, p, ci, s in corr.values()])
for n in range(4, 26):
    # Allow variation of half a unit at the fourth decimal in both columns.
    ok = (tp(rv + 0.00005, n) <= pv + 0.00005) & (tp(rv - 0.00005, n) >= pv - 0.00005)
    if n in (18, 19, 20, 25) or ok.all():
        print(
            "t approximation n, compatible rows, median and maximum absolute P gaps",
            n,
            int(ok.sum()),
            np.round(
                [np.median(abs(tp(rv, n) - pv)), max(abs(tp(rv, n) - pv))], 7
            ).tolist(),
        )
print("15 Figure 2 labels compared with one-tailed supplementary P")
plotgenes = "SPP1 ITGA5 TNFAIP6 CXCL8 CXCL10 CCL3 CCL4 CXCL11 CX3CL1 MIF SOCS3 IL6 PDGFB CLEC5A IDO1".split()
printed = [
    0.0125,
    0.0081,
    0.0122,
    0.0383,
    0.0224,
    0.0034,
    0.0192,
    0.0002,
    0.003,
    0.015,
    0.0198,
    0.0149,
    0.0135,
    0.0186,
    0.0023,
]
print(
    [
        (k, p, corr[key(k)][1])
        for k, p in zip(plotgenes, printed)
        if corr[key(k)][1] != p
    ]
)

# Rank calculations on directly separable Figure 2 panels with 19 points.
# All have the same horizontal variable. CCL4 has legible sample labels.
names = "SPP1 ITGA5 TNFAIP6 CXCL8 CXCL10 CCL3 CCL4 CXCL11 CX3CL1 MIF SOCS3 IL6 PDGFB CLEC5A IDO1".split()

fp = fig2(embedded(9))
label_seq = [25, 18, 7, 21, 14, 9, 2, 11, 4, 12, 23, 22, 1, 24, 6, 15, 19, 3, 13]
cc_labels = ["C%02d" % i for i in label_seq]
included = col(lambda r: r[0] in cc_labels)
print("CCL4 plotted subset by load", cross(included, high).tolist())
print(
    "CCL4 omitted, classified as not detected",
    sum((~included) & col(lambda r: r[1] == "Not detected")),
)
for name, top, bot in [("SPP1", 170, 800), ("CXCL8", 910, 1580), ("CCL4", 1660, 2320)]:
    pts = fp[(fp[:, 0] < 910) & (fp[:, 1] > top) & (fp[:, 1] < bot) & (fp[:, 2] > 6)]
    pts = pts[np.argsort(pts[:, 0])]
    assert len(pts) == 19
    r = spearmanr(pts[:, 0], -pts[:, 1]).statistic
    assert abs(r - corr[key(name)][0]) < 0.00005
    # Explore influence of dropping individual pairs without resampling.
    leave = [
        spearmanr(np.delete(pts[:, 0], i), np.delete(-pts[:, 1], i)).statistic
        for i in range(len(pts))
    ]
    print(
        name,
        len(pts),
        "r, single omission range, min x/y gaps",
        np.round(
            [
                r,
                min(leave),
                max(leave),
                np.diff(pts[:, 0]).min(),
                np.diff(np.sort(pts[:, 1])).min(),
            ],
            5,
        ).tolist(),
    )

# Untied rank-sum distribution from the count of each possible sum of 13 ranks.
from math import comb

ways = np.zeros((14, 326), dtype=np.int64)
ways[0, 0] = 1
for rank in range(1, 26):
    for i in range(min(13, rank), 0, -1):
        ways[i, rank:] += ways[i - 1, :-rank]
mass = ways[13, 91:248]
assert sum(mass) == comb(25, 13) and np.all(mass == mass[::-1])
exact = np.minimum(1, 2 * np.cumsum(mass[:79]) / sum(mass))
u = np.arange(79)
sd = math.sqrt(12 * 13 * 26 / 12)
raw = np.array([v[1] for v in de.values()])
print("DE raw P matching untied U within 0.0000005 of any value, assuming all 13 vs 12")
for method, pp in [
    ("two-sided exact", exact),
    ("normal no correction", 2 * norm.cdf((u - 78) / sd)),
    ("normal continuity", np.minimum(1, 2 * norm.cdf((u - 78 + 0.5) / sd))),
]:
    print(
        method,
        round(pp[0], 9),
        int(np.sum(np.min(abs(raw[:, None] - pp), axis=1) <= 0.0000005)),
        int(sum(raw < pp[0])),
    )
# Reconstruct effective number of comparisons from BH geometry, assuming
# sorted top 84, no missing rejected rows, and the same raw P input.
qvalues = np.array([v[2] for v in de.values()])
print(
    "BH compatibility, complete leading 84 only. No inference on which other probes were tested."
)
fits = []
for m in range(84, 601):
    qhat = bh(raw) * m / len(raw)
    fits.append((float(np.max(np.abs(qvalues - qhat))), m))
print("Best maximum absolute adjusted P discrepancy, family size", min(fits))
# Do not run BH on the selected correlations. Instead vary assumed family
# size, giving all missing rows P=1 in this sensitivity calculation.
# A constructive alternative for DE. Is an additional filter compatible?
# Choose three *synthetic* below-threshold records between adjacent printed
# rows, plus P=1 for all later ranks. Use precision as printed in Table 3.
p0 = np.r_[raw, 0.00318, 0.00696, 0.00818, np.ones(428)]
tol = np.where(raw < 0.00001, 5e-9, np.where(raw < 0.0001, 5e-8, 5e-7))
ranks = np.argsort(np.argsort(p0))[:84] + 1
witness = np.clip(qvalues * ranks / 515, raw - tol * 0.99999, raw + tol * 0.99999)
qfit = bh(np.r_[witness, p0[84:]])[:84]
assert max(abs(qfit - qvalues)) < 5e-7
print(
    "Illustrative 515-test BH fit to DE, synthetic ranks",
    sorted((set(range(1, 88)) - set(ranks.tolist()))),
    "all 84 adjusted values match to six decimals",
    round(max(abs(qfit - qvalues)), 10),
)


# Also test whether any simple first-84 fit is possible allowing for rounding.
def cover(m):
    lower = bh(raw - tol) * m / len(raw)
    upper = bh(raw + tol) * m / len(raw)
    return int(np.sum((lower <= qvalues + 5e-7) & (upper >= qvalues - 5e-7)))


print(
    "Best coverage assuming no gaps (number compatible, m)",
    max((cover(m), m) for m in range(84, 601)),
)
for k in (515, 579):
    for a in [1, 2]:
        adj = bh(np.r_[np.minimum(1, a * pv), np.ones(k - len(pv))])[: len(pv)]
        print(
            "illustrative BH only, m, tails, hits below .05 and their overlap with final",
            k,
            a,
            int(sum(adj < 0.05)),
            [g for g, p in zip(corr, adj) if p < 0.05 and g in final],
        )

print("\nFIGURE 3A. Repeated readouts of SPP1")
from scipy.ndimage import maximum_filter


def getdark(mask, rect):
    l, r, t, b = rect
    piece = mask[t:b, l:r].astype("uint8")
    dt = cv2.distanceTransform(piece, cv2.DIST_L2, 5)
    pairs = np.transpose(np.where((dt == maximum_filter(dt, size=13)) & (dt > 5.8)))
    keep = []
    for y, x in sorted(pairs, key=lambda p: -dt[tuple(p)]):
        if all(np.hypot(x + l - a, y + t - b) > 11.5 for a, b, *_ in keep):
            keep.append((x + l, y + t, round(float(dt[y, x]), 2)))
    return np.array(sorted(keep))


R, G, B = embedded(10).transpose(2, 0, 1)
a, b = [
    getdark(mask, (300, 950, 100, 630))[:, 1]
    for mask in [
        (R > 222) & (G > 82) & (G < 170) & (B < 60),
        (R > 166) & (G < 101) & (B < 79),
    ]
]
assert (len(a), len(b)) == (13, 12)
# y increases down the page. Bounds on the U counting smaller values in high-load samples.
for eps in [0, 1, 2, 3, 4]:
    lo = np.sum(a[:, None] > b + 2 * eps)
    hi = np.sum(a[:, None] >= b - 2 * eps)
    print(
        "SPP1 pixels +/-",
        eps,
        "U range",
        int(lo),
        int(hi),
        "untied 2-sided P range",
        np.round([exact[lo], exact[min(hi, 78)]], 7).tolist(),
    )
for printed in [0.0028, 0.0262]:
    i = np.argmin(abs(exact - printed))
    print(
        "Printed, closest untied U and P, Holm sensitivity on four targets",
        printed,
        int(i),
        round(exact[i], 7),
        holm([printed, 0.0237, 0.0411, 0.06]).round(6).tolist(),
    )

print("\nFIGURE 4B. Within-tumor measurement of ranks across red points")
im = embedded(11)
R, G, B = im.transpose(2, 0, 1)
red = (R - G > 90) & (R - B > 90)
rg4 = [
    (1615, 2480, 265, 908),
    (2696, 3540, 267, 888),
    (1622, 2450, 1394, 2023),
    (2696, 3521, 1420, 2034),
]


def get4(mask, rect):
    l, r, t, b = rect
    a = components(im, mask)
    sel = a[
        (a[:, 4] > 142)
        & (a[:, 0] >= l)
        & (a[:, 0] <= r)
        & (a[:, 1] >= t)
        & (a[:, 1] <= b)
        & (a[:, 2] < 80)
        & (a[:, 3] < 80)
    ]
    return sel[np.argsort(sel[:, 0])]


orders = np.array(list(itertools.permutations(range(1, 8))))
score = (orders - 4) @ np.arange(-3, 4)


def range_for_y(y, tolerance):
    # All strict orders consistent with the vertical intervals. Horizontal
    # ordering cannot change for the tolerances considered here.
    feasible = np.ones(len(orders), bool)
    for i, j in itertools.permutations(range(7), 2):
        if y[i] + 2 * tolerance < y[j]:
            feasible &= orders[:, i] > orders[:, j]
    return np.round(
        [score[feasible].min() / 28, score[feasible].max() / 28], 4
    ).tolist()


for marker, rect in zip(["IDO1", "SPP1", "IL6", "CXCL8"], rg4):
    pts = get4(red, rect)
    assert len(pts) == 7
    x, y = pts[:, :2].T
    rank = rankdata(-y).astype(int)
    for cut in [60, 75, 105, 120, 135, 150]:
        check = get4((R - G > cut) & (R - B > cut), rect)
        assert len(check) == 7 and np.array_equal(rankdata(-check[:, 1]), rank)
    s = int((rank - 4) @ np.arange(-3, 4))
    assert abs(s / 28 - spearmanr(x, -y).statistic) < 1e-8
    hits = sum(abs(score) >= abs(s))
    leave = [spearmanr(np.delete(x, i), np.delete(-y, i)).statistic for i in range(7)]
    print(
        marker,
        "ranks",
        rank.tolist(),
        "rho",
        round(s / 28, 6),
        "two-sided permutation",
        int(hits),
        "/",
        len(orders),
        round(hits / len(orders), 6),
        "leave-one-out",
        np.round([min(leave), max(leave)], 4).tolist(),
    )
    print(
        "Min gaps x and y (px)",
        np.round([np.diff(x).min(), np.diff(np.sort(y)).min()], 2).tolist(),
        "rho ranges with pixel errors of 1 and 3",
        range_for_y(y, 1),
        range_for_y(y, 3),
    )
print(
    "IFNG. Nominal P in 5E inset vs caption. Holm if six macrophage transcript contrasts form one family."
)
for label, ps in [
    ("plot", [0.3149, 0.5000, 0.1025, 0.2517, 0.0330, 0.4044]),
    ("caption", [0.3148, 0.5002, 0.1205, 0.2517, 0.6830, 0.4044]),
]:
    print(label, ps, round(holm(ps)[4], 6))
