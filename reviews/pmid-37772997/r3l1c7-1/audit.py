"""Recount open aggregate evidence for Takeda et al. 2023.
Read only the public data named in README.md. No network requests.
"""

from pathlib import Path
from xml.etree import ElementTree as ET
import sys, re, math, hashlib, html, xlrd
import numpy as np, pandas as pd, openpyxl as xl
from scipy import stats as sc

root, prior, follow = map(Path, sys.argv[1:])


def tsh(i):
    b = xl.load_workbook(
        root / ("crc-23-0179-s%02d.xlsx" % i), read_only=True, data_only=True
    )
    rows = list(b.active.values)
    b.close()
    return rows


a, b, c, e = [tsh(i) for i in [1, 2, 3, 4]]


def cleanrow(row):
    return [v.strip() if isinstance(v, str) else v for v in row]


can = pd.DataFrame(
    [cleanrow(r[:17]) for r in a[3:307]],
    columns="case ms braf kras seq mlh ihc pos amount qty age sex race stage site day vital".split(),
)
ad = pd.DataFrame(
    [cleanrow(r) for r in b[4:36]],
    columns="case typ grade braf kras mlh pos qty amount site age sex".split(),
)


def textpage(p):
    return " ".join("".join(ET.parse(p).getroot().itertext()).split())


for path in sorted(root.glob("crc-23-0179-s0*")):
    alt = root / ("aacr-" + path.name)
    if alt.exists():
        assert path.read_bytes() == alt.read_bytes()
        print(
            path.name,
            "identical in publisher and PMC deposits",
            hashlib.sha256(path.read_bytes()).hexdigest()[:16],
        )


def pub(i):
    s = xlrd.open_workbook(str(root / f"aacr-TABLE_{i}.xls")).sheet_by_index(0)
    return [
        [
            " ".join(html.unescape(re.sub(r"<[a-zA-Z/][^>]*>", "", str(p))).split())
            for p in s.row_values(r)
        ]
        for r in range(s.nrows)
    ]


t1, t2, t3, t4 = map(pub, range(1, 5))
for t in [can, ad]:
    assert t.case.is_unique and not t.isna().any().any()
    assert ((t.pos == "present") == (t.amount > 0)).all()
    assert ((t.pos == "present") == (t.qty > 0)).all()
assert ((can.kras == "no") == (can.seq == "x")).all()
assert len(can) == 304 and len(ad) == 32
from collections import Counter
from math import comb


def exactU(x, y):
    # Assign midranks once, count every allocation of the smaller sample.
    # Twice the ranks make ties exact. Add the largest block last to save space.
    if len(x) > len(y):
        x, y = y, x
    n = len(x)
    N = n + len(y)
    ranks = np.rint(2 * sc.rankdata(np.r_[x, y])).astype(int)
    obs = int(ranks[:n].sum())
    exp = n * (N + 1)
    gap = abs(obs - exp)
    groups = Counter(ranks.tolist()).most_common()
    last, count = groups[0]
    dp = [Counter() for _ in range(n + 1)]
    dp[0][0] = 1
    for value, m in groups[1:]:
        for row in range(n - 1, -1, -1):
            if not dp[row]:
                continue
            for k in range(1, min(m, n - row) + 1):
                w = comb(m, k)
                add = k * value
                dest = dp[row + k]
                for key, size in dp[row].items():
                    dest[key + add] += size * w
    extreme = 0
    mass = 0
    for k in range(min(count, n) + 1):
        mult = comb(count, k)
        for key, size in dp[n - k].items():
            mass += mult * size
            if abs(key + k * last - exp) >= gap:
                extreme += mult * size
    assert mass == comb(N, n)
    return extreme / mass


def ff(t):
    import itertools
    from math import comb, prod

    cells = np.array(t, int)
    sizes = cells.sum(axis=1)
    h = sum(cells[:, 0])

    def nm(a):
        return prod(comb(l, b) for l, b in zip(sizes, a))

    observed = nm(cells[:, 0])
    mass = 0
    for rows in itertools.product(*[range(a + 1) for a in sizes]):
        if sum(rows) == h:
            score = nm(rows)
            if score <= observed:
                mass += score
    return mass / comb(sum(sizes), h)


from scipy.special import expit
from scipy.stats import norm


def logistic(X, y, penalty=True):
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    if X.ndim == 1:
        X = X[:, None]
    X = np.c_[np.ones(len(y)), X]
    b = np.zeros(X.shape[1])

    def comp(b):
        v = X @ b
        p = expit(v)
        var = p * (1 - p)
        info = X.T @ (var[:, None] * X)
        iv = np.linalg.inv(info)
        hat = var * np.sum((X @ iv) * X, axis=1)
        score = X.T @ (y - p + (hat * (0.5 - p) if penalty else 0))
        ll = np.sum(y * v - np.logaddexp(0, v))
        if penalty:
            ll += np.linalg.slogdet(info)[1] * 0.5
        return ll, iv, score

    for i in range(120):
        ll, inv, g = comp(b)
        step = inv @ g
        if np.max(abs(step)) < 1e-10:
            break
        scale = 1.0
        while comp(b + scale * step)[0] < ll - 1e-10 and scale > 1e-7:
            scale *= 0.5
        b += scale * step
    ll, inv, g = comp(b)
    assert np.max(abs(inv @ g)) < 1e-7
    return b, inv


def wald(b, iv, contrast=1):
    v = np.eye(len(b))[contrast] if isinstance(contrast, int) else np.asarray(contrast)
    fc = v @ b
    se = np.sqrt(v @ iv @ v)
    return np.r_[
        np.exp(fc + se * np.array([0, -1.95996398454, 1.95996398454])),
        2 * norm.sf(abs(fc / se)),
    ]


def fmt(q, p=5):
    return " ".join(str(round(float(z), p)) for z in q)


def preds(can):
    return pd.DataFrame(
        dict(
            msi=can.ms == "MSI-H",
            le=can.ms == "L/E",
            mlh=can.mlh == "hypermethylated",
            braf=can.braf == "yes",
            kras=can.kras == "yes",
            site=can.site == "colon",
            stage=can.stage == "regional, distant",
            age=can.age == 1,
            male=can.sex == "male",
            race=can.race == "black",
            pos=can.pos == "present",
        ),
        index=can.index,
    ).astype(int)


v = preds(can)
base = ["site", "stage", "age", "male", "race"]
known = ~can[["stage", "race", "age"]].eq("unknown").any(axis=1)
models = [["le", "msi"], ["msi"], ["mlh"], ["braf"]]


def covariates(mode):
    z = v[base].astype(float).copy()
    keep = known.copy()
    if mode != "complete":
        keep[:] = True
        for field in ["stage", "age", "race"]:
            flag = can[field] == "unknown"
            if mode == "indicator":
                z[field + "_na"] = flag.astype(float)
            elif mode == "mean":
                z.loc[flag, field] = z.loc[~flag, field].mean()
            else:
                z.loc[flag, field] = int(mode)
    return z.loc[keep]


def t2fit(z, k, firth=True):
    tags = models[k] + ["kras"]
    x = v.loc[z.index, tags].join(z)
    b, iv = logistic(x, v.loc[z.index, "pos"], firth)
    return {name: wald(b, iv, i + 1) for i, name in enumerate(x.columns)} | (
        {"msi-le": wald(b, iv, [0, -1, 1] + [0] * (len(b) - 3))} if k == 0 else {}
    )


def ranksurv(days, death, mask):
    d = np.asarray(days, float)
    e = np.asarray(death, bool)
    x = np.asarray(mask, bool)
    u = var = 0
    km = np.ones(2)
    for time in sorted(set(d[e])):
        risk = d >= time
        events = (d == time) & e
        s = risk.sum()
        h = (risk & x).sum()
        m = events.sum()
        a = (events & x).sum()
        if h:
            km[0] *= 1 - a / h
        if s - h:
            km[1] *= 1 - (m - a) / (s - h)
        if s < 2:
            continue
        u += a - m * h / s
        var += h * (s - h) * m * (s - m) / (s * s * (s - 1))
    return [len(d), sum(x), sum(~x), sum(e), *km, sc.chi2.sf(u * u / var, 1)]


def survival():
    for name in ["all", "msi", "mlh", "braf", "kras"]:
        ix = can.day != "unknown"
        if name != "all":
            ix &= v[name] == 1
        q = can[ix]
        print(name, fmt(ranksurv(q.day, q.vital == "dead", q.pos == "present")))


print("\nCancer and adenoma/polyp amounts, public Table S1 column I and S2 column I")
for name, t in [("CRC", can), ("adenoma/polyp", ad)]:
    x = t.amount
    print(
        name,
        "n, positive, total, fraction due to largest entry",
        len(x),
        sum(x > 0),
        round(sum(x), 7),
        round(max(x) / sum(x), 6),
    )
    print("Largest amount, copies at that row", max(x), t.qty[x.idxmax()])
    print("Smallest positive amount", min(x[x > 0]))
print(
    "Detection odds ratio, two-sided Fisher P",
    fmt(sc.fisher_exact([[109, 195], [14, 18]])),
)
for feature in ["amount", "qty"]:
    for positive in [False, True]:
        x, y = [
            t.loc[t.qty > 0 if positive else t.qty >= 0, feature].to_numpy()
            for t in [can, ad]
        ]
        u, p = sc.mannwhitneyu(x, y, method="asymptotic", alternative="two-sided")
        p2 = exactU(x, y)
        if len(np.unique(np.r_[x, y])) == len(x) + len(y):
            checked = sc.mannwhitneyu(
                x, y, method="exact", alternative="two-sided"
            ).pvalue
            assert abs(checked - p2) < 1e-12
            print("Independent untied exact test", round(checked, 10))
        print(
            feature,
            "positive only" if positive else "all",
            "cancer and polyp n, means and medians",
            len(x),
            len(y),
            fmt([x.mean(), y.mean(), np.median(x), np.median(y)], 8),
        )
        print(
            "U, probability of superiority with half weight for ties, asymptotic P, exact P",
            fmt([u, u / (len(x) * len(y)), p, p2], 10),
        )
        if feature == "amount":
            print(
                "Welch comparison of means, exploratory and sensitive to skew",
                fmt(sc.ttest_ind(x, y, equal_var=False)),
            )
            u0 = x[:, None] - y[None, :]
            print(
                "Pairs higher, lower, tied",
                np.sum(u0 > 0),
                np.sum(u0 < 0),
                np.sum(u0 == 0),
            )
            assert u == np.sum(u0 > 0) + 0.5 * np.sum(u0 == 0)
            # Compute all single-record omissions by deleting one row or column of pair scores.
            scores = (u0 > 0) + 0.5 * (u0 == 0)
            vals = np.r_[
                (u - scores.sum(1)) / ((len(x) - 1) * len(y)),
                (u - scores.sum(0)) / ((len(y) - 1) * len(x)),
            ]
            print(
                "Single omission range, probability of superiority",
                fmt([min(vals), max(vals)], 7),
            )
print("Remove the two entries labelled ADC on TA from S2, sensitivity only")
for positive in [False, True]:
    x = can[can.qty > 0 if positive else can.qty >= 0].amount
    pol = ad[ad.typ != "ADC on TA"]
    y = pol[pol.qty > 0 if positive else pol.qty >= 0].amount
    print(
        "n, mean of polyp group, exact two-sided P",
        len(x),
        len(y),
        fmt([y.mean(), exactU(x, y)], 8),
    )
print("Mass/copy sensitivity. One S2 entry has 12 copies at 0.092 pg/ng.")
print("S2 row 28 and comparison rows 17, 31")
for i in [28, 17, 31]:
    row = ad.loc[i - 5]
    if row.amount > 0:
        print(i, row.qty, row.amount, round(row.qty / row.amount, 2))
print(
    "Median S1 copy-to-mass factor among positives",
    round(np.median(can.loc[can.qty > 0, "qty"] / can.loc[can.qty > 0, "amount"]), 3),
)

print("\nWorkbook vs journal main tables. Counts are positive then negative.")


def compare(table, dat, groups, offset):
    for row, mask in groups.items():
        labels = [
            int(field.split()[0]) for field in table[row - 1][offset : offset + 2]
        ]
        found = [int(sum(mask & (dat.pos == s))) for s in ["present", "absent"]]
        print(
            row, table[row - 1][1], labels, found, "DIFF" if labels != found else "ok"
        )
        if offset == 3:
            assert sum(found) == int(table[row - 1][2].split()[0])


a1 = {
    3: can.qty >= 0,
    4: can.ms == "MSS",
    5: can.ms == "L/E",
    6: can.ms == "MSI-H",
    10: can.ms == "MSI-H",
    11: can.ms != "MSI-H",
    13: can.braf == "no",
    14: can.braf == "yes",
    16: v.mlh == 0,
    17: v.mlh == 1,
    19: can.kras == "no",
    20: can.kras == "yes",
    22: can.site == "rectum",
    23: can.site == "colon",
    25: can.stage == "local",
    26: can.stage == "regional, distant",
    27: can.stage == "unknown",
    29: can.age == 0,
    30: can.age == 1,
    31: can.age == "unknown",
    33: can.sex == "female",
    34: can.sex == "male",
    36: can.race == "white",
    37: can.race == "black",
    38: can.race == "unknown",
}
compare(t1, can, a1, 3)
print("S1 MLH1 staining results by methylation status")
print(
    "\n".join(
        line.rstrip() for line in pd.crosstab(can.mlh, can.ihc).to_string().splitlines()
    )
)
print(
    "Non-methylated with loss, S1 Excel row",
    list(map(int, can.index[(can.mlh == "non-methylated") & (can.ihc == "loss")] + 4)),
)
a4 = {
    3: ad.typ == "SSA",
    4: ad.typ != "SSA",
    6: ad.grade == "no dysplasia",
    7: ad.grade == "LGD",
    8: ad.grade.isin(["HGD", "ADC"]),
    10: ad.braf == "no",
    11: ad.braf == "yes",
    13: ad.kras == "no",
    14: ad.kras == "yes",
    16: ad.mlh == "no",
    17: ad.mlh == "yes",
    19: ad.age == 0,
    20: ad.age == 1,
    22: ad.sex == "female",
    23: ad.sex == "male",
}
compare(t4, ad, a4, 2)
for rows in [[3, 4], [6, 7, 8], [10, 11], [13, 14], [16, 17], [19, 20], [22, 23]]:
    ptab = [[int(v.split()[0]) for v in t4[r - 1][2:4]] for r in rows]
    real = [[sum(a4[r] & (ad.pos == s)) for s in ["present", "absent"]] for r in rows]
    print(
        "Table 4, exact P on printed then S2 counts", rows, fmt([ff(ptab), ff(real)], 8)
    )
    if len(real) == 2:
        assert abs(ff(real) - sc.fisher_exact(real).pvalue) < 1e-9
print(
    "Table S4 cited study counts by block, continuation rows excluded",
    sum(isinstance(r[0], int) for r in e[3:16]),
    sum(isinstance(r[0], int) for r in e[18:30]),
)
print("Table S4 row 31, own sample and percentage", e[30][8:10])
cur = textpage(root / "article.xml")
old = textpage(prior / "article.xml")
assert "116 of 304" in old and "five cases" in cur and "109 cases" in cur
print(
    "Earlier cohort vs current positives and minimum difference beyond replacements",
    116,
    109,
    116 - 109 - 5,
)
print("S1 link says 306", "306 cases" in cur)


print("\nUnit audit of Supplementary Figure S2")
import pymupdf as fitz, cv2


def raster(fn):
    doc = fitz.open(root / fn)
    arr = cv2.imdecode(
        np.frombuffer(doc.extract_image(doc[0].get_images()[0][0])["image"], np.uint8),
        1,
    )
    return arr


arr = raster("crc-23-0179-s06.pdf")


def masks(arr):
    b, g, r = cv2.split(arr.astype(float))
    return (g - r > 30) & (g - b > 30) & (g >= 110), (abs(g - r) < 6) & (
        abs(g - b) < 6
    ) & (g < 246) & (g >= 175)


green, grid = masks(arr)

# Calibrate gridlines on the archived raster. The horizontal span is 350 cases
# from x = 239.5 to x = 1463.5. The vertical span is 6 log units.
assert arr.shape == (938, 1552, 3)
assert all(
    grid[:, int(x)].sum() > 500 for x in [239, 414, 589, 764, 939, 1114, 1289, 1463]
)
assert all(grid[int(y), :].sum() > 850 for y in [57, 184, 312, 440, 567, 695, 822])
top, bottom = np.where(green[:, 350])[0][[0, -1]]
zero = (top + bottom) / 2


xx = 239.5 + 3.498 * np.arange(1, 305)


def ypix(vals):
    return 440 - 127.54 * np.log10(vals)


def maskdots(y, rad=11.8):
    # Render union of visible disks in green plotting area
    im = np.zeros_like(green)
    for x, t in zip(xx, y):
        i, j = int(round(x)), int(round(t))
        if j < 13 or j >= len(im) - 13:
            continue
        sy, sx = np.mgrid[-13:14, -13:14]
        im[j - 13 : j + 14, i - 13 : i + 14] |= (sx + i - x) ** 2 + (
            sy + j - t
        ) ** 2 <= rad**2
    return im


def iou(a, b=green):
    return np.logical_and(a, b).sum() / np.logical_or(a, b).sum()


actual = np.sort(can.amount)
offset = 10 ** ((440 - zero) / 127.54)

print("Baseline row, implied added mass", zero, round(offset, 8))
print(
    "Range, log10 of positive mass and copy count",
    fmt(
        [
            np.log10(actual[actual > 0].min()),
            np.log10(actual.max()),
            0,
            np.log10(max(can.qty)),
        ]
    ),
)
for name, vals in [
    ("mass plus offset", actual + offset),
    ("set only zero mass to baseline", np.where(actual == 0, offset, actual)),
    ("one plus copies", np.sort(can.qty) + 1),
    ("copies with implied baseline", np.sort(can.qty) + offset),
]:
    yy = ypix(vals)
    print(
        name,
        "number beyond full vertical axis",
        sum((yy < 57) | (yy > 823)),
        "green pixel intersection/union, radii 11, 11.8, 12.5",
        fmt([iou(maskdots(yy, rad)) for rad in [11, 11.8, 12.5]]),
    )
print("Sensitivity to shifting calibration of zero marker by one pixel")
for delta in [-1, 0, 1]:
    c0 = 10 ** ((440 - zero + delta) / 127.54)
    z0 = np.log10(can.amount + c0)
    print(
        "offset, Table 3 four ORs",
        fmt(
            [c0]
            + [wald(*logistic(z0, v[y]))[0] for y in ["mlh", "msi", "braf", "kras"]],
            7,
        ),
    )
q = np.log10(can.amount + offset)
# Use manually read positions for the ten mean dots in the independent
# publisher PNG as a holdout. A and B have different vertical axes.
import PIL.Image

fig1 = root / "aacr-crc-23-0179_fig1.png"
print("Figure 1 original pixel dimensions", PIL.Image.open(fig1).size)
panels = [
    can.ms == "L/E",
    can.ms == "MSS",
    can.ms == "MSI-H",
    can.ms != "MSI-H",
    v.mlh == 1,
    v.mlh == 0,
    v.braf == 1,
    v.braf == 0,
    v.kras == 1,
    v.kras == 0,
]
for label, ys, origin, unit, keep in [
    (
        "A",
        [372, 407, 339, 395, 330, 393, 353, 391, 378, 393],
        287.5,
        370 / 6,
        can.qty >= 0,
    ),
    (
        "B",
        [814, 833, 802, 826, 789, 825, 812, 822, 824, 818],
        814,
        302 / 6,
        can.qty > 0,
    ),
]:
    print(
        "Figure 1",
        label,
        "in published order. Actual n, graph mean, reconstructed mean, difference in pixels",
    )
    # L/E and MSS together make up non-MSI-H. Pixel coordinates are affine
    # in the plotted log quantity so the same averaging identity holds.
    n1, n2 = (129, 137) if label == "A" else (52, 34)
    predicted = (ys[0] * n1 + ys[1] * n2) / (n1 + n2)
    print(
        "Mean marker y, L/E and MSS pooled vs plotted non-MSI-H, min gap at +/-1.5 px each",
        fmt([predicted, ys[3], abs(predicted - ys[3]) - 3]),
    )
    for mask, y in zip(panels, ys):
        sub = q[mask & keep]
        print(
            len(sub),
            fmt([(origin - y) / unit, sub.mean(), origin - unit * sub.mean() - y], 4),
        )
print(
    "Figure 1 non-overlapping contrasts. Compare with printed probabilities. Kruskal–Wallis, tie-corrected, two groups."
)
for i, j in [(0, 2), (1, 2), (0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]:
    print(
        "groups",
        i + 1,
        j + 1,
        "all and positive only P",
        fmt(
            [
                sc.kruskal(q[panels[i] & sel], q[panels[j] & sel]).pvalue
                for sel in [can.qty >= 0, can.qty > 0]
            ],
            8,
        ),
    )
print(
    "Cancer samples in BOTH KRAS and MSI-H, MLH1 hypermethylated and BRAF groups",
    *[int(sum((v.kras == 1) & (v[y] == 1))) for y in ["msi", "mlh", "braf"]],
)

print(
    "S1 minimum and maximum by mass",
    min(can.loc[can.qty > 0, "amount"]),
    max(can.amount),
)

print(
    "\nFirth logistic sensitivity. Entries in order are OR, 95 percent lower and upper Wald limits, two-sided Wald P."
)
for low, high in [
    (4, 5),
    (4, 6),
    (5, 6),
    (11, 10),
    (13, 14),
    (16, 17),
    (19, 20),
    (22, 23),
    (25, 26),
    (29, 30),
    (33, 34),
    (36, 37),
]:
    s = a1[low] | a1[high]
    beta, iv = logistic(a1[high][s], v.pos[s])
    est = wald(beta, iv)
    cell = [[sum(mask & (v.pos == z)) for z in [1, 0]] for mask in [a1[high], a1[low]]]
    (aa, bb), (cc, dd) = np.asarray(cell) + 0.5
    assert abs(est[0] - aa * dd / (bb * cc)) < 1e-6
    print(t1[high - 1][1], "versus", t1[low - 1][1], fmt(est, 6))
for mode in ["complete", "indicator", "mean", 0, 1]:
    z = covariates(mode)
    print("Table 2, unknown coding", mode, "n", len(z))
    for j in range(4):
        res = t2fit(z, j)
        print("Model", j + 1, "KRAS", fmt(res["kras"]))
        if mode in ["complete", "indicator"]:
            for key, stats in res.items():
                if key != "kras":
                    print(" ", key, fmt(stats, 4))
    # Check sensitivity to one removal in the complete-case sample.
    if mode == "complete":
        for j in range(4):
            loo = np.stack([t2fit(z.drop(ix), j)["kras"] for ix in z.index])
            print(
                "Model",
                j + 1,
                "KRAS omit one, smallest OR, largest OR, largest P",
                fmt([loo[:, 0].min(), loo[:, 0].max(), loo[:, 3].max()]),
            )
print("Table 2 site interval for model 2", t2[17][6:11])
print("Table 2 MSI comparator labels", [(r[0], r[2], r[5]) for r in t2[4:7]])
print(
    "Table 3 Firth models with reconstructed mass scale. Recompute, then compare to printed OR, CI and P."
)
for m, y in enumerate(["mlh", "msi", "braf", "kras"]):
    print(y, fmt(wald(*logistic(q, v[y])), 7), t3[3][1 + 3 * m : 4 + 3 * m])
    print(" log10(1+copies)", fmt(wald(*logistic(np.log10(1 + can.qty), v[y])), 6))
    print(" positives only", fmt(wald(*logistic(q[can.qty > 0], v[y][can.qty > 0])), 6))
    for mode in ["complete", "indicator"]:
        z = covariates(mode)
        xx = q.loc[z.index].to_frame("mass").join(z)
        print(
            " ",
            mode,
            fmt(wald(*logistic(xx, v.loc[z.index, y])), 6),
            t3[5][1 + 3 * m : 4 + 3 * m],
        )
print(
    "Direct odds of BRAF versus KRAS among mutually exclusive mutation-positive tumors per unit increase in reconstructed log load"
)
for mask in [can.qty >= 0, can.qty > 0]:
    s = (v.braf + v.kras == 1) & mask
    print(sum(s), fmt(wald(*logistic(q[s], v.braf[s])), 6))
print("Table S3, unadjusted and complete cases")
for i, j, st in [(0, 2, 3), (1, 2, 7), (1, 0, 11)]:
    s = panels[i] | panels[j]
    for adjusted in [False, True]:
        mask = (s & known) if adjusted else s
        x = q[mask].to_frame("mass")
        if adjusted:
            x = x.join(v.loc[mask, base])
        print(
            i + 1,
            j + 1,
            sum(mask),
            fmt(wald(*logistic(x, panels[j][mask]))),
            c[9 if adjusted else 7][st : st + 3],
        )
print("S3 repeated P for MSS versus MSI-H", c[7][9], c[9][9])
print(
    "Figure S3 survival, n, bacterial positive, negative, deaths, last survival in positive and negative groups, log-rank P"
)
survival()


print(
    "\nCohort by mutation interaction, exploratory given the different measurement settings"
)
for tag in ["braf", "kras"]:
    z = pd.concat([can[[tag, "pos"]], ad[[tag, "pos"]]], ignore_index=True)
    carrier = (z[tag] == "yes").astype(int)
    cancer = (z.index < len(can)).astype(int)
    print(
        tag,
        fmt(
            wald(
                *logistic(
                    np.c_[carrier, cancer, carrier * cancer],
                    (z.pos == "present").astype(int),
                ),
                3,
            ),
            6,
        ),
    )
print("Check the later quotation against raw counts in both directions")
xml = ET.parse(follow / "article.xml")
tabrows = xml.findall('.//table-wrap[@id="Tab4"]//tr')
assert len(tabrows) == 11


def txt(row):
    return ["".join(x.itertext()).strip() for x in row]


def totals(name, start):
    j = txt(tabrows[0]).index(name)
    # In the XML, a category heading spans multiple physical rows.
    a = [
        int(txt(tabrows[k])[j if k == start else j - 1])
        for k in range(start, start + 4)
    ]
    return np.reshape(a, (2, 2))


print("Each row shows carriers and noncarriers by bacterial detection status.")
for sym in ["KRAS", "BRAF"]:
    yes = can[sym.lower()] == "yes"
    m = v.pos == 1
    tab = np.array([[sum(yes & m), sum(~yes & m)], [sum(yes & ~m), sum(~yes & ~m)]])
    print(sym, "Takeda", tab.tolist())
    print(
        "Bacterium positive and negative among mutation carriers",
        fmt(100 * tab[:, 0] / tab[:, 0].sum(), 3),
    )
    print(
        "Mutation rate among bacterium positive and negative",
        fmt(100 * tab[:, 0] / tab.sum(1), 3),
    )
    print("Fisher OR and P", fmt(sc.fisher_exact(tab)))
    cc = totals(sym, 1)
    spor = totals(sym, 6)
    z = cc + spor
    assert z.sum(axis=1).tolist() == [28, 33]
    print(
        "Dregelies Table 4, colitis-associated then sporadic",
        cc.tolist(),
        spor.tolist(),
    )
    print(
        "Their own pooled percentages and Fisher OR, P",
        fmt(100 * z[:, 0] / z.sum(1), 3),
        fmt(sc.fisher_exact(z)),
    )
    logratio = lambda m: math.log(m[0, 0] * m[1, 1] / (m[0, 1] * m[1, 0]))
    delta = logratio(tab) - logratio(z)
    se = math.sqrt((1 / tab).sum() + (1 / z).sum())
    print(
        "Exploratory between-study ratio of crude ORs, Wald interval and P",
        fmt(
            [
                *np.exp(delta + np.array([0, -1.959964, 1.959964]) * se),
                2 * norm.sf(abs(delta / se)),
            ],
            6,
        ),
    )


# Verify a full multivariable fit using a numerical derivative of the
# penalized log likelihood independent of the adjusted-score formula.
def verification():
    X = v.loc[known, models[0] + ["kras"] + base]
    y = v.loc[known, "pos"].to_numpy()
    beta, _ = logistic(X, y)
    mat = np.c_[np.ones(len(y)), X.to_numpy()]

    def objective(b):
        score = mat @ b
        weight = expit(score) * expit(-score)
        val = (np.logaddexp(0, score) - y * score).sum() - 0.5 * np.linalg.slogdet(
            (mat.T * weight) @ mat
        )[1]
        return val

    h = 1e-5
    err = max(
        abs((objective(beta + h * d) - objective(beta - h * d)) / (2 * h))
        for d in np.eye(len(beta))
    )
    assert err < 1e-6
    print(
        "Independent finite difference check of adjusted score passed at tolerance 1e-6"
    )


verification()
