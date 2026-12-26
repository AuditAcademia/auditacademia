"""Lin et al. (2026), 62 contributing estimates, 16 syntheses and version checks.
All hand-transcribed Figure 2-6 rows below are checked against marker positions.
Each tuple is [reference number, log odds ratio, standard error].
"""

import sys, re, math, collections, io, itertools
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import openpyxl, numpy as np, pymupdf as fitz
from PIL import Image
from scipy.stats import t as student, linregress, norm, chi2
from scipy import ndimage

root, cho, poland, moore, zhou, moelans, hak, huang, chu, poland2, liu, cite1, cite2 = (
    map(Path, sys.argv[1:])
)


def txt(e):
    return " ".join("".join(e.itertext()).split())


def parse(d):
    return ET.parse(d / "article.xml")


def tables(base):
    return [
        [
            [txt(td) for td in row if td.tag in ("td", "th")]
            for row in tab.findall(".//tr")
        ]
        for tab in parse(base).findall(".//table-wrap/table")
    ]


def docfile(i):
    return next(root.glob(f"*_MOESM{i}_ESM.*"))


def doctables(f):
    from zipfile import ZipFile

    root = ET.fromstring(ZipFile(f).read("word/document.xml"))
    return [
        [
            [
                "".join(u.text or "" for u in c.iter() if u.tag.endswith("}t"))
                for c in r.findall("{*}tc")
            ]
            for r in x.findall("{*}tr")
        ]
        for x in root.findall(".//{*}tbl")
    ]


def doctext(f):
    xml = ET.fromstring(ZipFile(f).read("word/document.xml"))
    return " ".join(txt(p) for p in xml.findall(".//{*}p"))


def compact(a):
    return " ".join(f"{x:.6g}" for x in a)


grp = {
    "EBV": [
        [8, 0.2205, 0.5731],
        [18, 0.1972, 0.3621],
        [17, 1.3545, 0.6306],
        [14, 2.687, 1.121],
    ],
    "MSI": [[14, -1.5899, 0.6], [8, -0.6836, 0.5649], [18, -0.0149, 0.3392]],
    "CIN": [[14, -0.4029, 0.1727], [18, -0.635, 0.1701], [8, -0.2356, 0.2985]],
    "GS": [[14, 0.7465, 0.2084], [18, 0.492, 0.1491], [8, 0.3182, 0.2734]],
    "CDH1": [
        [8, 0.8512, 0.3194],
        [15, -1.665, 1.5192],
        [30, 1.1294, 0.4961],
        [18, 1.196, 0.1488],
        [13, 0.7993, 0.2856],
        [14, 0.7912, 0.2698],
        [31, 1.9216, 0.2199],
        [27, 3.843, 0.7496],
    ],
    "TP53": [
        [8, -0.4446, 0.2772],
        [30, -0.4238, 0.417],
        [18, -0.077, 0.1274],
        [13, 0.2645, 0.239],
        [14, -0.3242, 0.169],
    ],
    "ARID1A": [
        [8, -0.0835, 0.3825],
        [13, -0.7745, 0.3621],
        [18, 0.2351, 0.1575],
        [14, -0.4102, 0.2485],
        [30, -1.171, 0.7411],
    ],
    "PIK3CA": [[14, -0.0485, 0.2856], [18, -0.4036, 0.229], [8, 0.352, 0.4437]],
    "KRAS": [[8, 1.3552, 0.8133], [14, -0.236, 0.242]],
    "HER2": [
        [28, -0.3554, 0.3953],
        [24, -2.3476, 0.7676],
        [19, -0.6061, 0.5692],
        [17, -0.5506, 0.9442],
        [14, -0.5116, 0.21],
        [10, -0.6496, 0.1538],
    ],
    "dMMR": [[17, -3.5391, 1.4813], [10, -1.284, 0.5125], [19, -1.1666, 0.6328]],
    "ECAD": [[23, 0.6052, 0.2871], [19, -0.9676, 0.4439], [32, -7.3271, 1.4322]],
    "p53": [
        [23, -0.7354, 0.2922],
        [32, 0.2768, 0.4893],
        [33, -0.7154, 0.3083],
        [19, -0.6707, 0.3723],
    ],
    "COX2": [[23, -2.8874, 0.3868], [19, -0.327, 0.407], [26, -0.4925, 0.4562]],
    "CEA": [
        [29, -0.7661, 0.1945],
        [25, -0.8069, 0.2033],
        [21, -1.0781, 0.162],
        [20, -0.6965, 0.1738],
    ],
    "CA199": [[25, -0.3575, 0.1822], [21, -0.4082, 0.1459], [20, -0.145, 0.1932]],
}
printed = {
    "EBV": [2.19, 0.92, 5.24, 0.409],
    "MSI": [0.52, 0.21, 1.29, 0.416],
    "CIN": [0.62, 0.5, 0.77, 0],
    "GS": [1.71, 1.37, 2.12, 0],
    "CDH1": [3.44, 2.85, 4.16, 0.556],
    "TP53": [0.86, 0.73, 1.02, 0.02],
    "ARID1A": [0.92, 0.73, 1.16, 0.146],
    "PIK3CA": [0.84, 0.6, 1.16, 0.026],
    "KRAS": [0.9, 0.57, 1.42, 0.906],
    "HER2": [0.54, 0.43, 0.67, 0],
    "dMMR": [0.25, 0.12, 0.53, 0],
    "ECAD": [0.13, 0.01, 1.61, 4.211],
    "p53": [0.56, 0.39, 0.82, 0.025],
    "COX2": [0.29, 0.05, 1.55, 2.042],
    "CEA": [0.43, 0.36, 0.51, 0.004],
    "CA199": [0.72, 0.6, 0.88, 0],
}
orig = [
    [8, 1.1902, 0.3437],
    [15, -1.3824, 1.5396],
    [27, 3.843, 0.7496],
    [30, 1.1186, 0.5221],
    [18, 1.196, 0.1488],
    [13, 0.7993, 0.2856],
    [31, 1.9216, 0.2199],
    [14, 0.7912, 0.2698],
]


# printed rows hold OR, lower, upper and tau squared. Printed values below .001
# are set to zero for this comparison. orig is preprint p. 15 CDH1.
# Use horizontal axis ticks in the original PDF, no estimation from screenshots.
# The first three panels span .01-100 from outer tick to outer tick. The
# fourth and fifth have endpoints .001/1000 and .5/2 respectively.
def figure_checks(pdf, groups):
    names = list(groups)
    for pg, first, last, end in [
        (6, 0, 4, 100),
        (7, 4, 9, 100),
        (8, 9, 11, 100),
        (9, 11, 14, 1000),
        (9, 14, 16, 2),
    ]:
        dr = pdf[pg - 1].get_drawings()
        region = lambda r: r.x0 > 290 and (pg != 9 or ((r.y0 < 370) == (first == 11)))
        axes = [
            d
            for d in dr
            if d["type"] == "s" and region(d["rect"]) and d["rect"].height > 64
        ]
        (axis,) = axes
        centre = axis["items"][0][1].x
        length = axis["items"][1][2].x - axis["items"][1][1].x

        def convert(x):
            return (x - centre) * 2 * np.log(end) / length

        squares = sorted(
            [
                d["rect"]
                for d in dr
                if region(d["rect"])
                and len(d["items"]) == 1
                and d["fill"]
                and d["fill"][:2] == (1.0, 0.0)
                and d["rect"].width > 0.1
            ],
            key=lambda r: r.y0,
        )
        diamonds = sorted(
            [
                d["rect"]
                for d in dr
                if region(d["rect"])
                and len(d["items"]) == 4
                and d["fill"]
                and d["fill"][0] == 0
                and d["rect"].width > 0.1
            ],
            key=lambda r: r.y0,
        )
        assert len(diamonds) == last - first and len(squares) == sum(
            len(groups[k]) for k in names[first:last]
        )
        print(
            "FIGURE",
            pg,
            "centres and weights from square areas. Predicted versus drawn confidence interval endpoints in log units.",
        )
        for key, rect in zip(names[first:last], diamonds):
            arr = np.array(groups[key])
            rows = squares[: len(arr)]
            del squares[: len(arr)]
            area = np.array([r.get_area() for r in rows])
            err = np.max(abs([convert((r.x0 + r.x1) / 2) for r in rows] - arr[:, 1]))
            obs = np.array([convert(rect.x0), convert(rect.x1)])
            summary = {}
            for tname, tau in [("common", 0), ("printedTau", printed[key][-1])]:
                w = 1 / (arr[:, 2] ** 2 + tau)
                pred = np.average(arr[:, 1], weights=w) + np.array(
                    [-1.96, 1.96]
                ) / np.sqrt(w.sum())
                summary[tname] = np.round(
                    [np.max(abs(pred - obs)), max(abs(w / sum(w) - area / sum(area)))],
                    6,
                ).tolist()
            print(
                key,
                "n",
                len(rows),
                "max logOR deviation",
                round(err, 6),
                "diamond",
                np.round(np.exp(obs), 4),
                "max log-CI and weight deviations",
                summary,
            )


from scipy.optimize import minimize_scalar


def reml(x, se):
    def f(tau):
        q = 1 / (se**2 + tau)
        m = np.average(x, weights=q)
        return -np.log(q).sum() + np.log(q.sum()) + (q * (x - m) ** 2).sum()

    sol = minimize_scalar(f, bounds=(0, 25), method="bounded", options={"xatol": 1e-12})
    return sol.x if sol.fun < f(0) else 0.0


def vals(ar, method, confidence=0.95):
    ids, y, s = np.asarray(ar, dtype=float).T
    n = len(ids)
    w = 1 / s**2
    m = np.average(y, weights=w)
    q = sum(w * (y - m) ** 2)
    i2 = max(0, 1 - (n - 1) / q) * 100 if q else 0
    ph = chi2.sf(q, n - 1)
    dl = max(0.0, (q - n + 1) / (sum(w) - w @ w / sum(w))) if n > 1 else 0
    if method == "rule":
        method = "REML" if i2 > 50 or ph < 0.10 else "common"
    if method == "REML":
        v = reml(y, s)
    elif method == "DL":
        v = dl
    elif method == "common":
        v = 0.0
    else:
        v = float(method)
    a = 1 / (s**2 + v)
    p = np.average(y, weights=a)
    se = 1 / np.sqrt(sum(a))
    z = norm.ppf((1 + confidence) / 2)
    test = norm.sf(abs(p / se)) * 2
    return np.r_[
        np.exp(p), np.exp(p - z * se), np.exp(p + z * se), test, q, ph, i2, v, se
    ]


def egger(ar):
    _, y, s = np.array(ar).T
    f = linregress(1 / s, y / s)
    return student.sf(abs(f.intercept / f.intercept_stderr), len(y) - 2) * 2


def omit(ar, *labels):
    return [a for a in ar if a[0] not in labels]


def loo(ar, method):
    return np.array([vals(omit(ar, line[0]), method) for line in ar])


pdf = fitz.open(root / "article.pdf")
figure_checks(pdf, grp)
print("Rows", sum(map(len, grp.values())), "outcomes", len(grp))
print("OR lower upper P Q Qp I2 tau2 SE. Rule uses REML if Qp<.10 or I2>50%.")
modelrows = []
for k, a in grp.items():
    r = printed[k]
    com = vals(a, "common")
    declared = com[5] < 0.10 or com[6] > 50
    at = vals(a, r[-1])
    print(k, "paper", *r, "random required", declared)
    print("fixed", k, compact(com))
    print("using-printed-variance", k, compact(at))
    print("rule", k, compact(vals(a, "rule")))
    print("DL", k, compact(vals(a, "DL")))
    print("REML", k, compact(vals(a, "REML")))
    for num, b, se in a:
        print("INPUT", k, num, b, se, r[-1])
    minhw = 1.96 * np.sqrt(r[-1] / len(a))
    print(
        "Observed vs minimum normal 95% log half-width for reported variance",
        k,
        compact([np.log(r[2] / r[1]) / 2, minhw]),
    )
    if len(a) > 2:
        for option in ["common", "rule"]:
            l = loo(a, option)
            print(
                "Leave one out",
                k,
                option,
                "OR limits, largest P, n P>=.05",
                compact(
                    [min(l[:, 0]), max(l[:, 0]), max(l[:, 3]), sum(l[:, 3] >= 0.05)]
                ),
            )
    modelrows.append(vals(a, "rule"))
print(
    "Preprint CDH1 fixed, REML, two exclusions",
    *[
        compact(vals(a, m))
        for a, m in [(orig, "common"), (orig, "REML"), (omit(orig, 31, 27), "common")]
    ],
)
for k, a in [("CDH1", grp["CDH1"]), ("ARID1A", grp["ARID1A"]), ("KRAS", grp["KRAS"])]:
    print("Weight comparison %", k)
    for opt in [0, printed[k][-1]]:
        w = 1 / (np.array(a)[:, 2] ** 2 + opt)
        print(opt, compact(w / w.sum() * 100))
# Rounding of the printed log values, SE and tau2 cannot produce the observed CDH1 width.
for k in ("CDH1", "ARID1A", "KRAS"):
    ar = grp[k]
    for method in ("fixed", "random"):
        interval = []
        for dv in (
            [0]
            if method == "fixed"
            else [printed[k][-1] - 0.0005, printed[k][-1] + 0.0005]
        ):
            for delta in itertools.product([-0.00005, 0.00005], repeat=len(ar)):
                b = np.array(ar)
                b[:, 2] += delta
                z = vals(b, dv)
                interval.extend([z[:3] * np.exp(-0.00005), z[:3] * np.exp(0.00005)])
        print(
            "Rounding corners",
            k,
            method,
            compact(np.min(interval, axis=0)),
            compact(np.max(interval, axis=0)),
        )
# All 16 estimates are checkable. Conditional on rounded inputs.
print("Sensitivity under uniform adjustment across 16 summary tests")
pvals = np.array(modelrows)[:, 3]
order = pvals.argsort()
print(
    "Holm below .05",
    np.array(list(grp))[order][
        np.maximum.accumulate(np.arange(len(order), 0, -1) * pvals[order]) < 0.05
    ],
)
# Show the standard six-study Egger test and the same calculation with all eight.
for k in ["CA199", "CDH1", "CEA", "CIN", "dMMR", "GS", "HER2", "p53"]:
    print("Egger", k, f"{egger(grp[k]):.8f}")
for version, a in [("pre", orig), ("journal", grp["CDH1"])]:
    for count in [8, 6]:
        rows = a if count == 8 else omit(a, 31, 27)
        print(
            "CDH1",
            version,
            count,
            "Egger",
            round(egger(rows), 7),
            "fixed",
            compact(vals(rows, "common")),
        )
        print("CDH1", version, count, "leave one out reselect rule")
        for one, row in zip(rows, loo(rows, "rule")):
            print(one[0], compact(row[:4]))
six = omit(grp["CDH1"], 31, 27)
s3 = fitz.open(docfile(3))[0].get_text().replace("−", "-")
for _, b, se in six:
    assert f"{b:.4f}" in s3 and f"{se:.4f}" in s3
print(
    "Supplement 3 confirms the six revised estimates. Heterogeneity after all 28 possible pairs of omissions."
)
for x, y in itertools.combinations(grp["CDH1"], 2):
    a = omit(grp["CDH1"], x[0], y[0])
    print("Pair", x[0], y[0], compact(vals(a, "rule")[:7]))


def extractdots(root):
    with ZipFile(docfile(5)) as z:
        names = [n for n in z.namelist() if n.endswith(".tiff")]
        # Panel B, Egger plot. High-contrast 9-15 px connected symbols away from text and axes.
        buf = z.read(names[1])
    im = Image.open(io.BytesIO(buf))
    assert im.size == (3969, 5613)
    ink = np.asarray(im.convert("L")) < 125
    coords = []
    for r, c in ndimage.find_objects(
        ndimage.label(ink[425:1065, 2380:3500], np.ones((3, 3)))[0]
    ):
        if 9 <= r.stop - r.start < 16 and 9 <= c.stop - c.start < 16:
            coords.append((2380 + (c.start + c.stop) / 2, 425 + (r.start + r.stop) / 2))
    return np.array(coords)


dots = extractdots(root)
print("Supplement 5 S4B centroids", dots, "N", len(dots))
for lab, ar in [("preprint", orig), ("published", grp["CDH1"])]:
    ar0 = omit(ar, 27, 31)
    ii, b, s = np.array(ar0).T
    # Zero ticks x=2312, y=934; x=8 at 3612, y=10 at 415.
    predicted = np.column_stack((2312 + 162.5 / s, 934 - 51.9 * b / s))
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist

    error = cdist(predicted, dots)
    i, z = linear_sum_assignment(error)
    print(
        lab,
        "six rows, reference by reference, centroids vs predictions in pixels",
        list(zip(ii[i].astype(int).tolist(), np.round(error[i, z], 2).tolist())),
    )

import numpy as np, math


def log_se(a, b, c, d):
    cells = np.array([a, b - a, c, d - c], float)
    if cells.min() == 0:
        cells += 0.5
    return np.log(cells) @ [1, -1, -1, 1], np.sqrt(np.sum(1 / cells))


def invert(n, m, theta, se):
    # derive feasible second event counts from odds ratio intervals
    a = np.arange(n + 1)
    res = set()
    for corr in (0, 0.5):
        q = (a + corr) / (n - a + corr + 1e-30)
        for shift in [0, 0.00005, -0.00005]:
            c = np.clip(
                np.rint((m + 2 * corr) * q / (np.exp(theta + shift) + q) - corr), 0, m
            )
            valid = (corr == 0.5) == ((a == 0) | (a == n) | (c == 0) | (c == m))
            ix = np.flatnonzero(valid)
            rows = np.stack([a, n - a, c, m - c], axis=1)[ix] + corr
            mask = (abs(np.log(rows) @ [1, -1, -1, 1] - theta) <= 0.00005001) & (
                abs(np.sum(1 / rows, axis=1) ** 0.5 - se) <= 0.00005001
            )
            for j0 in ix[mask]:
                res.add((int(a[j0]), int(c[j0])))
    return sorted(res)


NN = {}
for t in tables(root)[0][1:]:
    num = int(re.search(r"\[\s*(\d+)", t[0])[1]) if "[" in t[0] else 10
    y = int(t[4])
    NN[num] = [y, int(t[3].replace(",", "")) - y]

print(
    "Table 1 studies, row total and early total",
    len(NN),
    sum(map(sum, NN.values())),
    sum(n for n, m in NN.values()),
)
t1, t2 = tables(root)
nos = doctables(docfile(2))[0][2:]
for rec, tt in zip(nos, t1[1:]):
    assert rec[0] in tt[0] and sum(map(int, rec[1:-1])) == int(rec[-1]) == int(
        tt[-1]
    ), (rec, tt)
print(
    "NOS number and sum, mean",
    len(nos),
    sum(int(r[-1]) for r in nos),
    np.mean([int(r[-1]) for r in nos]),
)
srch = doctext(docfile(1))
hits = [int(s.replace(",", "")) for s in re.findall(r"retrieved:\s*([\d,]+)", srch)]
print(
    "Search S1",
    hits,
    sum(hits),
    "repeated OR",
    srch.count("OR OR"),
    "Figure 1",
    sum([853, 6283, 14955]),
)
print(
    "Figure 1 screening categories",
    sum([4618, 10314, 330, 406, 158, 1730, 1]),
    "text minus exclusions",
    22091 - 4424 - 17557 - 88,
    "diagram",
    22091 - 4424 - 17557 - 89,
)
for j in [6, 7]:
    mat = doctables(docfile(j))[0]
    print(
        "PRISMA",
        j,
        len(mat),
        "rows",
        [
            (r[0], r[-1])
            for r in mat
            if r[0] in ("Funding", "Registration", "Registration and protocol")
        ],
    )
for r in t2[1:]:
    for item in r[1:-1]:
        m = re.search(r"(\d+)/(\d+)\s*\(([\d.]+)%", item)
        if m:
            a, b, p = map(float, m.groups())
            if abs(100 * a / b - p) > 0.05001:
                print("Table 2 percentage mismatch", r[0], item, 100 * a / b)
print(
    "Count reconstruction with denominators from Table 1. Compatibility is not proof of extraction."
)
hits = 0
for k, ar in grp.items():
    for key, y, s in ar:
        pair = invert(*NN[key], y, s)
        hits += bool(pair)
        print(
            "COMPARE",
            k,
            key,
            *NN[key],
            pair,
            ("Lumish profiled N=196,706 " + str(invert(196, 706, y, s)))
            if key == 14
            else "-",
        )
print("Compatible on Table 1 cohort sizes", hits)


def contrast(k, ref, cells, label):
    est = log_se(*cells)
    pub = np.array(next(x[1:] for x in grp[k] if x[0] == ref))
    print(
        "SOURCE",
        k,
        ref,
        label,
        *cells,
        "logOR SE",
        compact(est),
        "published",
        compact(pub),
        "match",
        np.max(abs(est - pub)) < 0.0000501,
    )
    return [ref, *est]


def rerun(k, updated, exclude=(), which=None):
    a = [updated.get(r[0], r) for r in omit(grp[k], *exclude)]
    print("REFIT", k, which or sorted(updated), "omit", exclude)
    for option in ("common", "REML", "rule"):
        print(option, compact(vals(a, option)))
    return a


def rowsCho(i, sh):
    b = openpyxl.load_workbook(
        next(cho.glob(f"*Table_S{i}.xlsx")), data_only=True, read_only=True
    )
    ans = list(b.worksheets[sh].values)[3:]
    b.close()
    return ans


def choid(x):
    return str(x).lstrip("0")


s3 = rowsCho(3, 0)
cgenes = ["CDH1", "TP53", "ARID1A", "KRAS", "PIK3CA"]
crows = collections.defaultdict(list)
for i in [0, 1]:
    s4 = rowsCho(4, i)[: [109, 115][i]]
    s1 = rowsCho(1, 2 + i)
    sex = {choid(r[0]): r[3 - i] for r in s1}
    print(
        "Cho S4 IDs, S1 IDs, sex",
        len(s4),
        len(s1),
        sorted(collections.Counter(sex.values()).items()),
        "classified",
        sorted(collections.Counter(str(r[-1]) for r in s4).items()),
    )
    print("Age range", min(int(x[4 - i]) for x in s1), max(int(x[4 - i]) for x in s1))
    for k in cgenes:
        row = [
            r for r in s3 if str(r[0]).startswith(["EODGC", "LODGC"][i]) and r[12] == k
        ]
        ids = {choid(r[0].split("-")[1]) for r in row}
        print(
            k,
            "rows, people",
            len(row),
            len(ids),
            "sex",
            sorted(collections.Counter(sex[j] for j in ids).items()),
        )
        if k == "CDH1":
            seq = {choid(r[0]) for r in s4 if r[3 - i]}
            print("S3 vs S4 discordant IDs count", len(ids ^ seq))
        crows[k].extend([len(ids), len(sex)])
sub = {k: contrast(k, 8, crows[k], "Cho S3 people") for k in cgenes}
for k, ab in [("CDH1", [36, 109, 20, 115]), ("KRAS", [7, 109, 2, 115])]:
    contrast(k, 8, ab, "candidate count")
a = rerun("CDH1", {8: sub["CDH1"]})
print("Egger after Cho substitution full and six", egger(a), egger(omit(a, 31, 27)))
rerun("CDH1", {8: sub["CDH1"]}, [27, 31])
rerun("CDH1", {8: sub["CDH1"]}, [15, 27, 31])
rerun("KRAS", {8: sub["KRAS"]})


def mach(base):
    doc = fitz.open(base / "cancers-12-01981-s001.pdf")
    text = " ".join(p.get_text() for p in doc)
    rows = re.findall(
        r"(?:>|≤)\s*45\s+(CGC|EOGC)\s+(.*?)Surgical\s+resection", text, re.S
    )
    print("S1 Machlowska", len(rows))
    for label in ["EOGC", "CGC"]:
        calls = [re.findall("rs[0-9]+", z) for u, z in rows if u == label]
        print(
            "histology by age",
            label,
            sorted(
                collections.Counter(z.split()[0] for x, z in rows if x == label).items()
            ),
        )
        print(
            label,
            len(calls),
            "any rsID",
            sum(bool(c) for c in calls),
            "in-frame label",
            sum("rs761309816" in c for c in calls),
            "by allele",
            sorted(collections.Counter(a for c in calls for a in c).items()),
        )


mach(poland)
contrast("CDH1", 15, [31, 35, 18, 18], "any listed ID, add .5 to each cell")
h = tables(hak)[2]
counts = np.array([[int(r[1]), int(r[3])] for r in h[7:11]])
print("Hakkaart positive/negative by age", counts.tolist(), "all diffuse", h[12])
contrast(
    "CDH1",
    27,
    [counts[0, 0], sum(counts[0]), sum(counts[1:, 0]), counts[1:].sum()],
    "inherited",
)
print(
    "Hakkaart implied age split of diffuse if 20 younger diffuse as tabulated",
    14,
    20,
    int(h[12][1]) - 14,
    int(h[12][1]) + int(h[12][3]) - 20,
)
contrast("CDH1", 31, [50, 110, 96, 883], "Choi printed counts")
# Checks against two Research Square versions. The scatter above is from the journal.
for fn, idx in [("lin-pre.pdf", [15]), ("choi-pre.pdf", [3, 4])]:
    pr = fitz.open(root / fn)
    print(fn, re.findall(r"10\.21203/[0-9a-z.\-/]+", pr[0].get_text())[:1])
    for pg in idx:
        s = pr[pg - 1].get_text().replace("−", "-")
        if idx == [15]:
            print(
                "Page 15 contains a raster figure, transcribed manually. Embedded image sizes",
                [(q[2], q[3]) for q in pr[14].get_images()],
            )
            continue
        print(
            "page",
            pg,
            "counts in text",
            [z for z in [81, 110, 47, 50, 146, 96, 883] if re.search(rf"\b{z}\b", s)],
        )


def nfield(s):
    return int(re.search("[0-9]+", s)[0])


u, v = doctables(zhou / "1498053.f1.docx")[:2]
for label, col1, col2 in [(r[1], r[2], r[4]) for r in u[4:]] + [
    (r[0].rstrip("*"), r[1], r[2]) for r in v if r[0].rstrip("*") in ["CDH1", "PIK3CA"]
]:
    contrast(label, 18, [nfield(col1), 308, nfield(col2), 1380], "Zhou S1-S2")
# Read count labels from Zhou Figure 3. Same check as the linked Zhou review.
bars = []
zpdf = fitz.open(zhou / "article.pdf")
for page in [zpdf[5], zpdf[6]]:
    words = page.get_text("words")
    for d in page.get_drawings():
        x, y, u, v = d["rect"]
        if d["fill"] is not None and 49 < u - x < 51 and 2 < v - y < 260:
            (label,) = [
                int(w)
                for a, b, c, e, w, *_ in words
                if x < a < u and y < (b + e) / 2 < v and w.isdigit()
            ]
            bars.append(label)
for k, row in zip(["TP53", "ARID1A", "CDH1"], np.array(bars).reshape(3, 4)):
    contrast(k, 18, [int(row[0]), 308, int(sum(row[1:])), 1380], "Zhou Fig 3")
u = tables(moore)[0]
print("Moore Table 1 column order", u[0][1:3], "EBV cell order", u[9][1:3])
contrast("EBV", 17, [13, 39, 4, 35], "as in Moore Results")
contrast("dMMR", 17, [0, 39, 8, 27], "full younger cohort vs known older")
m1 = contrast("dMMR", 17, [0, 62 - 27, 8, 27], "known status both ages")
rerun("dMMR", {17: m1})
print("Moore HER2, all splits of 71 observed respecting enrollment")
for early in range(36, 40):
    contrast("HER2", 17, [2, early, 3, 71 - early], "n=71")
b = tables(huang)
for marker, first, second in [("HP", 36, 59), ("HER2", 42, 65)]:
    arr = np.array(
        [
            [[nfield(r[i]) for i in [1, 2]] for r in tab[j : j + 3]]
            for j, tab in zip([first, second], b)
        ]
    ).sum(axis=0)
    print(
        "Huang Tables 1 and 2 combined",
        marker,
        "rows negative,positive,unknown, columns early,older",
        arr.tolist(),
    )
    for kind, j in [("all", 3), ("known", 2)]:
        z = [int(x) for x in np.vstack((arr[1], arr[:j].sum(axis=0))).T.flatten()]
        if marker == "HER2":
            h1 = contrast("HER2", 28, z, kind)
        else:
            print("HP", kind, z, np.exp(log_se(*z)[0]))
u = tables(moelans)[0]
obs = [[int(x) for x in row[-2:]] for row in u[3:5]]
a, b = np.sum(obs, axis=0)
contrast("HER2", 24, [int(a), 108, int(b), 91], "IHC 2+ and 3+")
h2 = contrast("HER2", 24, [obs[1][0], 108, obs[1][1], 91], "only IHC 3+ sensitivity")
contrast("dMMR", 10, [4, 198, 144, 2078], "Liu Fig 2I")
contrast("HER2", 10, [47, 1020, 801, 9461], "Liu Fig 2K")
print(
    "Liu older HER2 percentage, fraction of negatives",
    801 / 9461 * 100,
    801 / 8660 * 100,
)
rerun("HER2", {28: h1})
rerun("HER2", {28: h1, 24: h2})
u = tables(chu)[0]
c1 = contrast(
    "CEA",
    29,
    [nfield(u[17][1]), 202, nfield(u[17][2]), 1757],
    "Chu Table 1 before matching",
)
print("Lower bound SE from 16 positives alone", 1 / math.sqrt(16))
contrast("CEA", 21, [42, 672, 1431, 8734], "Qu Table 1 all")
c2 = contrast("CEA", 21, [42, 42 + 486, 1431, 1431 + 5755], "Qu Table 1 known")
contrast("CA199", 21, [55, 520, 1251, 1251 + 7032], "Qu Table 1 known")
rerun("CEA", {29: c1, 21: c2})
u = tables(poland2)[5]
c = np.array([[nfield(t[j]) for j in [1, 2]] for t in u[1:]])
contrast(
    "p53",
    33,
    [int(c[0, 0]), int(c[:, 0].sum()), int(c[0, 1]), int(c[:, 1].sum())],
    "Table 6",
)
for k in ["dMMR", "CA199", "TP53", "ARID1A", "MSI"]:
    for ref, _, _ in grp[k]:
        ar = omit(grp[k], ref)
        print(
            "Exclude",
            k,
            ref,
            "P common, P rule",
            compact([vals(ar, "common")[3], vals(ar, "rule")[3]]),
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


rec = references(root, 2)
for later in [cite1, cite2]:
    doc = parse(later)
    matches = [
        e.attrib.get("id")
        for e in doc.findall(".//ref")
        if "10.1186/s12885-026-15567-5" in txt(e) or "41535782" in txt(e)
    ]
    print("Forward", doc.findtext(".//article-id"), matches)
    for p in doc.findall(".//body//p"):
        if any(a.get("rid") in matches for a in p.findall(".//xref")):
            print(
                "citation context, selected terms",
                [
                    w
                    for w in [
                        "Lin",
                        "HER2",
                        "E-cadherin",
                        "MSI",
                        "EBV",
                        "CDH1",
                        "3.44",
                        "Egger",
                    ]
                    if w in txt(p)
                ],
            )


# A t-based uncertainty check, separate from the authors' rule. Use truncated
# Knapp-Hartung scale (at least one), with k-1 degrees of freedom for the mean.
def kh(ar):
    _, y, s = np.asarray(ar).T
    k = len(y)
    v = reml(y, s)
    w = 1 / (s * s + v)
    m = np.average(y, weights=w)
    h = np.sqrt(max(1, ((y - m) ** 2 * w).sum() / (k - 1)) / sum(w))
    return np.r_[
        np.exp(m + np.array([-1, 1]) * student.ppf(0.975, k - 1) * h),
        2 * student.sf(abs(m / h), k - 1),
    ]


for k, ar in grp.items():
    print("Modified KH", k, "REML lower upper P", compact(kh(ar)))
from scipy.stats import fisher_exact

u = np.array(crows["CDH1"]).reshape((2, 2))
pt, den = u.T
print(
    "Cho full CDH1 rates, difference, OR, Fisher",
    compact(
        [*(pt / den), -np.diff(pt / den)[0], *fisher_exact(np.stack([pt, den - pt]))]
    ),
)
for lab, c in [("women", [31, 59, 4, 34]), ("men", [15, 50, 16, 81])]:
    m, s = log_se(*c)
    print(
        "Cho",
        lab,
        "younger vs older OR and limits",
        compact(np.exp(m + np.array([0, -1.96, 1.96]) * s)),
    )
y1, s1 = log_se(31, 59, 4, 34)
y2, s2 = log_se(15, 50, 16, 81)
print(
    "Cho interaction P, ratio",
    norm.sf(abs(y1 - y2) / np.hypot(s1, s2)) * 2,
    np.exp(y1 - y2),
)
# A common-reference forest permits a direct check on the reported random interval.
print(
    "Ratio of CDH1 log-scale normal SE, random / fixed",
    vals(grp["CDH1"], 0.556)[-1] / vals(grp["CDH1"], 0)[-1],
)
for row in (grp["CDH1"], omit(grp["CDH1"], 31, 27)):
    order = sorted(
        (vals(omit(row, x[0], y[0]), "rule")[6], x[0], y[0])
        for x, y in itertools.combinations(row, 2)
    )
    print(
        "CDH1",
        len(row),
        "two study exclusions with I2 <50%",
        sum(x[0] < 50 for x in order),
        "out of",
        len(order),
    )

laterpdf = fitz.open(root / "lin-stat1.pdf")
print(
    "Zhou STAT1, screening nearby 44-46",
    bool(re.search("screening.{0,145}44-46", " ".join(laterpdf[9].get_text().split()))),
    "DOI in 45",
    "12885-026-15567-5" in laterpdf[13].get_text(),
)
print(
    "Cho sex interaction 5 gene Bonferroni sensitivity",
    min(1.0, 10 * norm.sf(abs(y1 - y2) / np.hypot(s1, s2))),
)
# Zhou Fig. 5, counted by cell positions in the linked review of PMID 35498538.
# Same orientation for each comparison. The second sample includes other histologies.
a, b = log_se(54, 162, 87, 358)
c, d = log_se(41, 146, 77, 1022)
print(
    "Zhou women and men OR, ratio and P",
    compact(
        [np.exp(a), np.exp(c), np.exp(a - c), 2 * norm.sf(abs(a - c) / np.hypot(b, d))]
    ),
)
print(
    "Heterogeneity of these two sex contrasts assuming independence, exploratory only",
    2 * norm.sf(abs(y1 - y2 - a + c) / np.linalg.norm([s1, s2, b, d])),
)
print(
    "Inferred missing cases, Qu CEA and CA19-9",
    672 - 528,
    8734 - 7186,
    672 - 520,
    8734 - 8283,
)
print(
    "Qu older CA19-9 percent of total, percent of negatives",
    100 * 1251 / 8283,
    100 * 1251 / 7032,
)
