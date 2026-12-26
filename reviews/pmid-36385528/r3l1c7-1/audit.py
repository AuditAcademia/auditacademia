"""Independent audit of the published patient tables, figures and statistical metadata.
Read README.md for input file names. The public R expression is tested separately.
"""

from pathlib import Path
import collections as co
import numpy as np
import pymupdf as fitz
import cv2, datetime, math, re, sys, itertools, hashlib
import pandas as pd
import openpyxl as xl
from scipy.stats import false_discovery_control as fdr
from scipy.optimize import linear_sum_assignment

src = Path(sys.argv[1])
gc = Path(sys.argv[2])


def digest(file):
    return hashlib.sha256(file.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


bookpath = src / "41586_2022_5435_MOESM3_ESM.xlsx"
doc = fitz.open(src / "article.pdf")
gbook = xl.load_workbook(bookpath, read_only=True, data_only=True)
sheets = {i: list(gbook.worksheets[i].values) for i in range(1, 12)}
gbook.close()


def tab(i):
    return sheets[i]


print("Specimen and tissue counts in Supplementary Tables 1 to 3")
spec = tab(1)[5:]
print(
    "Distinct single-cell donors",
    len({r[1] for r in spec if r[4] == "Single Cell RNA Sequencing Cohort"}),
)
image_keys = {r[1] for r in spec if r[0] == "OSCC_18"}
assert len(image_keys) == 1 and not image_keys.intersection(
    {r[1] for r in spec if r[4] == "Single Cell RNA Sequencing Cohort"}
)
print("Figure 3a imaging case in sequenced group", False)
cohort = [r for r in spec if r[4] and "Bulk 16S" in r[4]]
print("Bulk specimens and donors", len(cohort), len({r[1] for r in cohort}))
print("GeoMx distinct patients per listed cohort")
for k in [1, 2, 3]:
    dsp = [r for r in spec if "DSP Cohort " + str(k) in str(r[4])]
    print("cohort", k, len(dsp), len({r[1] for r in dsp}), "distinct donors")
    if k == 3:
        print("Cohort 3 labels", dsp[0][0], dsp[-1][0])
si = fitz.open(src / "41586_2022_5435_MOESM1_ESM.pdf")
for name, (pdf, expr) in zip(
    ["negative CRC", "all CRC", "negative CRC", "negative areas"],
    [
        (si, r"([0-9]+) CRC cases bacteria -ive"),
        (si, r"([0-9]+) CRC and 8 OSCC FFPE"),
        (doc, r"DSP cohort 3; n = ([0-9]+) patients"),
        (doc, r"Bac-; n = (108)"),
    ],
):
    found = [
        (p.number + 1, m)
        for p in pdf
        for m in re.findall(expr, " ".join(p.get_text().split()))
    ]
    print(name, "PDF page and count", found)
print("108 areas at 12 per tumor", 108 // 12)
bulk = np.asarray([r[1:] for r in tab(2)[5:]], float)
assert bulk.shape == (118, 44) and np.allclose(bulk.sum(axis=0), 100)
# Treat "Others" as one row. Total variation distance, in percentage points.
T = bulk.T
dist = abs(T[:, None, :] - T[None, :, :]).sum(2) / 2
who = np.arange(44) // 4
ii, jj = np.triu_indices(44, 1)
for group, mask in [("within", who[ii] == who[jj]), ("between", who[ii] != who[jj])]:
    print(
        "Regional pairs",
        group,
        int(sum(mask)),
        "median distance",
        round(np.median(dist[ii[mask], jj[mask]]), 3),
    )
for pos in [0, 7]:
    u = {r[pos + 1]: r[pos + 2 : pos + 6] for r in tab(3)[3:] if r[pos + 1]}
    qty = sum(r[2] for r in u.values())
    delta = max(abs(100 * v[2] / qty - v[3]) for v in u.values())
    print(
        "Spatial table portions",
        len(u),
        "UMIs",
        qty,
        "percentage total",
        round(sum(r[3] for r in u.values()), 5),
        "max gap",
        round(delta, 7),
    )
    assert delta < 0.000001

# Figure 2b lower volcano plots on PDF page 3. Use vector circles rather
# than reading labels. Positions are in PDF points from the top left.
pg = doc[2]
a4 = tab(4)
starts = [i for i, r in enumerate(a4) if r[1] == "Target name"]


def blocks():
    for bi, st in enumerate(starts):
        arr = [
            list(r)
            for r in a4[st + 1 : (starts[bi + 1] if bi + 1 < len(starts) else None)]
            if r[1] and isinstance(r[3], (int, float))
        ]
        yield a4[st - 2][0], arr


def dotdata(pg):
    out = []
    for t in pg.get_drawings():
        r = t["rect"]
        if len(t["items"]) != 4 or not all(i[0] == "c" for i in t["items"]):
            continue
        if t["type"] == "f" and 1.4 < r.width < 2.45 and abs(r.width - r.height) < 0.03:
            out.append(
                [(r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2, int(sum(t["fill"]) > 0), r.width]
            )
    return np.array(out)


dd = dotdata(pg)
cuts = [51, 138, 224, 311, 395, 480, 567]
panels = [
    dd[(dd[:, 1] > 292) & (dd[:, 1] < 372) & (dd[:, 0] > left) & (dd[:, 0] < right)]
    for left, right in zip(cuts, cuts[1:])
]

# Table blocks are epithelium first. The chart begins with immune cells.
maps = [1, 0, 2, 4, 3, 5]
titles = [
    "oral immune",
    "oral epithelial",
    "oral combined",
    "colorectal immune",
    "colorectal epithelial",
    "colorectal combined",
]
# Printed origin x, horizontal unit, origin y, vertical unit. Read from axes and
# ticks, independent of the values in the table. Do not fit to protein locations.
specs = [
    (84.7, 11.84, 367.5, 8.875),
    (181.2, 11.84, 367.5, 8.875),
    (255.3, 11.84, 367.5, 71 / 15),
    (352.95, 17.68, 367.95, 8.84),
    (436.35, 11.79, 367.94, 8.84),
    (521.5, 17.7, 367.34, 8.84),
]


def match(k, protein, col):
    q = np.array([z[2:] for z in protein])
    dots = panels[k]
    base, X, yy, Y = specs[k]
    # Left = lower in bacteria-positive areas. Table and plot use
    # opposite sign conventions. No signs of estimated effects are changed.
    ex = np.c_[base - X * q[:, 0], yy - Y * q[:, col]]
    distances = np.sqrt(np.sum((ex[:, None, :] - dots[None, :, :2]) ** 2, axis=2))
    h, d = linear_sum_assignment(distances)
    return h, d, distances[h, d]


print("\nSupplementary Table 4 and Figure 2b")
allblocks = list(blocks())
assert len(allblocks) == 10
for i, (label, protein) in enumerate(allblocks):
    data = np.array([row[2:] for row in protein])
    p = data[:, 1]
    q = data[:, 2]
    assert np.allclose(-np.log10(data[:, 1:3]), data[:, 3:5], atol=1e-9)
    assert max(abs(fdr(p) - q)) < 1e-10
    if i < 6:
        print(
            "block",
            i + 1,
            "p53, Ki-67 and SMA adjusted P",
            [
                (r[1], round(r[4], 7))
                for r in protein
                if r[1] in ["p53", "Ki-67", "SMA"]
            ],
        )
    print(
        "block",
        i + 1,
        "BH reproduced",
        len(q),
        "nominal, adjusted below .05",
        sum(p < 0.05),
        sum(q < 0.05),
    )
counts = []
for k, j in enumerate(maps):
    v = allblocks[j][1]
    data = np.asarray([r[2:] for r in v])
    large = abs(data[:, 0]) >= 0.58
    raw = large & (data[:, 1] < 0.05)
    adj = large & (data[:, 2] < 0.05)
    dots = panels[k]
    h, d, errors = match(k, v, 3)
    _, _, alt = match(k, v, 4)
    assert max(errors) < 1 and np.array_equal(dots[d, 2], raw[h])
    print(
        titles[k],
        "markers, colored, raw and adjusted qualifying rows",
        len(d),
        int(sum(dots[:, 2])),
        sum(raw),
        sum(adj),
    )
    print(
        "Median 2D distance in pt using raw and BH, largest raw",
        np.round([np.median(errors), np.median(alt), max(errors)], 3).tolist(),
    )
    counts.append([len(d), int(sum(dots[:, 2])), sum(raw), sum(adj)])
    if len(d) != len(v):
        print(
            "No distinct matching glyph under this assignment",
            [v[i][1] for i in sorted(set(range(len(v))) - set(h))],
        )
    if k in [1, 4]:
        for excel, r in enumerate(a4, 1):
            if r[1] in [
                "Ki-67",
                "p53",
                "SMA",
                "Phospho-p90 RSK  (T359/S363)",
            ] and tuple(r) in [tuple(u) for u in v]:
                print(
                    "Row",
                    excel,
                    r[1],
                    "absolute log2 fold change, P, adjusted P",
                    np.round([abs(r[2]), r[3], r[4]], 8).tolist(),
                )
        print("Smallest adjusted P", round(min(data[:, 2]), 7))
print("Six panels total", np.sum(counts, axis=0).tolist())
# Count the columns on the public statistical display independently from
# the number of cells used for the expression analysis.

print(
    "\nSupplementary Tables 5 through 8. Dates retained in order as distinct row keys."
)


def ctdata(rows):
    result = []
    for i in range(0, len(rows[0]) - 5, 7):
        chunk = [
            r[i : i + 6]
            for r in rows
            if r[i] is not None
            and isinstance(r[i + 1], (int, float))
            and isinstance(r[i + 5], (int, float))
        ]
        if not chunk:
            continue
        # A date does not identify a gene. Preserve it as a unique positional key.
        counts = co.Counter(r[0] for r in chunk)
        if len(counts) < len(chunk):
            print("Reused keys", [(str(t), n) for t, n in counts.items() if n > 1])
        genes = {
            (r[0] if counts[r[0]] == 1 else (r[0], z)): r[1:]
            for z, r in enumerate(chunk)
        }
        assert len(genes) == len(chunk)
        result.append(genes)
    return result


dates = 0
for i in range(5, 9):
    records = ctdata(tab(i))
    found = [
        sum(
            isinstance(k[0] if isinstance(k, tuple) else k, datetime.datetime)
            for k in t
        )
        for t in records
    ]
    dates += sum(found)
    print(
        "sheet", i, "rows per contrast", [len(g) for g in records], "date keys", found
    )
    if i == 8:
        t8 = records
    for m in records:
        v = np.asarray(list(m.values()))
        assert np.all((v[:, [0, 2, 3, 4]] >= 0) & (v[:, [0, 2, 3, 4]] <= 1))
        assert (v[:, 4] >= v[:, 0]).all()
print("Total date keys", dates)
print(
    "Human expression contrasts, statistical multiplier, Bonferroni significant before any fold change filter"
)
for i in [6, 7, 8]:
    for j, s in enumerate(ctdata(tab(i))):
        a = np.array(list(s.values()))
        sel = (a[:, 4] < 1) & (a[:, 0] > 0) & (a[:, 4] > 0)
        print(
            i,
            j + 1,
            "median adjusted/raw among positive uncapped P",
            round(float(np.median(a[sel, 4] / a[sel, 0])), 1),
            int(sum(a[:, 4] <= 0.05)),
        )
t9 = tab(9)


def enrichment():
    k = None
    for line, r in enumerate(t9, 1):
        if r[0] and str(r[0]).startswith("GSEA in"):
            k = int(re.search(r"OSCC_(\d+)", r[0]).group(1)) - 11
        if r[0] and str(r[0]).startswith("HALLMARK_"):
            yield (k, line, r)


print(
    "\nSupplementary Table 9 against Table 8. List size bounds use whole percent rounding."
)
total = 0
over = 0
for i, g in enumerate(t8):
    sig = {key for key, val in g.items() if val[4] <= 0.05}
    ranks = []
    core = set()
    bounds = []
    for j, L, r in enrichment():
        if j != i:
            continue
        genes = r[10].split("/")
        core.update(genes)
        ranks.append(int(r[8]))
        pct = int(re.search(r"list=(\d+)%", r[9]).group(1))
        if pct > 0:
            bounds.append([r[8] * 100 / (pct + 0.5), r[8] * 100 / (pct - 0.5)])
        if i == 2 and L == 67:
            print(
                "KRAS gene set row 67",
                r[0],
                r[8],
                r[9],
                "listed core genes",
                len(genes),
                "individually passing",
                sum(n in sig for n in genes),
            )
    too_big = sum(r > len(sig) for r in ranks)
    total += len(ranks)
    over += too_big
    print(
        "Specimen",
        i + 11,
        "all, passing, pathways, ranks beyond passing length",
        len(g),
        len(sig),
        len(ranks),
        too_big,
    )
    if ranks:
        print(
            "Reported rank range",
            min(ranks),
            max(ranks),
            "implied list interval",
            round(max(x[0] for x in bounds), 2),
            round(min(x[1] for x in bounds), 2),
        )
        print(
            "distinct core, missing and present with adjusted P > .05",
            len(core),
            len(core - g.keys()),
            len((core & g.keys()) - sig),
        )
print("Beyond filtered list", over, "of", total)

print("\nSupplementary Table 10 and Extended Data Figure 7")
t10 = tab(10)
pop = np.array([int(re.search(r"=(\d+)", k).group(1)) for k in t10[4][::5]])
series = [
    {
        r[i]: np.array(r[i + 1 : i + 4], dtype=float)
        for r in t10[6:]
        if r[i] and r[i + 1] != None
    }
    for i in range(0, 35, 5)
]
genlist = ["Fusobacterium", "Treponema"]
ft = np.array([[s.get(v, [0, 0, 0]) for s in series] for v in genlist])
sums = np.array([sum(s.values()) for s in series])

assert int(sum(pop)) == 42810 - 1087
assert sum(len(s) for s in series) == sum(
    r[j + 1] != None for r in t10[6:] for j in range(0, 35, 5)
)
assert all(np.all(v[0] <= v[1]) for s in series for v in s.values())
print(
    "Cells, positive genus-cell combinations, UMIs, reads",
    sum(pop),
    sums.sum(axis=0).astype(int).tolist(),
)
print("UMIs per specimen", sums[:, 1].astype(int).tolist())
print(
    "First vs rest Fusobacterium cell counts",
    int(ft[0, 0, 0]),
    int(pop[0]),
    int(ft[0, 1:, 0].sum()),
    int(pop[1:].sum()),
)
print("Share from largest specimen", round(sums[0, 1] / sum(sums[:, 1]), 6))
for g, m in zip(genlist, ft):
    print(
        g,
        "cells, UMIs and reads",
        m.sum(0).astype(int).tolist(),
        "shares of respective totals",
        np.round(m.sum(0) / sums.sum(0), 5).tolist(),
    )
    print(
        "First specimen share",
        np.round(m[0] / m.sum(0), 5).tolist(),
        "median positive cell proportion",
        round(np.median(m[:, 0] / pop), 6),
    )
    print(
        "Omit each specimen, share of genus-cell combinations",
        np.round(
            (m[:, 0].sum() - m[:, 0]) / (sums[:, 0].sum() - sums[:, 0]), 5
        ).tolist(),
    )
print(
    "Minimum dual-positive cells in first specimen by inclusion-exclusion",
    int(sum(ft[:, 0, 0]) - pop[0]),
)
print(
    "Largest genus share by UMI after omitting first",
    np.round(ft[:, 1:, 1].sum(axis=1) / sum(sums[1:, 1]), 6).tolist(),
)
pic7 = doc.extract_image(doc[20].get_images()[0][0])
m7 = cv2.imdecode(np.frombuffer(pic7["image"], dtype=np.uint8), 1)


def centers(mask):
    _, labels, info, cen = cv2.connectedComponentsWithStats(mask.astype("uint8"))
    return np.c_[cen[1:], info[1:, 2:]]


def dot7(cut=80):
    comp = centers(m7.max(2) < cut)
    return comp[
        (comp[:, 2] > 9)
        & (comp[:, 2] < 26)
        & (comp[:, 3] > 9)
        & (comp[:, 3] < 26)
        & (comp[:, 4] > 123)
    ]


def getseven(cut=80):
    pts = dot7(cut)
    assert len(pts) == 56
    return np.array(
        [
            -np.sort(p[np.argsort(p[:, 0])][:, 1].reshape(7, 4), axis=1).T
            for p in [pts[pts[:, 0] < 2100], pts[pts[:, 0] > 2100]]
        ]
    ).reshape(8, 7)


gg = ["TP53", "SAT1", "PLAUR", "CXCL8", "MKI67", "CCNA2", "CCNB2", "CD3E"]
uu = sums[:, 1]


def rr(y, xx=uu):
    return np.corrcoef(y, xx)[0, 1]


printed = [-0.54, 0.72, 0.43, 0.81, -0.44, -0.41, -0.44, 0.68]


def minimize(y):
    v = np.array([rr(y + np.array(k)) for k in itertools.product([-3, 3], repeat=7)])
    return np.round([min(v), max(v)], 3).tolist()


ys = getseven()
for cut in [42, 60, 70, 90, 100, 115, 125]:
    assert abs(getseven(cut) - ys).max() < 1
for gene, y, p in zip(gg, ys, printed):
    omit = np.array([rr(np.delete(y, k), np.delete(uu, k)) for k in range(7)])
    print(
        gene,
        "printed, read, omit first, lowest, highest, log load",
        np.round(
            [p, rr(y), omit[0], min(omit), max(omit), rr(y, np.log10(uu))], 4
        ).tolist(),
    )
    if gene in ["CD3E", "SAT1", "CXCL8"]:
        print("All +/-3 pixel corner combinations", minimize(y))
print(
    "All leave-one-out and pixel changes above refer to plotted points, not unrounded patient values."
)

print("Check order of all shared named genes, allowing any rank spacing")
allg = [(t, k + 1, r) for t in range(5, 9) for k, r in enumerate(ctdata(tab(t)))]


def rankcheck(g, genes):
    order = {name: i for i, name in enumerate(g)}
    indices = [order[n] for n in genes if n in order]
    return len(indices), sum(a > b for a, b in zip(indices, indices[1:]))


for i, g in enumerate(t8):
    assert all(a[1] >= b[1] for a, b in zip(list(g.values()), list(g.values())[1:]))
    check = [(L, r[10].split("/")) for j, L, r in enrichment() if j == i]
    if not check:
        continue
    counts = [rankcheck(g, genes) for _, genes in check]
    print(
        "OSCC",
        i + 11,
        "pathways, with missing genes, with inversions among found entries",
        len(check),
        sum(k < len(v) for (k, _), (_, v) in zip(counts, check)),
        sum(n > 0 for _, n in counts),
    )
    if i == 1:
        for line, genes in check[:1]:
            print(
                "Example Excel row",
                line,
                [
                    (gene, list(g).index(gene) + 1 if gene in g else None)
                    for gene in genes[:9]
                ],
            )
            print(
                "Fold changes for the first nine",
                [(n, round(g[n][1], 6)) for n in genes[:9] if n in g],
            )
        for t, k, cand in allg:
            sample = [rankcheck(cand, genes) for _, genes in check]
            print(
                "Lookup against sheet",
                t,
                "block",
                k,
                "missing names, adjacent inversions, intact ordered lists",
                sum(len(names) - n for (n, _), (_, names) in zip(sample, check)),
                sum(num for n, num in sample),
                sum(n == len(v) and b == 0 for (n, b), (_, v) in zip(sample, check)),
            )

print("\nSupplementary Table 11")
for key, l, r in [("human", 6, 527), ("mouse", 530, 1039)]:
    v = [x for x in tab(11)[l:r] if isinstance(x[8], (int, float))]
    p, q = np.array([z[8:10] for z in v]).T
    by = fdr(p, method="by")
    print(
        key,
        "genes, nominal, tabulated and recomputed BY below .05",
        len(p),
        sum(p < 0.05),
        sum(q < 0.05),
        sum(by < 0.05),
        "max absolute gap",
        round(max(abs(by - q)), 7),
    )
    assert np.array_equal(by < 0.05, q < 0.05)

print("\nPublic repository genus counts. Source revision and scope in README.")
csvpath = gc / "patient_samples/out/headneck_gex_16s_mix_dedup_updated.csv"
assert (
    digest(csvpath)
    == "affa13fb68367dc3452af746ee39405aa3c377368100592dfff87960ab9e499c"
)
df = pd.read_csv(csvpath, index_col=0)
ident = df.index.str.extract(r"OSCC_(\d+)", expand=False)
assert df.index.is_unique and (df.sum(axis=1) > 0).all()
print("Unique positive barcodes, labels, UMIs", *df.shape, int(df.sum().sum()))
print("Multiple labels", int(((df > 0).sum(axis=1) > 1).sum()))
for k in [1, 3]:
    print("Both genera above or at", k, int((df[genlist] >= k).all(axis=1).sum()))
print(
    "Columns in order: specimen, public UMIs, Table 10 UMIs, Fusobacterium >=1 and >=3, both genera union >=3, distinct positive pct.1 values in Table 8"
)


def denoms(vec, maxn):
    # All denominators compatible with simultaneous rounding to three decimals.
    vals = np.unique(np.array(vec) * 1000)
    assert np.max(abs(vals - vals.round())) < 1.0e-7
    ns = np.arange(1, maxn + 1)
    ns = ns[ns >= sum(vals > 0)]
    m = ns[:, None] * vals.round().astype(int)
    return ns[(abs(m - (m + 500) // 1000 * 1000) * 2 <= ns[:, None]).all(1)]


for i, genes in enumerate(t8):
    sub = df[ident == str(i + 11)]
    n1 = (sub[genlist[0]] >= 1).sum()
    n3 = (sub[genlist[0]] >= 3).sum()
    union = (sub[genlist] >= 3).any(axis=1).sum()
    distinct = len({v[2] for v in genes.values() if v[2] > 0})
    print(
        i + 11,
        int(sub.sum().sum()),
        int(sums[i, 1]),
        int(n1),
        int(n3),
        int(union),
        distinct,
    )
    if i < 4:
        group = "Fusobacterium" if i < 3 else "Treponema"
        print(
            group,
            "at least three, minimum n for positive fractions rounded to .001, min for pct.2",
            int((sub[group] >= 3).sum()),
            *[int(denoms([v[idx] for v in genes.values()], 1000)[0]) for idx in [2, 3]],
        )
    for genus, (n, u, _) in series[i].items():
        assert sub[genus].sum() >= u and (sub[genus] > 0).sum() >= n
print(
    "A group of n cells can have at most n distinct positive fractions of the form j/n. Compare only under the same group definition and input snapshot."
)
print(
    "\nVideo checks. Successful decoding and metadata do not count independent experiments."
)
for path in sorted(src.glob("41586_2022_5435_MOESM*_ESM.mp4")):
    cap = cv2.VideoCapture(str(path))
    count = int(cap.get(cv2.CAP_PROP_FRAME_COUNT))
    for i in [0, count // 3, 2 * count // 3, count - 1]:
        cap.set(cv2.CAP_PROP_POS_FRAMES, i)
        ok, frame = cap.read()
        assert ok
    print(path.name, count, "frames", frame.shape[:2])
    cap.release()
