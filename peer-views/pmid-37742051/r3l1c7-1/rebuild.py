"""Independent reconstruction for the AI Peer View of PMID 37742051.

Read reference data locally. Do not import the wheel or run EnsembleFit.
Usage: python -I rebuild.py INPUT_DIRECTORY
"""

import csv
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from io import BytesIO, StringIO
from itertools import combinations
from pathlib import Path
from statistics import mean
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
import openpyxl
from PIL import Image


def check_files(root):
    for line in Path(__file__).with_name("inputs.txt").read_text("utf-8").splitlines():
        digest, filename, _url = line.split()
        if sha256((root / filename).read_bytes()).hexdigest() != digest:
            raise ValueError("Source bytes differ for " + filename)
        print("SHA256 OK", filename)


def supplement(root):
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(root / "s.docx") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    result = {}
    for i, t in enumerate(doc.findall("./w:body/w:tbl", ns), start=1):
        result[i] = [
            ["".join(v.text or "" for v in c.findall(".//w:t", ns)).strip()
             for c in row.findall("w:tc", ns)] for row in t.findall("w:tr", ns)]
    assert [len(t) - 1 for t in result.values()] == [6, 15, 10, 21, 17, 28, 22, 9]
    return result


def ranges():
    # Manual read of Wu figure 3D. Use row-major upper and lower triangles.
    print("\nFigure 3D. M MutSignatures, P MutationalPatterns, A SigProfilerAssignment,"
          " S Sigminer, T SignatureToolsLib")
    order = "MPAST"
    j = dict(zip(combinations(order, 2), [57, 38, 83, 69, 39, 59, 54, 41, 42, 76]))
    tau = dict(zip(((a, b) for i, b in enumerate(order) for a in order[:i]),
                   [58, 22, 27, 76, 59, 18, 48, 46, 18, 49]))
    assert set(j) == set(tau) and len(j) == 10
    for pair in j:
        print("".join(pair), f"J={j[pair]/100:.2f} tau-b={tau[pair]/100:.2f}")
    for label, data, abstract, results, width in [
            ("J", j, (38, 83), (45, 86), 1),
            ("tau-b", tau, (18, 76), (35, 83), 2)]:
        got = min(data.values()), max(data.values())
        assert got == abstract
        delta = [(x-y)/100 for x, y in zip(results, got)]
        bound = width * 17 / 2780
        assert min(delta) > bound + .01
        print(label, "figure = abstract", [x/100 for x in got],
              "Results minus figure", delta, f"17-case bound {bound:.6f}")


def breast_figure(root, table):
    # Read dots in the embedded raster, not at a variable page zoom.
    with fitz.open(root / "wu.pdf") as doc:
        image = doc.extract_image(doc[7].get_images()[0][0])["image"]
    pic = Image.open(BytesIO(image)).convert("L")
    assert pic.size == (1950, 2262)
    labels = "APTMS"
    xs = [round(544 + 1356 * i / 25) for i in range(26)]
    ys = (1123, 1173, 1223, 1273, 1323)
    bars = [73, 58, 57, 57, 54, 53, 53, 47, 45, 45, 45, 36, 36, 36,
            33, 32, 32, 32, 30, 30, 30, 30, 28, 28, 28, 28]

    def masks(offset):
        return ["".join(k for k, y in zip(labels, ys)
                        if pic.getpixel((x+offset, y)) < 100) for x in xs]

    keys = masks(7)
    assert all(masks(d) == keys for d in [-7, 5, 6, 8, 9])
    assert set(keys) == {"".join(k) for n in range(2, 6) for k in combinations(labels, n)}
    # Approximate baseline, scale and bar interior tones from panel B.
    tops = [next(y for y in range(722, 1062)
                 if all(42 <= pic.getpixel((xx, y)) <= 81 for xx in (x, x-10)))
            for x in xs]
    assert [round((1062-t)/4.173) for t in tops] == bars
    inclusive = dict(zip(keys, bars))
    exclusive = {}
    for k in sorted(keys, key=len, reverse=True):
        exclusive[k] = inclusive[k] - sum(
            n for g, n in exclusive.items() if set(k) < set(g))
    assert min(exclusive.values()) >= 0
    print("\nFigure 4B. Tool set, bar, count restricted to exactly that set")
    for k in keys:
        print(k, inclusive[k], exclusive[k])
    overlap = [sum(v for k, v in inclusive.items() if x in k) for x in labels]
    actual = [sum(v for k, v in exclusive.items() if x in k) for x in labels]
    assert overlap == [469, 574, 595, 635, 637]
    print("APTMS bar sums", overlap, "calls in multi-tool cases", actual)
    boundaries = [0, 17, 28, 44, 67, 95]  # panel C from bottom
    sizes = [b-a for a, b in zip(boundaries, boundaries[1:])]
    assert sizes[1:] == [sum(v for k, v in exclusive.items() if len(k) == i)
                         for i in range(2, 6)]
    print("Figure 4C votes 0..5", [198-sum(sizes)] + sizes,
          f"unanimous among any {100*sizes[-1]/sum(sizes):.3f}%")
    counts = [[n for n in range(199) if abs(100*n/198 - pct) < .05]
              for pct in (19.7, 37.9)]
    assert counts == [[39], [75]]
    print("19.7%, 37.9% of 198", counts, f"ratio {75/39:.4f}")
    print(f"Rounded-rate ratio {37.9/19.7:.3f}, disagreement {95-28},"
          f" among any {100*67/95:.1f}%, among all {100*67/198:.1f}%")
    d = [.34, .16, .96, .52, .22, .33, .33, .15, .21, .51]
    sbs3 = next(r for r in table if r[0] == "SBS3")
    print(f"Figure 4D upper triangle mean {mean(d):.3f}", "S4 SBS3 mean, SEM", *sbs3[2:4])
    weak = [r for r in table[1:] if float(r[2]) < .30]
    print("S4 below SBS3", [r[0] for r in weak if float(r[2]) < float(sbs3[2])])
    for label, names in [("repair", {"SBS36", "SBS3", "SBS6", "SBS30"}),
                         ("exposure", {"SBS92", "SBS7a", "SBS32"}),
                         ("unknown", {"SBS37", "SBS16"})]:
        hits = sum(r[0] in names for r in weak)
        print("S4 below .30", label, hits, "of", len(weak), f"{100*hits/len(weak):.1f}%")


def rounded(s):
    x = Decimal(s)
    half = Decimal(5).scaleb(x.as_tuple().exponent - 1)
    return x - half, x + half


def rank_test(table):
    # S7B. Exact null for two rankings with no ties. Insert item k into
    # permutations of size k-1, adding any of 0..k-1 inversions once.
    def tail(n, score):
        dist = [1]
        for k in range(2, n+1):
            extended = [0] * (len(dist)+k-1)
            for i, weight in enumerate(dist):
                for j in range(k):
                    extended[i+j] += weight
            dist = extended
        pairs = n*(n-1)//2
        return sum(w for i, w in enumerate(dist)
                   if abs(pairs-2*i) >= abs(score)) / sum(dist)

    x, y = zip(*[(float(r[2]), float(r[4])) for r in table[1:]])
    assert len(set(x)) == len(set(y)) == len(x) == 21
    s = sum(1 if (x[i]-x[j])*(y[i]-y[j]) > 0 else -1
            for i, j in combinations(range(21), 2))
    print(f"S7B BRCA from S4 tau={s/210:.6f} exact two-sided P={tail(21, s):.9g}")
    score, = [v for v in range(-2701, 2702, 2) if round(v/2701, 3) == -.321]
    print(f"S7B pan-cancer IF no ties, n=74, S={score}, P={tail(74, score):.9g}")


def adjustment(table):
    print("\nTable S3. Pair, printed raw P, printed BH, compatibility")
    assert "BH" in table[0][2]
    rows = table[1:]
    assert [Decimal(r[1]) for r in rows] == sorted(Decimal(r[1]) for r in rows)
    assert rows[0][1:] == ["0.00E+00"] * 2
    print(*rows[0], "zero, precision unknown")
    low = high = Decimal(1)
    # Bound BH using monotonicity on the nine positive, rounded inputs.
    for i in range(10, 1, -1):
        name, raw, adj = rows[i-1]
        a, b = rounded(raw)
        low, high = min(low, a*10/i), min(high, b*10/i)
        c, d = rounded(adj)
        assert max(c, low) <= min(d, high)
        print(name, raw, adj, "overlap")
    print("Adjusted below .05", sum(Decimal(r[2]) < Decimal(".05") for r in rows))


def tsv(z, suffix):
    name, = [n for n in z.namelist() if n.endswith(suffix)]
    lines = csv.reader(StringIO(z.read(name).decode("utf-8-sig")), delimiter="\t")
    header = next(lines)[1:]
    values = {}
    for row in lines:
        assert len(row) == len(header)+1 and row[0] not in values
        values[row[0]] = row[1:]
    assert len(set(header)) == len(header)
    rows = sorted(values)
    idx = np.argsort(header)
    a = np.asarray([values[r] for r in rows], dtype=float)[:, idx]
    assert np.isfinite(a).all() and a.min() >= 0
    return rows, sorted(header), a


def references(root, z, table):
    print("\nGRCh37 SBS references. Rows, columns, maximum absolute difference if compared")
    with ZipFile(root / "sigprofilerassignment-1.1.6-py3-none-any.whl") as whl:
        for version, width, alias in [("3", 67, ""), ("3.1", 72, ""),
                                      ("3.2", 78, "3_SP-synthetic"), ("3.3", 79, "3.3_SBS"),
                                      ("3.4", 86, ""), ("3.5", 97, ""), ("3.6", 101, "")]:
            rows, cols, ref = tsv(whl, f"/GRCh37/COSMIC_v{version}_SBS_GRCh37.txt")
            assert ref.shape == (96, width)
            print(version, ref.shape)
            if alias:
                r, c, mat = tsv(z, f"/signature_reference/COSMICv{alias}_GRCh37.txt")
                assert (r, c) == (rows, cols) and np.array_equal(ref, mat)
                print(alias, f"max difference {np.abs(mat-ref).max():.6g}")
    print("S2 largest observed Num. COSMIC", max(int(r[2]) for r in table[1:]))


def assays(z, dataset):
    prefix = "/example/expected_output/" + dataset + "/results/"
    by_name = {}
    for path in sorted(z.namelist()):
        if prefix not in path or not path.endswith("_refit.txt"):
            continue
        method = path.split("/")[-1].removesuffix("_refit.txt")
        if method == "Ensemble-Mean":
            continue
        ids, labels, scores = tsv(z, path)
        if by_name:
            assert ids == samples and labels == signatures
        samples, signatures = ids, labels
        assert method not in by_name
        by_name[method] = scores > 0
    voters = {name: a for name, a in by_name.items() if not name.startswith("Ensemble-")}
    assert len(voters) == 5
    ballots = sum(voters.values())
    saved = by_name["Ensemble-Majority"]
    assert np.array_equal(by_name["Ensemble-Unanimous"], ballots == 5)
    print(dataset, ballots.shape, ">=3", int((ballots >= 3).sum()), "saved", int(saved.sum()),
          "disagree with >=3", int((saved != (ballots >= 3)).sum()),
          "disagree with >=4", int((saved != (ballots >= 4)).sum()))
    return samples, signatures, by_name, ballots


def scores(tp, fp, tn, fn):
    return tp/(tp+fp), tn/(tn+fn), (tp+tn)/(tp+fp+fn+tn)


def compatible(table):
    # Enumerate independently of the example predictions, at displayed precision.
    out = {}
    for name, *values in table[1:]:
        hits = []
        for tp in range(78):
            tn = round(560 * float(values[2])) - tp
            fp, fn = 483-tn, 77-tp
            if min(tn, fp) < 0 or min(tp+fp, tn+fn) == 0:
                continue
            cells = tp, fp, tn, fn
            if all(float(rounded(s)[0]) <= x <= float(rounded(s)[1])
                   for s, x in zip(values, scores(*cells))):
                hits.append(cells)
        assert len(hits) == 1, (name, hits)
        out[name] = hits[0]
    return out


def benchmark(root, z, table):
    inferred = compatible(table)
    print("\nReleased example outputs. All sample x signature cells")
    for prefix in ("SA", "SP"):
        for cohort in ("BRCA", "PANCAN"):
            assays(z, prefix + "-synthetic_" + cohort)
    ids, cols, pred, counts = assays(z, "BRCA-EU")
    assert counts.shape == (560, 79)
    # Davies et al. Supplementary Table 1. Never emit individual identifiers.
    book = openpyxl.load_workbook(root / "hr1.xlsx", read_only=True, data_only=True)
    header, *rows = list(book["Data"].values)[2:]
    book.close()
    assert (header[0], *header[3:5]) == ("Sample", "Gene", "isBrcaMonoallelic")
    status = {r[0]: r[3] if r[4] is False else None for r in rows}
    assert len(status) == len(rows) == 560 and set(status) == set(ids)
    assert Counter(status.values()) == {None: 483, "BRCA1": 47, "BRCA2": 30}
    y = np.array([status[key] is not None for key in ids])
    i = cols.index("SBS3")
    v = counts[:, i]
    print("SBS3 voters 0..5", np.bincount(v).tolist(), "in BRCA-positive subset",
          np.bincount(v[y], minlength=6).tolist())
    calls = {}
    for short, name in zip(("MS", "MP", "SPA", "SGM", "STL"), (
            "MutSignatures", "MutationalPatterns", "SigProfilerAssignment",
            "Sigminer", "SignatureToolsLib")):
        calls[name] = pred[name][:, i]
        other = v - calls[name]
        calls[f"Ensemble-Majority(No {short})"] = other >= 3
        calls[f"Ensemble-Unanimous(No {short})"] = other == 4
    calls["Ensemble-Unanimous"] = v == 5
    calls["Ensemble-Majority"] = v >= 3
    assert set(inferred) == set(calls)
    saved = pred["Ensemble-Majority"][:, i]
    assert np.array_equal(saved, v >= 4)
    assert np.array_equal(saved != (v >= 3), v == 3)

    def cells(x):
        return tuple(int(t.sum()) for t in (x & y, x & ~y, ~x & ~y, ~x & y))

    print("\nS5 matched by identifier vs independently inferred counts")
    print("Row | TP FP TN FN | PPV NPV accuracy")
    for name in [*inferred, "Saved majority"]:
        c = cells(calls[name] if name in calls else saved)
        if name in inferred:
            assert c == inferred[name], name
        print(name, "|", *c, "|", *(f"{a:.6f}" for a in scores(*c)))
    print("Verified S5 rows", len(inferred))
    uni = inferred["Ensemble-Unanimous"]
    print(f"PPV gain vs SPA {100*(scores(*uni)[0]/scores(*inferred['SigProfilerAssignment'])[0]-1):.3f}%"
          f" relative, unanimity sensitivity {100*uni[0]/77:.3f}%,"
          f" all-negative accuracy {100*483/560:.3f}%")
    print("Removed with exactly three votes", int((v == 3).sum()),
          "BRCA-positive", int(((v == 3) & y).sum()))


def rmse(table):
    print("\nS6. Ensemble-Mean vs arithmetic mean of five individual RMSEs")
    for i in range(1, len(table), 7):
        block = table[i:i+7]
        values = {r[0]: float(r[3]) for r in block}
        reported = values.pop("Average without Ensemble-Mean")
        ensemble = values.pop("Ensemble-Mean")
        assert len(values) == 5
        avg = mean(values.values())
        print(*block[0][1:3], f"{ensemble:.6f} vs {avg:.7f} (printed {reported:.6f}),"
              f" reduction {100*(1-ensemble/avg):.3f}%, better individuals",
              sum(x < ensemble for x in values.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use standard Python with assertions enabled")
    root = Path(sys.argv[1])
    check_files(root)
    tables = supplement(root)
    ranges()
    breast_figure(root, tables[4])
    rank_test(tables[4])
    adjustment(tables[3])
    with ZipFile(root / "ensemble.zip") as archive:
        references(root, archive, tables[2])
        benchmark(root, archive, tables[5])
    rmse(tables[6])
