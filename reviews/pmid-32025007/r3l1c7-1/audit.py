"""Independent reconstruction. Read-only local inputs. No patient rows in output."""
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import dist, log, log1p
from pathlib import Path
from statistics import quantiles
from zipfile import ZipFile
import sys
import xml.etree.ElementTree as ET

import openpyxl
from scipy.stats import chi2, fisher_exact, mannwhitneyu, rankdata

folder = Path(sys.argv[1])
archive = folder / "41586_2020_1969_MOESM3_ESM.zip"
print("Tables SHA256", sha256(archive.read_bytes()).hexdigest())
source = ZipFile(archive)


def file(i, ext):
    return BytesIO(source.read(f"supplementary Tables/Supplementary Table {i}.{ext}"))


def sheet(i):
    # File numbers and titles, not the internal worksheet tab numbers
    book = openpyxl.load_workbook(file(i, 'xlsx'), read_only=True, data_only=True)
    rows = list(book.active.values)
    book.close()
    return rows


print("TABLE 1 | n, missing, total, text, difference")
head, *tumors = sheet(1)[2:]
ids = {r[0]: r[10] for r in tumors}
n = len(tumors)
assert n == len(ids) == len({r[2] for r in tumors}) == 2834 - 176 - 75
types = Counter(ids.values())
print("unique donors", n, "labels", len(types))
print({k: v for k, v in sorted(types.items()) if k.startswith(('Bone-', 'Myeloid-'))})
for j, stated in [(58, 43778859), (59, 410123), (60, 2418247),
                  (17, 288416), (32, 19166), (33, 8185)]:
    vals = [int(r[j]) for r in tumors if r[j] not in (None, "NA")]
    print(head[j], len(vals), n-len(vals), sum(vals), stated, sum(vals)-stated)
    if j == 32:
        print("positive", sum(x > 0 for x in vals), "zeros", vals.count(0))
for j in range(3):
    print("coding + noncoding disagreement", head[58+j],
          sum(int(r[25+2*j])+int(r[26+2*j]) != int(r[58+j]) for r in tumors))

print("FIG 2a | p, conditional mean, product, rounding limits")
# Figure labels in order. Printed rates and means treated as rounded to nearest.
bars = [(91, 4.6), (76, 2.6), (25, 1.2), (26, 1.3), (73, 3.4), (17, 1.1)]
lo = 0
for i, (pct, mu) in enumerate(bars):
    lower = (pct-.5)*(mu-.05)/100
    print(pct, mu, round(pct*mu/100, 6), round(lower, 6), round((pct+.5)*(mu+.05)/100, 6))
    if i:
        lo += lower
print("minimum sum of five marginals", round(lo, 6))
print("p85 noncoding fraction, TERT within noncoding", 785/5913, 237/785)
for denom in [n, n-6]:
    print("denominator", denom, "noncoding, coding, both", 785/denom, (5913-785)/denom, 5913/denom)
zero = [n-i for i in range(n+1) if 90.5 <= 100*i/n < 91.5]
last = [i for i in range(n+1) if 5.25 <= 100*i/n < 5.35]
print("n=2583, no call if 91% positive", min(zero), max(zero))
print("181 and 169 (%)", 18100/n, 16900/n, "5.3% counts", last,
      "distance from 169", [169-i for i in last])
print("renal and pancreatic fractions", 19/43, 18/81)
print("8.5 benchmark | known positive, rule-only, known negative lower CP limit (iid illustration)")
print(982/1032, 805/1032, .025**(1/12))

print("AGE | Gaussian intercept vs slope LR, naive independent rows. Sensitivity only.")


def fit(rows, grouped=False):
    groups = {}
    for k, x, y in rows:
        groups.setdefault(k if grouped else 'pooled', []).append((x, y))
    xx = xy = yy = 0
    for g in groups.values():
        mx, my = (sum(z)/len(g) for z in zip(*g))
        for x, y in g:
            xx += (x-mx)**2
            xy += (x-mx)*(y-my)
            yy += (y-my)**2
    slope = xy/xx
    lr = len(rows)*log(yy/(yy-xy*slope))
    return f"{slope:.5f} p={chi2.sf(lr, 1):.6g}"


for j in [58, 60, 17]:
    pairs = [(r[10], int(r[8]), int(r[j])) for r in tumors
             if r[8] not in (None, 'NA') and r[j] not in (None, 'NA')]
    print(head[j], len(pairs), fit(pairs), "within labels", fit(pairs, True))
    if j == 58:
        ordered = sorted(pairs, key=lambda r: -r[2])
        print("within labels, omit top five", fit(ordered[5:], True))
        print("within labels, omit colorectal", fit([v for v in pairs if v[0] != 'ColoRect-AdenoCA'], True))
        print("within labels, log(1+SNV)", fit([(k, x, log1p(y)) for k, x, y in pairs], True))
        large = [k for k, num in Counter(v[0] for v in pairs).items() if num >= 20]
        counts = Counter()
        for k in large:
            sub = [(x, y) for label, x, y in pairs if label == k]
            xm = sum(x for x, y in sub)/len(sub)
            counts[sum((x-xm)*y for x, y in sub) > 0] += 1
        print("positive slopes in groups of >=20 known ages", counts[True], "/", len(large))
    pairs.remove(max(pairs, key=lambda r: r[2]))
    print("omit largest count", fit(pairs))

print("TABLES 5, 6 | preserve missing labels, exclude Blacklisted from S6")
print("S5 AID footprint", Counter(str(r[3]) for r in sheet(5)[3:]))
mel = [(i, r) for i, r in enumerate(sheet(6)[3:], 4) if r[2] != 'Blacklisted']
assert {r[1] for i, r in mel} == {i for i, k in ids.items() if k == 'Skin-Melanoma'}
print(len(mel), "described type excluding None and Impossible to interpret",
      sum(str(r[3]) not in ('None', 'Impossible to interpret') for i, r in mel),
      "literal chromothripsis rows", sum("chromothripsis" in str(r[3]).lower() for i, r in mel))
for name, predicate in [('gene listed', lambda r: 'CCND1' in str(r[5])),
                        ('amplified', lambda r: str(r[6]).lower() == 'true')]:
    counts = Counter((r[2], predicate(r)) for i, r in mel)
    pairs = [[sum(counts[k, v] for k in group) for v in (True, False)]
             for group in [('Acral', 'Mucosal'), ('Cutaneous',)]]
    print(name, pairs, "exploratory Fisher two-sided", fisher_exact(pairs).pvalue)
print("CCND1 named without amplification", [i for i, r in mel if 'CCND1' in str(r[5])
                                            and str(r[6]).lower() != 'true'])

print("TABLE 7 | Methods 3.1.7, Extended Data Fig 12")
loci = sheet(7)[4:]
print(len(loci), "non-reference", sum(int(r[6]) == 0 for r in loci))
coords = [(float(r[10]), float(r[11])) for r in loci]
# DBSCAN: outliers have no core neighbor, counting self in the neighborhood.
def classify(radius):
    neighbors = [{j for j, v in enumerate(coords) if dist(u, v) <= radius} for u in coords]
    core = {i for i, a in enumerate(neighbors) if len(a) >= 5}
    return [('no-hot' if near & core else
             'plinian' if rate > 5 and pct < 2 else 'strombolian')
            for near, (pct, rate) in zip(neighbors, coords)]


labels = classify(.8)
print(Counter(labels), "labels different", sum(k != r[12] for k, r in zip(labels, loci)))
for radius in [.7, .8, .9]:
    print(radius, Counter(classify(radius)))
for name in ['strombolian', 'plinian']:
    g = [(i, r) for i, r in enumerate(loci, 5) if r[12] == name]
    print(name, "alleleCount sum", sum(int(r[8]) for i, r in g), "minor frequencies (%)",
          [round(min(float(r[9]), 100-float(r[9])), 5) for i, r in g])
    if name == 'plinian':
        print("MAF > 2% | row, locus, allele count, allele %, samples active %, rate",
              [(i, r[3], *r[8:12]) for i, r in g if 2 < float(r[9]) < 98])
print("carrier frequency", 1075/2814, "upper bound if all 8 insertion frequencies <= .02",
      2*8*.02, "(same diploid denominator)")
x, y = [[float(r[9]) for r in loci if r[12] == k] for k in ('strombolian', 'plinian')]
# For a biallelic site the minor frequency in percent is min(f,100-f).
print("TABLE 7 hot loci | row, locus, type, insertion %, minor %, active %, activity")
for i, r in enumerate(loci, 5):
    if r[12] != 'no-hot':
        f = float(r[9])
        print(i, r[3], r[12], *(round(v, 6) for v in [f, min(f, 100-f), float(r[10]), float(r[11])]))
for metric in ["insertion", "minor"]:
    z = x+y if metric == "insertion" else [min(f, 100-f) for f in x+y]
    print(metric, mannwhitneyu(z[:8], z[8:], method='asymptotic', alternative='two-sided'))
    # All assignments, tied midranks. Null mean rank sum is 8*17/2.
    ranks = rankdata(z)
    dev = abs(sum(ranks[:8])-68)
    null = [abs(sum(c)-68) for c in combinations(ranks, 8)]
    extreme = sum(v >= dev for v in null)
    print("two-sided rank distance", extreme, "/", len(null), extreme/len(null))


def denom(column, upper):
    return next(m for m in range(1, upper+1)
                if all(abs(float(r[column])*m/100-round(float(r[column])*m/100)) < 1e-7 for r in loci))


m, a = denom(4, 3669), denom(10, 2814)
print("smallest common denominators: contribution, active sample %", m, a)
totals = [round(float(r[4])*m/100) for r in loci]
assert all(abs(round(float(r[10])*a/100)*float(r[11])-v) < 1e-6
           for r, v in zip(loci, totals))
hot = [v for v, r in zip(totals, loci) if r[12] != 'no-hot']
print("16 hot counts", sorted(hot, reverse=True), sum(hot), sum(hot)/sum(totals),
      "vs all transductions", 2440/3669, "gap", 3669-m)

print("TABLES 9, 10, 18, 19")
pilot = [r for r in sheet(9)[3:] if r[0]]
print("pilot (V?, T?)", len(pilot), Counter((r[5], r[6]) for r in pilot))
lengths = [int(r[0]) for r in sheet(10)[3:21] for _ in range(int(r[1]))]
print("read lengths", len(lengths), lengths.count(100), lengths.count(101),
      "100 or 101 (%)", 100*sum(v in (100, 101) for v in lengths)/len(lengths))
for method in ['exclusive', 'inclusive']:
    print(method, quantiles(lengths, n=4, method=method))
bad = []
for num in (18, 19):
    doc = ET.fromstring(ZipFile(file(num, 'docx')).read('word/document.xml'))
    tables = [a for a in doc.findall('.//{*}tbl') if a.find('.//{*}tbl') is None]
    for panel, table in enumerate(tables):
        rows = [[''.join(t.text or '' for t in c.findall('.//{*}t')) for c in r.findall('{*}tc')]
                for r in table.findall('{*}tr')]
        for col in range(1, 5):
            tp, fn, fp = [int(row[col]) for row in rows[1:4]]
            metrics = [tp/(tp+fp), tp/(tp+fn), 2*tp/(2*tp+fn+fp)]
            for row, value in zip(rows[5:], metrics):
                if abs(value-float(row[col])) > .00500001:
                    bad.append((num, panel+1, rows[0][col], row[0], row[col], round(value, 6)))
print("outside two-decimal rounding", bad)
