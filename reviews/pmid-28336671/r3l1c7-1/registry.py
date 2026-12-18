"""Reconstruct a younger age window, using the two exact public inputs in README.
Python 3.10+, standard library only. Run offline with both paths, without -O.
Reads ZIP members as data. No extraction, macro evaluation or network requests.
"""
from collections import defaultdict
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import exp, fsum, log10, sqrt
from pathlib import Path
from statistics import mean, median
from sys import argv
from xml.etree import ElementTree as ET
from zipfile import ZipFile

# Liu et al., Supplementary Method 1, in the order of Additional file 2 Table S5.
# Each entry has CI5-X detailed codes, sex (0 = combined), (s,d) proxy pairs,
# and the earlier rounded total from the 2015 Table S1 if available.
# Parameters are from Penisson et al., S6.1 pp.18-19, except overall osteosarcoma.
SITES = [
    ((3,75), 0, [(18500000,1720)], 31860000000),
    ((24,), 0, [(6700000,2655)], 1203000000),
    ((42,49), 0, [(200000000,5840)], 1168000000000),
    ((59,), 0, [(3010000000,88)], 270900000000),
    ((70,), 0, [(4180000000,80),(74000000,80)], 342800000000+6068000000),
    ((79,), 0, [(1220000000,5.6)], 9272000000),
    ((90,), 0, [(4180000,5)], 29260000),
    ((100,), 0, [(3800000000,199)], 763800000000),
    ((142,), 2, [(11000000,0)], 22000000),
    ((152,), 1, [(7200000,463)], 3348000000),
    ((189,), 0, [(136000000,0)], 272000000),
    ((201,202), 0, [(65000000,7)], 585000000),
    ((203,), 0, [(6500000,7)], 58500000),
    ((229,), 0, [(135000000,960)], 129900000000),
    ((233,), 0, [(135000000,960)], 129900000000),
    ((151,), 1, [(210000000,240)], None),
    ((113,), 2, [(8704000000,346)], None)
]


def pinned(name, expected):
    data = Path(name).read_bytes()
    digest = sha256(data).hexdigest()
    print("SHA256", digest)
    if digest != expected:
        raise ValueError("Input differs from the edition checked. See README.")
    return ZipFile(BytesIO(data))


def risks(z):
    codes = {c for group, *_ in SITES for c in group}
    result, short = {}, set()
    for name in sorted(z.namelist()):
        if not name.endswith(".csv"):
            continue
        key = name[:-4]
        cases, years = {}, {}
        for line in z.read(name).splitlines():
            if int(line[2:5]) not in codes:
                continue
            sex, code, age, count, py = map(int, line.split(b","))
            cases[sex, code, age] = count
            assert years.setdefault((sex, age), py) == py
        if any(years[k,16] == 0 for k in (1,2)):
            short.add(key)
        row = []
        for group, which, *_ in SITES:
            sexes = [which] if which else [1,2]
            rates = []
            for age in range(1,16):
                num = sum(cases[k,c,age] for k in sexes for c in group)
                den = sum(years[k,age] for k in sexes)
                rates.append(num / den)
            row.append(1 - exp(-5*sum(rates)))
        result[key] = row
    assert len(result) == 423
    return result, short


def verify_columns(w, rows):
    root = ET.fromstring(w.read("xl/worksheets/sheet5.xml"))
    values = {c.get("r"): c.findtext("{*}v") for c in root.findall(".//{*}c")}
    errors = []
    for letter, column in zip("BCDEFGHIJKLMNOPQR", zip(*rows.values()), strict=True):
        for i, p in enumerate(sorted(column), 3):
            assert int(values["A"+str(i)]) == i-2
            errors.append(abs(float(values[letter+str(i)])-p))
    print("Sorted comparisons", len(errors), "maximum absolute difference", format(max(errors),".4g"))
    assert len(errors) == 7191 and max(errors) < 1e-14


def divisions(mode):
    if mode == "legacy15":
        return [v for *_, v in SITES if v]
    def total(s, d):
        growth = 2**s.bit_length()-2 if mode == "floor" else 2*s-2
        return growth + s*d
    return [sum(total(s,d) for s,d in pairs) for _,_,pairs,_ in SITES]


def corr(xs, ys):
    xm, ym = mean(xs), mean(ys)
    a, b = [x-xm for x in xs], [y-ym for y in ys]
    return fsum(x*y for x,y in zip(a,b)) / sqrt(fsum(x*x for x in a)*fsum(y*y for y in b))


def pair_corr(xs, ys):
    pairs = list(combinations(range(len(xs)), 2))
    def cross(a, b):
        return fsum((a[i]-a[j])*(b[i]-b[j]) for i,j in pairs)
    return cross(xs,ys)/sqrt(cross(xs,xs)*cross(ys,ys))


def analyze(rows, grouping, mode="continuous", combine=median, zeros="drop"):
    groups = defaultdict(list)
    for k,row in rows.items():
        key = k[1:4]
        if grouping == 70 or (grouping == 69 and k == "22509199"):
            key = k[:4]
        groups[key].append(row)
    profiles = {k:[combine(col) for col in zip(*g)] for k,g in groups.items()}
    assert len(profiles) == grouping or len(rows) < 423
    nzero = sum(row.count(0) for row in profiles.values())
    affected = sum(0 in row for row in profiles.values())
    x = [log10(d) for d in divisions(mode)]
    original, scaled, reference = [], [], []
    for k,row in profiles.items():
        if zeros == "complete" and 0 in row:
            continue
        use = [i for i in range(len(x)) if row[i] > 0 or zeros == "half_min"]
        # The smallest positive value for the same site across areas.
        p = [row[i] or min(q[i] for q in profiles.values() if q[i] > 0)/2 for i in use]
        xs, ys = [x[i] for i in use], [log10(v) for v in p]
        r = corr(xs,ys)
        assert abs(r - pair_corr(xs,ys)) < 1e-12
        original.append(r)
        scaled.append(corr(xs,[log10(v/100) for v in p]))
        ref = [median(other[i] for a,other in profiles.items() if a != k) for i in use]
        reference.append(corr([log10(v) for v in ref],ys))
    delta = max(abs(a-b) for a,b in zip(original,scaled))
    assert delta < 1e-12
    print(len(profiles), mode, combine.__name__, zeros, len(original), nzero, affected,
          "%.9f %.9f %.3g %.9f" % (median(original), median(scaled), delta, median(reference)),
          sum(v>r for v,r in zip(reference,original)))
    return median(original)


if __name__ == "__main__":
    if len(argv) != 3 or not __debug__:
        raise SystemExit("Run python -I registry.py CI5-Xd.zip 12885_2022_10219_MOESM2_ESM.xlsx")
    with pinned(argv[1], "864ff44e0944ee8f5c3349aba55cac8eb2577f2d4c78850cb94eea0c5d670dcb") as z:
        rows, short = risks(z)
    with pinned(argv[2], "4729cbd088eefdebf43b9d42afbfe78cd00d7cd574f3339c1b053899e66072b0") as w:
        verify_columns(w, rows)
    print("areas proxy pooling zeros included zero_cells affected median_r scaled_r max_delta reference_r higher")
    for args in [(68,), (69,), (70,), (68,"continuous",mean),
                 (68,"continuous",median,"complete"), (68,"continuous",median,"half_min"),
                 (68,"floor"), (68,"legacy15"), (69,"floor"), (69,"legacy15"),
                 (69,"continuous",median,"complete")]:
        analyze(rows,*args)
    print("Sensitivity excluding registries with zero person-years at 75-79 in either sex:",len(short))
    analyze({k:v for k,v in rows.items() if k not in short},68)
