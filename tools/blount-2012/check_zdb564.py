"""Check the ZDB564 comparison from the site's aggregate CSVs. Python 3.10+, offline."""
import csv
from collections import Counter
from pathlib import Path

root = Path(__file__).resolve().parents[2] / "src/static"


def load(label):
    with (root / f"blount-2012-{label}.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


z, r, a, b = "ZDB564", "REL10979", "ZDB107", "ZDB96"
runs = {v["sample"]: v for v in load("reads")
        if v["layout"] == "SINGLE" and v["group"] != "replay"}
names = set(runs)
rows = load("sites")
data = {(v["sample"], int(v["ordinal"])): v for v in rows}
ids = {i for _, i in data}
assert len(names) == 29 and len(ids) == 443 and len(data) == len(rows) == 29 * 443
listed = {i: {k for k in names if data[k, i]["listed"] == "1"} for i in ids}
unknown = {i for i in ids if z not in listed[i]}
observed = {i: int(data[z, i]["full_Q30_listed"]) for i in unknown}
hits = {i: v for i, v in observed.items() if v}
assert (len(unknown), sum(hits.values()), len(hits)) == (411, 26, 22)
assert all(data[z, i]["deletion"] == "0" for i in hits)
assert not any(listed[i] == {z} for i in ids)
support = Counter(k for i, n in hits.items() for k in listed[i] for _ in range(n))
assert support == {r: 26, a: 18, b: 7, "CZB154": 1, "ZDB83": 1}
print("Coverage of observations by published lists", sorted((support[k], k) for k in names - {z}))


def unique(k):
    return {i for i in ids if listed[i] == {k}}


def tally(k, panel, rule="full_Q30"):
    parts = [tuple(int(data[k, i][rule + "_" + suffix]) for suffix in ("listed", "reference", "other"))
             for i in panel]
    return sum(p[0] for p in parts), sum(map(sum, parts))


shared = {i for i in ids if listed[i] in ({r, a}, {r, a, b}) and data[a, i]["deletion"] == "0"}
possible = {i for i in unknown if r in listed[i] and data[r, i]["deletion"] == "0"}
assert (len(unique(r)), len(shared), len(possible)) == (129, 116, 249)
assert set(hits) <= possible and all(int(data[r, i]["full_Q30_listed"]) >= 4 for i in hits)
assert tally(z, unique(a)) == (0, 1048) and tally(z, unique(b)) == (0, 1324)
assert tally(z, unique(r)) == (8, 3054) and tally(z, shared) == (17, 2753)
assert tally(z, possible) == (26, 5903) and tally(z, unknown - possible) == (0, 3825)
assert set(hits) - unique(r) - shared == {359} and listed[359] == {r, a, b, "CZB154", "ZDB83"}
others = names - {z, r}
only = set(hits) & unique(r)
assert len(only) == 8
assert sum(not any(tally(k, {i})[0] for k in others) for i in only) == 6
assert tuple(map(sum, zip(*(tally(k, unique(r)) for k in others)))) == (51, 98901)
for rule in ("window", "window_Q30", "full", "full_Q30"):
    def rate(k):
        m, n = tally(k, unique(r), rule)
        return m / n
    assert rate(z) > max(map(rate, others))
    print(rule, "REL10979 only, compatible, remainder", tally(z, unique(r), rule),
          tally(z, possible, rule), tally(z, unknown - possible, rule))

# Simple library-proportional admixture. No inference of cells or source probability.
scale = int(runs[z]["reads"]) / int(runs[r]["reads"])
depth = float(runs[z]["local_ratio"])
for panel in (unique(r), possible, shared):
    m, n = tally(z, panel)
    u, v = tally(r, panel)
    fraction = (m / n) / (u / v)
    prediction = scale * fraction * int(runs[r]["exact_8"])
    print(len(panel), "markers", (m, n), (u, v), "equivalent share", round(fraction, 6),
          "expected junctions", round(prediction, 4))
    assert prediction < 0.42
for rule in ("exact_8", "exact_12"):
    needed = int(runs[z][rule]) / (int(runs[r][rule]) * scale)
    print(rule, "observed", runs[z][rule], "equivalent share to explain all", round(needed, 4))
    assert needed > 0.27
print("Depth ratio", depth, "linear depth sensitivity", (depth - 1) / (float(runs[r]["local_ratio"]) - 1))

# Independently track which of the original markers still distinguish each expanded list.
extra = load("zdb564-lists")
extended = {v["sample"]: set(map(int, v["listed_2012_ordinals"].split())) for v in extra}
assert len(extended) == len(extra) == 62 and not extended["REL606"]
assert extended[z] == ids - unknown and set.union(*extended.values()) <= ids
later = {"REL11364", "REL11365"}
coverage = {k: (sum(hits.get(i, 0) for i in panel), len(set(hits) & panel))
            for k, panel in extended.items()}
expected = {r: (26, 22), a: (18, 14), b: (7, 5), **{k: (22, 18) for k in later}}
assert {k: v for k, v in coverage.items() if v[0] > 1} == expected
print("2018 coverage, observations and sites", expected)
narrow = unique(r) & extended[r] - set.union(*(p for k, p in extended.items() if k != r))
branch = possible & extended[r] & set.intersection(*(extended[k] for k in later))
assert (len(narrow), len(branch)) == (106, 140)
assert set(hits) & narrow == {17, 124, 129, 345}
assert tally(z, narrow) == (4, 2515) and tally(z, branch) == (22, 3303)
assert tally(z, possible - branch - narrow) == (0, 85)
assert tally(r, narrow) == (1110, 1118) and tally(r, branch) == (1451, 1459)
assert tuple(map(sum, zip(*(tally(k, narrow) for k in others)))) == (38, 80560)
assert [k for k in sorted(others) if any(tally(k, {i})[0] for i in set(hits) & narrow)] == ["ZDB477"]
for rule in ("window", "window_Q30", "full", "full_Q30"):
    m, n = tally(z, narrow, rule)
    u, v = tally(z, branch, rule)
    assert u / v > m / n
    print(rule, "shared versus narrower panel", (u, v), (m, n), round((u / v) / (m / n), 3))

# An RNA pair is counted once per criterion, even where both ends matched.
rna = load("zdb564-rna")
assert len(rna) == len({row["run"] for row in rna}) == 15
assert sum(int(v["pairs"]) for v in rna) == 92577642
fields = ("pairs", "ends_24", "pairs_24", "pairs_50", "pairs_full")
for v in rna:
    n, e, p, q, f = (int(v[k]) for k in fields)
    assert n >= p >= q >= 0 and p <= e <= 2 * p and 0 <= f <= p
    assert v["original_R1"].endswith("_L007_R1_001.fastq.gz")
    assert int(v["ends_24"]) - int(v["both_ends_24"]) == p
    spots = [int(x) for x in v["spots_24"].split()]
    assert len(set(spots)) == len(spots) == p and all(1 <= x <= n for x in spots)
controls = {"ZDB25", "ZDB199", "ZDB200"}
for libs, expect in [({z}, [17327485, 17, 9, 6, 1]), ({"CZB154"}, [20088150, 55, 29, 16, 4]),
                     (controls, [55162007, 0, 0, 0, 0])]:
    subset = [v for v in rna if v["sample"] in libs]
    assert Counter(v["sample"] for v in subset) == {k: 3 for k in libs}
    totals = [sum(int(v[k]) for v in subset) for k in fields]
    assert totals == expect
    print(sorted(libs), totals)
assert sorted((int(v["replicate"]), int(v["pairs_24"]), int(v["pairs_50"])) for v in rna
              if v["sample"] == z) == [(1, 1, 1), (2, 6, 4), (3, 2, 1)]
