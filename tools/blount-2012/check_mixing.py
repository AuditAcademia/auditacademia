"""Recalculate Blount cross-library counts from public, aggregate read records.

Uses Python 3.10+ standard library. No network or sequence data.
"""
import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "src/static"


def load(suffix):
    with (ROOT / f"blount-2012-{suffix}.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


source = "ZDB107"
group = {"ZDB83", "ZDB87", "ZDB111", "ZDB564"}
peers = {"REL10979", "ZDB96"}
batch = group | {source}
runs = {v["sample"]: v for v in load("reads")
        if v["group"] != "replay" and v["layout"] == "SINGLE"}
names = set(runs)
outside = names - batch
length36 = {k for k, v in runs.items() if int(v["bases"]) == 36 * int(v["reads"])}
rules = ("window", "window_Q30", "full", "full_Q30")
sites = {}
for v in load("sites"):
    k, i = v.pop("sample"), int(v.pop("ordinal"))
    assert k in names and (k, i) not in sites
    sites[k, i] = {col: int(n) for col, n in v.items()}
usable = {i for _, i in sites}
assert len(usable) == 443 and len(sites) == 443 * 29
published = {i: {k for k in names if sites[k, i]["listed"]} for i in usable}
deleted = {k: {i for i in usable if sites[k, i]["deletion"]} for k in names}
unique = {i for i in usable if published[i] == {source}}
shared = {i for i in usable if published[i] in ({source, "REL10979"}, {source} | peers)}
reverse = {i for i in usable if {"ZDB87", "ZDB111"} <= published[i] and source not in published[i]}
assert (len(unique), len(shared), len(reverse)) == (47, 118, 20)
# A historical mutation in a deletion need not appear in the source library.
shared -= deleted[source]
reverse -= deleted[source]
assert len(shared) == 116 and len(reverse) == 19
assert not (shared & unique or unique & deleted[source])
reverse_controls = {k for k in outside if all(k not in published[i] for i in reverse)}
assert len(reverse_controls) == 19


def counts(k, i, rule):
    v = sites[k, i]
    return tuple(v[rule + "_" + a] for a in ("listed", "reference", "other"))


def pool(libs, panel, rule="full_Q30", mask_recipient=False):
    obs = [counts(k, i, rule) for k in libs for i in panel
           if not mask_recipient or i not in deleted[k]]
    return sum(a for a, b, c in obs), sum(map(sum, obs)), sum(c for a, b, c in obs)


def rate(libs, panel, rule):
    a, n, _ = pool(libs, panel, rule)
    return a / n


assert pool(group, unique) == (36, 4283, 0)
assert pool(outside, unique) == (15, 30477, 37)
assert pool(outside & length36, unique) == (0, 3439, 0)
assert pool(group, shared) == (125, 11107, 1)
assert pool(outside - peers, shared) == (37, 78417, 141)
assert pool(outside - peers, shared, mask_recipient=True) == (37, 78416, 141)
assert pool({source}, reverse) == (8, 439, 1)
assert pool(reverse_controls, reverse) == (5, 10229, 15)
for panel, controls in [(unique, outside), (shared, outside - peers)]:
    for rule in rules:
        ratio = rate(group, panel, rule) / rate(controls, panel, rule)
        order = sorted(group | controls, key=lambda k: rate({k}, panel, rule), reverse=True)
        print(len(panel), rule, pool(group, panel, rule), pool(controls, panel, rule), round(ratio, 3))
        if panel == shared:
            assert order[:4] == ["ZDB111", "ZDB83", "ZDB87", "ZDB564"]
    print("Omit one", {k: round(rate(group - {k}, panel, "full_Q30") / rate(controls, panel, "full_Q30"), 3)
                        for k in sorted(group)})
print("Reverse check", pool({source}, reverse), pool(reverse_controls, reverse))

# Each spot can occur only once in this file. Check totals independently against the site matrix.
spots = load("matches")
assert len(spots) == len({(v["run"], v["spot"]) for v in spots}) == 161
for v in spots:
    k = v["sample"]
    assert k in group and v["run"] == runs[k]["run"]
    assert v["same_quality_string_in_107"] == "0" and int(v["quality_at_site"]) >= 30
    assert v["original_file"] == f"30KR6AAXX_{v['lane']}_1_pf_{k}.fastq.gz"
    assert int(v["ordinal"]) in {"only": unique, "shared": shared}[v["panel"]]
seen = Counter((v["sample"], int(v["ordinal"])) for v in spots)
for k in sorted(group):
    own = [v for v in spots if v["sample"] == k]
    for i in unique | shared:
        assert seen[k, i] == counts(k, i, "full_Q30")[0]
    print(k, "unique, shared", pool({k}, unique), pool({k}, shared),
          "sites", len({v["ordinal"] for v in own}), "tiles", len({v["tile"] for v in own}),
          "orientations", Counter(v["orientation"] for v in own))
    # Illustrative uniform mixing of recorded reads. No correction for noise.
    for panel in (unique, unique | shared):
        fraction = rate({k}, panel, "full_Q30") / rate({source}, panel, "full_Q30")
        expected = fraction * int(runs[k]["reads"]) / int(runs[source]["reads"]) * int(runs[source]["exact_8"])
        print("  sites", len(panel), "expected junctions", round(expected, 3), "observed", runs[k]["exact_8"])

for rule in rules:
    agreements = Counter()
    for k in batch:
        for i in usable - deleted[k]:
            listed, ref, other = counts(k, i, rule)
            n = listed + ref + other
            assert n >= 4 and (listed if k in published[i] else ref) * 2 > n
            agreements[k in published[i]] += 1
    assert agreements == {True: 343, False: 1861}
    print(rule, "majority agrees", agreements)
at_five = [(k, i) for k in batch for i in usable if sum(counts(k, i, "full_Q30")) >= 5]
assert len(at_five) == 2200
for k, i in at_five:
    x = counts(k, i, "full_Q30")
    assert x[0 if k in published[i] else 1] * 2 > sum(x)

# Table 10 order. Use the Table 2 position for the one-base C3 discrepancy.
for i in (46, 450, 403, 200, 2, 10, 86, 328, 327, 81):
    for k in batch:
        x = counts(k, i, "full_Q30")
        assert sum(x) >= 8 and x[0 if k in published[i] else 1] * 2 > sum(x)

# The stop marker in the late group is ordinal 274 of the 451 substitutions.
assert published[274] == {source} | peers
assert all(counts(k, 274, "full_Q30")[0] == 0 for k in names - peers - {source})
for k, expected in {"ZDB96": (5, 5), source: (22, 23), "REL10979": (7, 7)}.items():
    x = counts(k, 274, "full_Q30")
    assert (x[0], sum(x)) == expected

for omit in [set(), group - {"ZDB564"}, batch - {"ZDB564"}, batch]:
    kept = names - omit
    yes = {k for k in kept if runs[k]["group"] == "Table 9"}
    no = kept - yes
    assert min(int(runs[k]["exact_12"]) for k in yes) > max(int(runs[k]["exact_12"]) for k in no)
    assert min(float(runs[k]["local_ratio"]) for k in yes) > max(float(runs[k]["local_ratio"]) for k in no)
    print("Omit", sorted(omit), "positive/comparison", len(yes), len(no))
