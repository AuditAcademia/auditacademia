"""Recalculate Blount batch comparisons from the three published summary files.

Uses only the Python standard library. No network, sequence files or study code.
"""
import csv
from collections import defaultdict
from itertools import pairwise
from pathlib import Path
from statistics import mean

root = Path(__file__).resolve().parents[2] / "src/static"


def load(name):
    with (root / f"blount-2012-{name}.csv").open(encoding="utf8", newline="") as fp:
        return list(csv.DictReader(fp))


samples = {r["sample"]: r for r in load("reads")
           if r["layout"] == "SINGLE" and r["group"] != "replay"}
assert len(samples) == 29 and sum(int(v["reads"]) for v in samples.values()) == 364272106
cycles = defaultdict(list)
for v in load("cycles"):
    k = v["sample"]
    assert (v["run"], v["reads"]) == (samples[k]["run"], samples[k]["reads"])
    assert int(v["cycle"]) == len(cycles[k]) + 1
    assert 0 <= int(v["below_Q20"]) <= int(v["reads"])
    cycles[k].append(v)
assert cycles.keys() == samples.keys()
for k, seq in cycles.items():
    assert len({(v["machine_string"], v["lane"]) for v in seq}) == 1
    assert len(seq) * int(samples[k]["reads"]) == int(samples[k]["bases"])
series = {k: v for k, v in cycles.items() if v[0]["machine_string"] == "HWUSI-EAS1599_1"}
assert len(series) == 13 and {len(v) for v in series.values()} == {35}
assert {k for k in series if samples[k]["group"] == "Table 9"} == {"CZB154", "ZDB143"}


def changes(seq, column):
    values = [int(x[column]) / int(x["reads"]) for x in seq]
    return [b - a for a, b in pairwise(values)]


def closest(source, column, use):
    features = {k: changes(v, column) for k, v in series.items()}
    return sorted((mean(abs(features[source][j] - values[j]) for j in use), other)
                  for other, values in features.items() if source != other)


for source, target in [("ZDB16", {"ZDB199", "ZDB477", "CZB154"}),
                       ("ZDB357", {"ZDB200", "ZDB158", "ZDB143"})]:
    for column in ["phred_sum", "below_Q20"]:
        steps = range(34)
        full = closest(source, column, steps)
        print(source, column, [(k, round(x, 6)) for x, k in full[:4]])
        for use in [steps, steps[::2], steps[1::2]] + [
                [i for i in steps if i != j] for j in steps]:
            order = closest(source, column, use)
            assert {k for _, k in order[:3]} == target
            assert order[2][0] < order[3][0]

spots = defaultdict(dict)
comparisons = set()
for v in load("spots"):
    k, i, other = v["sample"], v["spot"], v["comparator"]
    assert (k, i, other) not in comparisons
    comparisons.add((k, i, other))
    seq = cycles[k]
    assert v["run"] == samples[k]["run"] and 1 <= int(i) <= int(samples[k]["reads"])
    assert v["name"].startswith(seq[0]["machine_string"] + ":" + seq[0]["lane"] + ":")
    assert int(v["left"]) + int(v["right"]) == len(seq)
    spot = tuple(v[a] for a in ("name", "orientation", "left", "right", "min_Q", "below_Q20"))
    assert spots[k].setdefault(i, spot) == spot
    if k in ("ZDB16", "ZDB357"):
        assert other in ("CZB154", "ZDB143")
        assert int(v["same_sequence"]) > 0 and int(v["same_sequence_and_quality"]) == 0
assert len(comparisons) == 14 and set(spots) == {"ZDB16", "ZDB357", "ZDB87"}
for k, entries in spots.items():
    assert len(entries) == int(samples[k]["exact_8"]) == 2
    assert sum(min(int(x[2]), int(x[3])) >= 12 for x in entries.values()) == int(samples[k]["exact_12"])

panels = {}
for v in load("marker-check"):
    k, panel, rule = v["sample"], v["panel"], v["rule"]
    assert samples[k]["run"] == v["run"]
    assert (k, panel, rule) not in panels
    assert int(v["total"]) == sum(int(v[h]) for h in ["matching", "reference", "other"])
    assert int(v["matched_sites"]) <= int(v["covered_sites"]) <= int(v["eligible_sites"])
    panels[k, panel, rule] = v
assert len(panels) == 29 * 6 * 4
for k, s in samples.items():
    shared = "shared_control" if s["group"] == "Table 9" else "shared_different"
    for p in (shared, "exclusive_two", "only_ZDB107", "only_ZDB96", "only_REL10979", "only_ZDB143"):
        rows = [panels[k, p, x] for x in ("window", "window_Q30", "full", "full_Q30")]
        for h in ("matching", "reference", "other", "total"):
            a, b, c, d = (int(r[h]) for r in rows)
            assert a >= max(b, c) and min(b, c) >= d
        if k in spots:
            print(k, p, [(v["matching"], v["total"]) for v in rows])
for k, expected in {"ZDB16": (19, 4, 5, 707), "ZDB357": (14, 0, 0, 431),
                    "ZDB87": (14, 3, 3, 329)}.items():
    r = panels[k, "shared_different", "full_Q30"]
    assert tuple(int(r[x]) for x in ["eligible_sites", "matched_sites", "matching", "total"]) == expected

controls = [panels[k, "shared_different", "full_Q30"] for k in samples if samples[k]["exact_8"] == "0"]
assert len(controls) == 17 and sum(int(v["matching"]) > 0 for v in controls) == 10
assert panels["ZDB477", "shared_different", "full_Q30"]["matching"] == "6"
assert panels["ZDB477", "shared_different", "full_Q30"]["total"] == "776"
assert panels["ZDB16", "exclusive_two", "full_Q30"]["matching"] == "1"
assert panels["ZDB357", "shared_different", "window"]["matching"] == "2"
assert panels["ZDB357", "shared_different", "window"]["total"] == "791"


def group_counts(source, rule, same):
    group = cycles[source][0]["machine_string"]
    rows = [panels[k, "only_" + source, rule] for k in cycles
            if k != source and (cycles[k][0]["machine_string"] == group) == same]
    return len(rows), sum(int(v["matching"]) for v in rows), sum(int(v["total"]) for v in rows)


for source in ["ZDB107", "ZDB96", "REL10979", "ZDB143"]:
    for rule in ["full_Q30", "window"]:
        print(source, rule, group_counts(source, rule, True), group_counts(source, rule, False))
assert group_counts("ZDB107", "full_Q30", True) == (4, 36, 4283)
assert group_counts("ZDB107", "full_Q30", False) == (24, 15, 30477)
assert panels["ZDB87", "only_ZDB107", "full_Q30"]["matching"] == "7"
print("Verified cycle comparisons, six archived spot summaries and marker arithmetic for 29 isolates.")
