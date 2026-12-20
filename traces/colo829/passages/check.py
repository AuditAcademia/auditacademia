"""Check the counts behind the article. Uses only the two small CSV files."""

import csv
from collections import Counter
from pathlib import Path
from statistics import median


def rows(name):
    with Path(name).open(encoding="utf8") as infile:
        return list(csv.DictReader(infile))


sites = rows("sites.csv")
data = rows("support.csv")
assert len(sites) == len({v["hg38"] for v in sites}) == 13
assert len(data) == len({(v["hg38"], v["accession"]) for v in data}) == 117
assert Counter(v["ref"] + v["alt"] for v in sites) == {"TG": 8, "AC": 5}
assert sum(v["main_list"] == "1" for v in sites) == 12
assert all(v["culture_list"] == "0" for v in sites)
assert [v["hg38"] for v in sites if v["DeepSomatic_filter"] != "PASS"] == ["237149122"]
for field in ("Pleasance", "TGen_P6", "Illumina_P11", "GSC_P14"):
    vals = [list(map(int, v[field].split("/"))) for v in sites]
    assert min(a for a, b in vals) > 0
    print(
        field,
        "alt range",
        min(a for a, b in vals),
        max(a for a, b in vals),
        "median",
        round(median(a / b for a, b in vals), 4),
    )

for row in data:
    (src,) = [r for r in sites if r["hg38"] == row["hg38"]]
    assert all(row[k] == src[k] for k in ("ref", "alt", "s1_row"))
    assert sum(int(row[k]) for k in ["ref_n", "alt_n", "other_n"]) == int(row["n"])
    assert row["mq30_to_49_reads"] == "0" and row["discordant"] == "0"

for label, platform, files in (
    ("829T_P4", "ILLUMINA", 4),
    ("829T_P4", "PACBIO", 3),
    ("829BL", "ILLUMINA", 1),
    ("829BL", "PACBIO", 1),
):
    records = [r for r in data if r["sample"] == label and r["platform"] == platform]
    assert len(records) == 13 * files and len({r["accession"] for r in records}) == files
    ratios = []
    for v in sites:
        group = [r for r in records if r["hg38"] == v["hg38"]]
        assert len(group) == files
        ratios.append(sum(int(r["alt_n"]) for r in group) / sum(int(r["n"]) for r in group))
    print(
        label,
        platform,
        "file-site pairs",
        len(records),
        "positive sites",
        sum(x > 0 for x in ratios),
        "median",
        round(median(ratios), 4),
        "range",
        round(min(ratios), 4),
        round(max(ratios), 4),
    )
    for a, n in [("alt_n", "n"), ("strict_alt", "strict_n")]:
        print(
            a,
            sum(int(r[a]) for r in records),
            "of",
            sum(int(r[n]) for r in records),
            "pairs with support",
            sum(int(r[a]) > 0 for r in records),
        )

assert all(int(r["alt_n"]) >= 5 for r in data if r["sample"] == "829T_P4")
assert [
    (r["hg38"], r["accession"])
    for r in data
    if r["sample"] == "829T_P4" and int(r["strict_alt"]) == 0
] == [("166576292", "SMAFIXJDBMIJ")]
assert [
    (r["hg38"], r["alt_n"], r["n"]) for r in data if r["sample"] == "829BL" and int(r["alt_n"]) > 0
] == [("237149122", "1", "165")]
