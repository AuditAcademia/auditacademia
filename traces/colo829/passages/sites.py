"""Recover the 13 sites from the two historical workbooks, then check modern calls."""

import bisect
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path
from statistics import median

import xlrd

HERE = Path(__file__).resolve().parent
R = Path(sys.argv[1])
for filename, spec in json.loads((HERE / "inputs.json").read_text()).items():
    with (R / filename).open("rb") as src:
        assert hashlib.sha256(src.read()).hexdigest() == spec["sha256"], filename


def lift(pos, fname, require_all=True):
    # map the observed sites only, one-based input and output
    pos = sorted(pos)
    ans = {i: set() for i in pos}
    with gzip.open(R / fname, "rt") as f:
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            if parts[0] == "chain":
                _, _, t, _, ts, a, _, q, L, s, b, *_ = parts
                assert ts == "+"
                a, b, L = map(int, [a, b, L])
                continue
            if t != "chr1":
                continue
            n = int(parts[0])
            for x in pos[bisect.bisect_right(pos, a) : bisect.bisect_right(pos, a + n)]:
                y = b + x - a
                ans[x].add((q, y if s == "+" else L - y + 1, s))
            if len(parts) == 3:
                a += n + int(parts[1])
                b += n + int(parts[2])
    ok = {
        x: next(iter(v))[1]
        for x, v in ans.items()
        if len(v) == 1 and next(iter(v))[0::2] == ("chr1", "+")
    }
    if require_all:
        assert len(ok) == len(ans)
    return ok


def reference(stem, expected):
    name = "Truthset_" + stem + "SNV_COLO829"
    with (R / (name + ".txt")).open() as f:
        txt = {row["#variant"] for row in csv.DictReader(f, delimiter="\t")}
    with gzip.open(R / (name + ".vcf.gz"), "rt") as f:
        vcf = {
            ":".join(line.split("\t")[i] for i in (0, 1, 3, 4))
            for line in f
            if not line.startswith("#")
        }
    assert txt == vcf and len(txt) == expected
    return txt


s1, craig = [xlrd.open_workbook(str(R / n)).sheet_by_index(0) for n in ("pub1.xls", "craig2.xls")]
assert craig.row_values(6)[17:21] == [
    s + " Alleles" for s in ("Illumina", "Pleasance", "TGen", "GSC")
]
original = {
    int(r[1]): (i + 1, r)
    for i in range(1, s1.nrows)
    if (r := s1.row_values(i))[0] == 1
    and 144101324 <= r[1] <= 247165315
    and r[2] + r[3] in ("TG", "AC")
}
later = {
    (int(r[2]), *r[3:5]): (i + 1, r)
    for i in range(7, craig.nrows)
    if (r := craig.row_values(i))[:2] == ["SNV", 1]
}
project = lift(original, "hg18ToHg19.over.chain.gz", require_all=False)
rows = []
for p, (i, old) in original.items():
    ref, alt = old[2:4]
    key = (project.get(p), ref, alt)
    if key not in later:
        continue
    j, new = later[key]
    depths = [tuple(map(int, r.split(","))) for r in new[17:21]]
    assert all(a + b == new[21 + k] > 0 and c == 0 for k, (a, b, c) in enumerate(depths))
    if median(depths[k][1] / sum(depths[k]) for k in (0, 2, 3)) < 0.375:
        rows.append(
            dict(
                s1_row=i,
                craig_row=j,
                hg18=p,
                hg19=key[0],
                ref=ref,
                alt=alt,
                effect=old[5],
                validation=old[6],
                **{
                    name: f"{b}/{a + b}"
                    for name, (a, b, c) in zip(
                        ("Illumina_P11", "Pleasance", "TGen_P6", "GSC_P14"), depths
                    )
                },
            )
        )
assert len(rows) == 13
to38 = lift([r["hg19"] for r in rows], "hg19ToHg38.over.chain.gz")
rev19 = lift(to38.values(), "hg38ToHg19.over.chain.gz")
rev18 = lift(to38.values(), "hg38ToHg18.over.chain.gz")
main = reference("", 44005)
culture = reference("CultureDerived_", 5372)
calls = {}
with gzip.open(R / "SMAVCQ2SLU5S.vcf.gz", "rt") as f:
    positions = set(to38.values())
    for line in f:
        if not line.startswith("chr1\t"):
            continue
        fields = line.rstrip().split("\t")
        if int(fields[1]) in positions:
            key = ":".join(fields[k] for k in (0, 1, 3, 4))
            assert key not in calls
            calls[key] = (fields[6], dict(zip(fields[8].split(":"), fields[9].split(":"))))
for r in rows:
    p = to38[r["hg19"]]
    assert rev19[p] == r["hg19"] and rev18[p] == r["hg18"]
    key = f"chr1:{p}:{r['ref']}:{r['alt']}"
    flag, info = calls[key]
    r.update(
        hg38=p,
        main_list=int(key in main),
        culture_list=int(key in culture),
        DeepSomatic_filter=flag,
        DeepSomatic_alt=int(info["AD"].split(",")[1]),
        DeepSomatic_depth=int(info["DP"]),
    )
assert sum(r["main_list"] for r in rows) == 12 and sum(r["culture_list"] for r in rows) == 0
assert [r["hg38"] for r in rows if not r["main_list"]] == [237149122]
with open("sites.csv", "w", encoding="utf8", newline="") as out:
    w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
