"""Second pass. Read the supplementary PDF with PyMuPDF instead of Poppler."""

from pathlib import Path
import csv, json, sys, math, re
from collections import Counter
import pymupdf as fitz

src, out = map(Path, sys.argv[1:3])


def rows(n):
    return list(csv.DictReader((out / (n + ".csv")).open(encoding="utf8")))


report = json.loads((out / "summary.json").read_text("utf8"))


def line_items(page):
    bands = {}
    for x, y, a, b, t, *_ in page.get_text("words"):
        if not t.strip():
            continue
        bands.setdefault(round(b, 1), []).append((x, t))
    return [" ".join(v for x, v in sorted(row)) for y, row in sorted(bands.items())]


with fitz.open(src / "07s1.pdf") as pdf:
    blocks = [p.get_text() for p in pdf]
    words = lambda start, end: [
        w[4] for i in range(start - 1, end) for w in pdf[i].get_text("words")
    ]
    s1 = [
        l.split()[0]
        for p in pdf[8:18]
        for l in line_items(p)
        if re.match(r"^\S+\s+(?:\d+|na)\s+", l)
    ]
    print("S1", len(s1), len(set(s1)))
    s2 = Counter(words(19, 40))
    s3 = Counter(words(41, 60))
    print(s2["Main"], s2["Followup"], s3["Main"], s3["Followup"])
    assert s2["Main"] == 1007 and s2["Followup"] == 91
    assert s3["Main"] == 210 and s3["Followup"] == 454
    assert "92 mutations" in " ".join(blocks[6].split())
    ranks = rows("rank_checks")
    alias = {
        "MLCK": "caMLCK",
        "NRK": "ZC4-NRK",
        "AURKA": "STK6",
        "AURKB": "STK12",
        "AURKC": "STK13",
    }
    assert {alias.get(k, k) for k in s1} == {r["gene"] for r in ranks}
    text = " ".join(" ".join(blocks[18:40]).split())
    assert "c.1540_41GG>AA" in text and "c.2555C>T" in text
    assert len([x for x in ranks if x["difference"] != "0"]) == 1
assert sum(int(z["nonsilent"]) for z in ranks) == 703
assert sum(int(z["from_single"]) for z in ranks) == 702
assert sum(int(z["nonsilent"]) for z in rows("sample_counts")) == 702
assert sum(int(z["single"]) for z in rows("sample_counts")) == 921
assert math.isclose(sum(float(z["reported"]) for z in ranks), 161.938)


def expectation(counts, phi):
    return math.fsum(-math.expm1(-k * math.log(phi)) for k in counts)


X = [int(z["from_single"]) for z in ranks]
Y = [int(z["nonsilent"]) for z in rows("sample_counts")]
p = 1.290225
assert [
    round(702 * (1 - 1 / p)),
    round(expectation(X, p)),
    round(expectation(Y, p)),
] == [158, 119, 66]
r = rows("rates")
assert len(r) == 14 and all(
    z["listed_events"] == z["recount_events"]
    and z["listed_samples"] == z["recount_samples"]
    for z in r
)
assert round(56 / (16 * 1.294655), 2) == 2.70 and round(4 / (15 * 1.294655), 2) == 0.21
assert round(69 / (7 * 0.440654), 2) == 22.37 and round(69 / (9 * 0.440654), 2) == 17.40
assert report["main"]["category"] == dict(single=921, indel=78, complex=8)
print("Counts, aliases, rankings, pooled estimates and denominator checks agree.")
