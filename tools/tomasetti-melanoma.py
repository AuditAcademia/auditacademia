"""Recalculate the BRAF thresholds from the first review, offline, Python 3.10+.

Run reviews/pmid-25554788/r3l1c7-1/reproduce.py on the documented table,
then python -I tools/tomasetti-melanoma.py results with that output directory.
The first CSV row is the full fit. All other rows omit one Table S1 entry.
"""
import csv
import hashlib
import io
import math
import sys
from pathlib import Path


def read(name, expected):
    raw = (folder / name).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    print(name, digest)
    if digest != expected:
        raise ValueError("Expected the first review's LF output")
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8"))))


def threshold(offset):
    # Solve C + log10(p) log10(N) = 0, N = (2 + 2*80) * cells * f - 2.
    return 100 * (10 ** (-offset / math.log10(0.01015)) + 2) / (162 * 3.8e9)


def compare(omit, midpoint, low, high, changed):
    offset = -float(midpoint)
    pct = threshold(offset)
    score = offset + math.log10(0.01015) * math.log10(162 * 3.8e9 * 0.01 - 2)
    group = "held out" if omit == 19 else ("D" if melanoma + offset > 0 else "R")
    return [omit, names[omit], low, high, offset, pct, pct - baseline,
            pct / baseline, score, group, changed]


folder = Path(sys.argv[1])
rows = read("row_scores.csv", "652ddca7e05d1dd29233140e163f643d360e569c00b3cb9b84b92c45582ad4ef")
full = read("cuts_all.csv", "be5e9d8b6e58b706591671d450b74009373020ca3e5111162e5c1f4ac8a283e8")[0]
fits = read("deletions_31.csv", "48fbe2bc1be28049a905ddba4f844326019e71cbfe53d14e0501ddf53a59ebc4")
names = {int(r["id"]): r["entry"] for r in rows}
# Expand abbreviations for the selector and download. IDs follow Table S1.
names.update({
    0: "None (all 31 entries)",
    2: "Basal cell carcinoma",
    3: "Chronic lymphocytic leukemia",
    4: "Colorectal adenocarcinoma",
    5: "Colorectal adenocarcinoma with FAP",
    6: "Colorectal adenocarcinoma with Lynch syndrome",
    10: "Gallbladder nonpapillary adenocarcinoma",
    12: "Head and neck squamous cell carcinoma",
    13: "Head and neck squamous cell carcinoma with HPV-16",
    23: "Osteosarcoma of legs",
    25: "Ovarian germ cell tumor",
    27: "Pancreatic endocrine carcinoma",
})
melanoma = float(next(r["raw_ERS"] for r in rows if r["id"] == "19"))
baseline = threshold(-float(full["midpoint"]))
out = io.StringIO()
writer = csv.writer(out, lineterminator="\n")
writer.writerow(["omitted_id", "omitted_entry", "low_R", "high_D", "offset",
                 "susceptible_pct", "change_percentage_points", "ratio_to_full",
                 "BRAF_score_at_1pct", "table_melanoma_group", "changed_ids"])
writer.writerow(compare(0, full["midpoint"], full["n_low"], full["n_high"], ""))
for r in fits:
    writer.writerow(compare(int(r["omitted_id"]), r["midpoint"], r["low"], r["high"], r["changed_ids"]))
data = out.getvalue().encode("utf-8")
target = folder / "tomasetti-2015-melanoma.csv"
target.write_bytes(data)
print(target.name, hashlib.sha256(data).hexdigest())
