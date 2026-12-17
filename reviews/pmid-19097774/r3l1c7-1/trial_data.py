"""Counts how often the situations in rules.py turn up in real trial measurements.

Data: S1 Data of Laleh et al. 2022, PLOS Computational Biology, doi 10.1371/journal.pcbi.1009822 (.xlsx, five trials).
It holds ONE target lesion per patient, and only patients with three or more measurements, so every category here is
worked out from a single lesion and is not the patient's category in the trial.
Standard library only. Run: python trial_data.py <path to the .xlsx>
"""
import collections
import re
import statistics
import sys
import xml.etree.ElementTree as ET
import zipfile

M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
SMALL, NE = "TOO SMALL TO MEASURE", "NOT EVALUABLE"


def load(path):
    z = zipfile.ZipFile(path)
    text = ["".join(t.text or "" for t in si.iter(M + "t")) for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
    target = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    out = collections.OrderedDict()
    for sheet in ET.fromstring(z.read("xl/workbook.xml")).find(M + "sheets"):
        part = "xl/" + target[sheet.get(R)].lstrip("/").replace("xl/", "")
        for i, row in enumerate(ET.fromstring(z.read(part)).iter(M + "row")):
            cell = {}
            for c in row.iter(M + "c"):
                v = c.find(M + "v")
                if v is not None:
                    cell[re.match("[A-Z]+", c.get("r")).group()] = text[int(v.text)] if c.get("t") == "s" else v.text
            if i and all(k in cell for k in "ABC"):  # A patient, B day, C longest diameter
                out.setdefault((sheet.get("name"), cell["A"]), []).append((float(cell["B"]), cell["C"]))
    return {k: sorted(v, key=lambda t: t[0]) for k, v in out.items()}


def is_pd(size, smallest):
    return size >= 1.2 * smallest - 1e-9 and size - smallest >= 5 - 1e-9


patients = load(sys.argv[1])
n = collections.Counter()
later = []
for visits in patients.values():
    seen = [(d, x) for d, x in visits if x != NE]
    for (_, a), (_, b) in zip(seen, seen[1:]):
        if b == SMALL and a != SMALL and 0 < float(a) < 5:
            n["too small to measure, straight after a measured size under 5 mm"] += 1
        if b == "5" and a != SMALL and 0 < float(a) < 5:
            n["exactly 5 mm, straight after a measured size under 5 mm"] += 1
    n["visits recorded as too small to measure"] += sum(x == SMALL for _, x in seen)
    s = [(d, 5.0 if x == SMALL else float(x)) for d, x in seen]
    if len(s) < 2 or s[0][1] <= 0:
        continue
    n["patients used"] += 1
    base = smallest = s[0][1]
    first = pr_first = None
    both = False
    for day, size in s[1:]:
        pr, pd = size <= 0.7 * base + 1e-9, is_pd(size, smallest)
        both |= pr and pd
        if pd and first is None:
            first = (day, pr, size < base)
        if pd and not pr and pr_first is None:
            pr_first = day
        smallest = min(smallest, size)
    n["patients with a visit that meets PR and PD"] += both
    if first:
        n["patients with a first PD"] += 1
        n["first PD also meets PR"] += first[1]
        n["first PD while the lesion is smaller than at baseline"] += first[2]
        if first[1]:
            if pr_first is None:
                n["of those, never PD in the data if PR is tested first"] += 1
            else:
                later.append(pr_first - first[0])

print("patients in the file:", len(patients))
for k in ("patients used", "visits recorded as too small to measure", "too small to measure, straight after a measured size under 5 mm",
          "exactly 5 mm, straight after a measured size under 5 mm", "patients with a visit that meets PR and PD", "patients with a first PD",
          "first PD also meets PR", "of those, never PD in the data if PR is tested first", "first PD while the lesion is smaller than at baseline"):
    print(f"{k}: {n[k]}")
print(f"of those, called PD later if PR is tested first: {len(later)}, by a median of {statistics.median(later):.0f} days")
print(f"shares: {n['patients with a visit that meets PR and PD'] / n['patients used']:.1%} of patients, {n['first PD also meets PR'] / n['patients with a first PD']:.1%} of first PDs, "
      f"{n['first PD while the lesion is smaller than at baseline'] / n['patients with a first PD']:.1%} of first PDs with the lesion below its baseline size")
