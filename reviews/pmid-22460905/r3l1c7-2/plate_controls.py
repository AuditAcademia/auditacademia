"""Check the two KMS-11 groups and the 2015 fixed-threshold counts.
Uses only Python 3.10+ standard library and the adjacent sheetread.py.
python plate_controls.py wells.txt data1.xlsx data2.xlsx carried.csv
"""
import csv
from collections import defaultdict
from statistics import median
from pathlib import Path
import hashlib
import sys
from sheetread import table, digest

wells, paired, split, carried = sys.argv[1:]
for name, source, expected in [
    ("2019 wells", wells, "8ac3f98272b80547369d03b22818faa393325e96b8a3adb7cd9985c5ff7546ce"),
    ("2015 data 1", paired, "b4cf29e6e219a11adb9ea7c1c6d1b509daadce1b7c10ddbdbfbc2688de1152da"),
    ("2015 data 2", split, "8714f995234fec4cbd91205da5471ca8d240c36a9fe8dd967ac3400e1586324d"),
]:
    h = digest(source)
    assert h == expected
print("carried.csv normalized LF", hashlib.sha256(Path(carried).read_bytes().replace(b"\r\n", b"\n")).hexdigest())
controls = defaultdict(list)
readings = defaultdict(dict)
with open(wells, encoding="utf-16") as f:
    header = f.readline().strip().split("\t")
    for line in f:
        if not line.startswith("KMS-11\t"):
            continue
        r = dict(zip(header, line.rstrip("\r\n").split("\t")))
        plate, group = r["ASSAY_PLATE_NAME"], r["PLATE_GROUP"]
        layer, kind, value = r["LAYER_TYPE"], r["WELL_TYPE"], float(r["VALUE"])
        if layer == "RAW" and kind in ("NC", "AC"):
            controls[group, plate, kind].append(value)
        if kind == "SA" and r["COMPOUND"] == "NVP-LEE850-NX-1":
            key = (group, plate, float(r["CONCENTRATION"]), r["ROW_ID"], r["COLUMN_ID"])
            assert layer not in readings[key]
            readings[key][layer] = value
assert len(readings) == 32
groups = sorted({k[0] for k in readings})
assert len(groups) == 2
by_dose = defaultdict(list)
with open("kms11_controls.csv", "w", newline="", encoding="utf8") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow("group plate dose_uM row col NC_n AC_n median_NC median_AC simple_pct output_minus_simple_pp".split())
    for (group, plate, dose, row, col), levels in sorted(readings.items()):
        nc, ac = (controls[group, plate, k] for k in ("NC", "AC"))
        high, low = median(nc), median(ac)
        assert high > low and set(levels) == {"RAW", "OUTPUT"}
        # Diagnostic only. No spatial correction or reconstruction of the authors' pipeline.
        scaled = 100 * (high - levels["RAW"]) / (high - low)
        inhibition = -levels["OUTPUT"]
        by_dose[group, dose].append((inhibition, scaled))
        writer.writerow([group, plate, dose, row, col, len(nc), len(ac), round(high, 5), round(low, 5),
                         round(scaled, 6), round(inhibition - scaled, 6)])
doses = sorted({dose for group, dose in by_dose})
assert len(doses) == 8
with open("kms11_groups.csv", "w", newline="", encoding="utf8") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow("dose_uM earlier_pct later_pct difference_pp simple_earlier_pct simple_later_pct simple_difference_pp".split())
    for dose in doses:
        early, late = [by_dose[g, dose] for g in groups]
        assert len(early) == len(late) == 2
        values = []
        for i in (0, 1):
            a, b = [median(r[i] for r in pair) for pair in (early, late)]
            values.extend((a, b, a - b))
        writer.writerow([dose] + [round(v, 6) for v in values])
        print(dose, "medians and gap, then simple control check", *[round(v, 3) for v in values])
with open(carried, encoding="utf8") as f:
    flagged = {int(r["Data1_row"]) for r in csv.DictReader(f) if r["compound"] == "Paclitaxel"}
all_ccle = {i: r for i, r in table(paired, "All_Drug_response_data") if r.get("B") == "Paclitaxel" and r["G"] != "NA"}
resistant = {i for i, r in all_ccle.items() if float(r["G"]) >= 0}
paired_flags = [all_ccle[i] for i in flagged if all_ccle[i]["I"] != "NA"]
counts = dict(table(split, "Cell line counts"))[79]
assert counts["A"] == "Paclitaxel"
assert (int(counts["F"]), int(counts["G"])) == (len(all_ccle)-len(resistant), len(resistant)) == (421, 82)
assert len(flagged) == 35 and flagged <= resistant
assert len(paired_flags) == 8 and all(float(r["I"]) < 0 for r in paired_flags)
print("Fixed 1 uM rule. CCLE flagged among resistant", len(flagged), "/", len(resistant),
      "=", round(100 * len(flagged) / len(resistant), 3), "%")
print("Flagged with another screen below 1 uM", len(paired_flags), "of", len(flagged))
print("If all flagged moved below 1 uM, remaining resistant", len(resistant - flagged))
