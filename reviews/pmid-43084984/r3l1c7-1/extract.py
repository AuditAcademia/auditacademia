"""Read two first sheets without the libraries in audit.py. Pipe the rows to check.R."""
import csv
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def rows(file, need):
    with ZipFile(file) as z:
        s = ET.parse(z.open("xl/sharedStrings.xml"))
        strings = ["".join(c.itertext()) for c in s.getroot()]
        with z.open("xl/worksheets/sheet1.xml") as f:
            for _, row in ET.iterparse(f, events=["end"]):
                if not row.tag.endswith("}row"):
                    continue
                tmp = {}
                for cell in row:
                    col = re.sub("[0-9]+$", "", cell.get("r"))
                    if col in need:
                        val = cell.findtext("{*}v", "NA")
                        tmp[col] = strings[int(val)] if cell.get("t") == "s" else val
                yield [tmp.get(col, "NA") for col in need]
                row.clear()


root = Path(sys.argv[1])
cdr = {a[0]: a[1:] for a in rows(root / "TCGA-CDR-SupplementalTableS1.xlsx",
                                ["B", "Z", "AA", "AF", "AG"])}
w = csv.writer(sys.stdout, lineterminator="\n")
w.writerow(["id", "tbb", "msi", "os", "ot", "pfi", "pt"])
for code, x, status in rows(root / "mmc2.xlsx", ["A", "B", "G"]):
    if code.startswith("TCGA-") and x != "NA":
        w.writerow([code, x, status] + cdr.get(code, ["NA"] * 4))
