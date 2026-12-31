"""Independent check of Priego et al. 2025 pathway-list overlap.

Inputs:
  cd-24-0134_table_s4_suppst4.xlsx  Figshare 51629544
  article.xml                       PMC11726018 full text
Run: python3 -I -B verify.py cd-24-0134_table_s4_suppst4.xlsx article.xml
"""
import hashlib
import html
import re
import sys
from pathlib import Path

import openpyxl

xlsx_path, xml_path = (Path(p) for p in sys.argv[1:])
assert hashlib.sha256(xlsx_path.read_bytes()).hexdigest() == (
    "829e8690a6758e459a63aeee75016f335e10d71bdca840ee633eece513954edd"
)
xml_text = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml_path.read_text())))
for passage in (
    "STAT3 + cluster 3 and STAT3 + cluster 7 astrocytes seem to represent functionally different subtypes with nonoverlapping top enriched pathways",
    "GSEAPreranked",
    "setting 1,000 gene set permutations",
    "FDR q value <0.25",
):
    assert passage in xml_text, passage
print("article XML contains the nonoverlapping-pathways claim and GSEAPreranked/FDR methods")

wb = openpyxl.load_workbook(xlsx_path, data_only=True)
assert wb.sheetnames == ["Cluster 3", "Cluster 6", "Cluster 7"], wb.sheetnames
lists = {}
for tab in ("Cluster 3", "Cluster 7"):
    ws = wb[tab]
    assert ws["B5"].value == "UP"
    identifiers = [ws.cell(row=r, column=4).value for r in range(7, 32)]
    assert len(identifiers) == 25 and all(identifiers)
    lists[tab] = identifiers
shared = [x for x in lists["Cluster 3"] if x in set(lists["Cluster 7"])]
assert len(set(lists["Cluster 3"])) == 25
assert len(set(lists["Cluster 7"])) == 25
assert len(shared) == 6, shared
assert ["interferon", "interferon", "eif2ak4", "elongation", "initiation", "srp"] == [
    token
    for name in shared
    for token in [next(t for t in ("interferon", "eif2ak4", "elongation", "initiation", "srp") if t in name.lower())]
]
# First shared entry appears at position 9 in each list, not within first 5.
pos3 = {x: i + 1 for i, x in enumerate(lists["Cluster 3"])}
pos7 = {x: i + 1 for i, x in enumerate(lists["Cluster 7"])}
assert min(max(pos3[x], pos7[x]) for x in shared) == 9
assert all(pos3[x] > 5 or pos7[x] > 5 for x in shared)
# q values and the stray 1000 in Cluster 3 DOWN block.
ws3, ws7 = wb["Cluster 3"], wb["Cluster 7"]
q3 = [float(ws3.cell(row=r, column=7).value) for r in range(7, 32)]
q7 = [float(ws7.cell(row=r, column=7).value) for r in range(7, 32)]
assert max(q3) <= 0.016 and max(q7) <= 0.016
assert ws3["N25"].value == 1000
print("Table S4: 25 + 25 identifiers, 6 shared (24% each, 13.64% union), first overlap at row 9; max q <= 0.016; N25=1000")
print("ALL INDEPENDENT CHECKS PASS")
