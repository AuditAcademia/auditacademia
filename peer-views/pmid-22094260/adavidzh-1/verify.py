"""Independent checks of the Skrtic et al. (2011) patient-count discrepancy.

Inputs (by reference; hashes below):
  article.xml   PMC3221282 full text
  mmc1.pdf      Elsevier supplement, Table S1 on PDF page 2
Run: python3 -I -B verify.py article.xml mmc1.pdf
"""
import hashlib
import html
import re
import sys
from pathlib import Path

import fitz

xml_path, supp_path = (Path(p) for p in sys.argv[1:])
assert hashlib.sha256(xml_path.read_bytes()).hexdigest() == (
    "88152c656b6f961019c787f3e2b8cd61294385b4035b084143d24c8a0767cebc"
)
assert hashlib.sha256(supp_path.read_bytes()).hexdigest() == (
    "df5823f20c0c6c7c68bea7e989bf70383d6daf498364d4fad634527b9869f454"
)

xml_text = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml_path.read_text())))
for passage in (
    "20 primary AML samples",
    "18 from newly diagnosed patients and 2 from patients with relapsed, treatment-refractory disease",
    "Cells from 7 of the 20 AML patients studied displayed a similar sensitivity to tigecycline (LD 50 >10 \u03bcM)",
    "in the other 13 cases, a much greater sensitivity to tigecycline was observed (LD 50 <5 \u03bcM)",
):
    assert passage in xml_text, passage
print("article XML: 20 primary AML samples; 7 with LD50 >10 uM and 13 with LD50 <5 uM")

doc = fitz.open(supp_path)
lines = [x.strip() for x in doc[1].get_text().splitlines() if x.strip()]
start_sensitive = lines.index("Sensitive")
start_resistant = lines.index("Resistant")
end_table = next(i for i in range(start_resistant, len(lines)) if lines[i].startswith("AML patient samples"))
sensitive = lines[start_sensitive:start_resistant]
resistant = lines[start_resistant:end_table]
assert "In vitro LD50 < 5 \u03bcM" in sensitive
assert "In vitro LD50 > 5 \u03bcM" in resistant
assert sensitive.count("M") + sensitive.count("F") == 20
assert resistant.count("M") + resistant.count("F") == 8
assert (sensitive.count("M"), sensitive.count("F")) == (11, 9)
assert (resistant.count("M"), resistant.count("F")) == (7, 1)
ages_s = [int(x) for x in sensitive if x.isdigit()]
ages_r = [int(x) for x in resistant if x.isdigit()]
assert len(ages_s) == 20 and len(ages_r) == 8
assert (min(ages_s), max(ages_s)) == (31, 87)
assert (min(ages_r), max(ages_r)) == (34, 74)
print("Table S1: 20 sensitive + 8 resistant = 28 patients; sex 11M/9F vs 7M/1F; ages 31-87 vs 34-74")
print("Discrepancy: text/Figure 1D says 20 primary AML samples; Table S1 lists 28 rows under the stated <5/>5 uM rule")
print("ALL INDEPENDENT CHECKS PASS")
