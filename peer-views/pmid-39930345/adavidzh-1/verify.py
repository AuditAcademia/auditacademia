"""Independent headline and pooled-model check for Sameni et al. 2025.

Inputs:
  sam2/article.xml       PMC8963412 full text (reference 2)
  sam2/Table_1.docx      clinical supplement for reference 2
  report_results.txt     the report's published results.txt (F-study rows)
Run: python3 -I -B verify.py sam2/article.xml sam2/Table_1.docx report_results.txt
"""
import hashlib
import html
import math
import re
import sys
import zipfile
from pathlib import Path

article, table, report = (Path(p) for p in sys.argv[1:])
assert hashlib.sha256(article.read_bytes()).hexdigest() == (
    "d5858602e616ad9bc760f3c244488fad17f0dc2275e00bff2d9a27274731fba6"
)
assert hashlib.sha256(table.read_bytes()).hexdigest() == (
    "33f10466296da4d16b86cdb114202fc6e2737e2f3c12d7ad49734d4b973ecbbd"
)
text = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", article.read_text())))
for passage in (
    "normal colonoscopy ( n = 25)",
    "colorectal cancer at different stages ( n = 81)",
    "FN 82 63.6 12 48.0 13 56.5 57 70.4",
):
    assert passage in text, passage
print("reference 2 XML: 25 controls, 81 CRC; FN control 12/25, CRC 57/81 (70.4%)")

xml = zipfile.ZipFile(table).read("word/document.xml").decode("utf-8", "replace")
rows = []
for tr in re.findall(r"<w:tr[ >].*?</w:tr>", xml, re.S):
    cells = [re.sub(r"\s+", " ", re.sub("<[^>]+>", "", c)).strip()
             for c in re.findall(r"<w:tc.*?</w:tc>", tr, re.S)]
    rows.append(cells)
assert rows[0][1:3] == ["Phenotype", "Sex"]
assert rows[0][7] == "FN", rows[0]
crc = [r for r in rows[1:] if r[1].lower().startswith("crc")]
controls = [r for r in rows[1:] if r[1] == "Control"]
assert len(crc) == 81 and len(controls) == 25
assert sum("+" in r[7] for r in crc) == 57
print("Table_1.docx: 81 CRC rows with 57 FN positives; 25 control rows")

# Pooled arithmetic: parse the 40 F rows from the report's published output and
# reimplement DerSimonian-Laird logit pooling.
lines = report.read_text().splitlines()
f_rows = []
for line in lines[: lines.index("Counter({'K': 17, 'U': 10, 'S': 9, 'C': 4})")]:
    m = re.match(r"^\d+ \| [^|]+ \| (\d+)/(\d+) \|", line)
    if m:
        f_rows.append((int(m.group(1)), int(m.group(2))))
assert len(f_rows) == 40
assert sum(n for a, n in f_rows) == 4321
assert sum(a for a, n in f_rows) == 1504


def pool(rows):
    ys, vs = [], []
    for a, n in rows:
        if a == 0:
            a2, b2 = 0.5, n + 0.5
        elif n - a == 0:
            a2, b2 = n + 0.5, 0.5
        else:
            a2, b2 = a, n - a
        ys.append(math.log(a2 / b2))
        vs.append(1 / a2 + 1 / b2)
    w = [1 / v for v in vs]
    fixed = sum(wi * yi for wi, yi in zip(w, ys)) / sum(w)
    qstat = sum(wi * (yi - fixed) ** 2 for wi, yi in zip(w, ys))
    k = len(rows)
    denom = sum(w) - sum(wi * wi for wi in w) / sum(w)
    tau2 = max(0.0, (qstat - (k - 1)) / denom)
    w2 = [1 / (v + tau2) for v in vs]
    random = sum(wi * yi for wi, yi in zip(w2, ys)) / sum(w2)
    inv = lambda x: 1 / (1 + math.exp(-x))
    return inv(fixed), inv(random), qstat, tau2


fixed0, random0, q0, tau0 = pool(f_rows)
assert abs(fixed0 - 0.35972043) < 5e-8
assert abs(random0 - 0.38903994) < 5e-8
idx = [i for i, (a, n) in enumerate(f_rows) if a == 12 and n == 81]
assert len(idx) == 1
sub = list(f_rows)
sub[idx[0]] = (57, 81)
fixed1, random1, q1, _ = pool(sub)
shift = (random1 - random0) * 100
assert abs(shift - 1.61425033) < 5e-5
print("pooled F: fixed %.8f -> %.8f; random %.8f -> %.8f; random shift %.2f pp"
      % (fixed0, fixed1, random0, random1, shift))
print("within-study ref 2: 12/81 = %.1f%%, 57/81 = %.1f%%" % (12 / 81 * 100, 57 / 81 * 100))
print("ALL INDEPENDENT CHECKS PASS")
