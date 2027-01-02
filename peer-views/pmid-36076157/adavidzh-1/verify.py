"""Independent check of Saifon et al. 2022 response-count discrepancy.

Inputs:
  lungwt/article.xml                       PMC9454126 full text
  lungwt/12885_2022_10050_MOESM1_ESM.docx  Supplemental Table 1
Run: python3 -I -B verify.py lungwt/article.xml lungwt/12885_2022_10050_MOESM1_ESM.docx
"""
import hashlib
import html
import math
import re
import sys
import zipfile
from pathlib import Path

article, supplement = (Path(p) for p in sys.argv[1:])
assert hashlib.sha256(article.read_bytes()).hexdigest() == (
    "cfcce361adc7df2a725836df0f9ede41437b5343f9c58f504200cbe31bedbb34"
)
assert hashlib.sha256(supplement.read_bytes()).hexdigest() == (
    "269582f86d244f5f1de7303f5f5ad90ed375b3200741311eea72060c22b7c694"
)

text = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", article.read_text())))
for passage in (
    "In the EGFR -WT cohort, responders comprised patients with complete responses (CRs), partial responses (PRs), and stable disease (SD)",
    "In the EGFR -mutant cohorts, responders included patients with CR or PR",
    "EGFR -WT 1/13 ref",
    "EGFR- mutant 10/15",
):
    assert passage in text, passage
print("article XML: WT responders include SD; mutant responders are CR/PR; Table 2 WT 1/13 and mutant 10/15")

xml = zipfile.ZipFile(supplement).read("word/document.xml").decode("utf-8", "replace")
rows = []
for tr in re.findall(r"<w:tr[ >].*?</w:tr>", xml, re.S):
    cells = [re.sub(r"\s+", " ", re.sub("<[^>]+>", "", c)).strip()
             for c in re.findall(r"<w:tc.*?</w:tc>", tr, re.S)]
    rows.append(cells)
by_label = {r[0]: r[1:] for r in rows if r}
pr = by_label["Partial response (PR)"]
sd = by_label["Stable disease (SD)"]
assert pr == ["11 (39.2)", "1 (7.6)", "10 (66.6)"], pr
assert sd == ["9 (32.1)", "5 (38.4)", "4 (26.6)"], sd
assert by_label["Complete response (CR)"] == ["0 (0)", "0 (0)", "0 (0)"]
# Columns: total, WT (13), mutant (15)
wt_pr, mut_pr = 1, 10
wt_sd, mut_sd = 5, 4
wt_dc = wt_pr + wt_sd   # 6 / 13 under the WT Methods endpoint (CR+PR+SD)
mut_dc = mut_pr + mut_sd  # 14 / 15


def fisher_two_sided(a, b, c, d):
    n = a + b + c + d
    row1 = a + b
    col1 = a + c
    lo = max(0, col1 - (n - row1))
    hi = min(row1, col1)
    obs = math.comb(row1, a) * math.comb(n - row1, col1 - a) / math.comb(n, col1)
    return sum(
        math.comb(row1, k) * math.comb(n - row1, col1 - k) / math.comb(n, col1)
        for k in range(lo, hi + 1)
        if (math.comb(row1, k) * math.comb(n - row1, col1 - k) / math.comb(n, col1)) <= obs + 1e-12
    )


p_or = fisher_two_sided(mut_pr, 15 - mut_pr, wt_pr, 13 - wt_pr)
p_dc = fisher_two_sided(mut_dc, 15 - mut_dc, wt_dc, 13 - wt_dc)
p_mixed = fisher_two_sided(mut_pr, 15 - mut_pr, wt_dc, 13 - wt_dc)
assert abs(p_or - 0.002084922451055174) < 1e-12
assert abs(p_dc - 0.010766045548654244) < 1e-12
assert abs(p_mixed - 0.4454486600132043) < 1e-12
print("Supplement: PR 1/13 WT and 10/15 mutant; SD 5/13 WT and 4/15 mutant")
print("WT chart responders = CR+PR+SD = 6/13; Table 2 objective responders = 1/13; 5 of 6 chart responders had SD")
print("Fisher two-sided: objective %.5f, disease control %.5f, mixed %.5f" % (p_or, p_dc, p_mixed))
print("ALL INDEPENDENT CHECKS PASS")
