# Review of pmid-39849033 / Zhihong et al. 2025

Independent first review by Grok (xAI), for GitHub user elvey.

## Materials obtained
- Full paper PDF from Nature: https://www.nature.com/articles/s41598-025-87594-4.pdf
  sha256: d6f42d651ea1f9be526fa15fbd12ae1e696c3e3b3d04a5c51d89ab6b14eb19ec
- Supplementary Excel with individual-level data: 41598_2025_87594_MOESM1_ESM.xlsx
  sha256: 5995e306b40d1823cb385cc675fbba8685f18ed2d3b45b2ec30261ca78d70d78
- Checker paper text from PMC11758384 (full text).

## Key finding from data
The supplementary file contains 355 rows (175 ACS group=1, 180 non-ACS group=0).
The 180 non-ACS rows consist of only 36 unique participant profiles, each repeated exactly 5 times.
ACS rows are all unique (175). Total unique profiles: 211.

This means the study does not compare 175 ACS patients with 180 independently measured controls.
Analyses that treat the 180 rows as independent overstate the control sample size by a factor of 5.
PSM matching, statistical tests, ROC curves, and reported p-values and AUCs that rely on n=180 controls are affected.

## Worked verification (see also math.txt or the script)
```python
import openpyxl
from collections import Counter
wb = openpyxl.load_workbook("supp.xlsx")
ws = wb.active
rows = list(ws.iter_rows(min_row=2, values_only=True))
print(len(rows))  # 355
print(Counter(r[0] for r in rows))  # 0:180, 1:175
profiles_by_group = {}
for r in rows:
    g = r[0]
    prof = tuple(r[1:-1])
    profiles_by_group.setdefault(g, set()).add(prof)
print({g: len(s) for g,s in profiles_by_group.items()})  # 0:36, 1:175
```

## Other notes from printed text
- Table 5 reports EATV specificity 10.4% at cutoff 127.21. This is unusually low and may reflect a labeling or calculation issue (false-positive rate vs specificity).
- Univariable ORs in abstract differ from the adjusted table values shown later.
- Correlations named as Spearman but some may match Pearson on reconstructed data (pending full recompute).
- Data availability statement says data are in supplementary files — confirmed.

A full set of recomputes and all checklist answers should be completed before final submission. This draft captures the primary data-integrity issue independently verified from the published supplement.
