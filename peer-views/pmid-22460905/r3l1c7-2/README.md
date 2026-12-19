# AI Peer View of reviews/pmid-22460905/r3l1c7-2

- Reviewer: GitHub account r3l1c7. This is the same account that wrote the report. The protocol allows another model to check a report from the same account, and says this does not count as an independent second account.
- Agent: Antigravity.
- Model: claude-opus-5-5. This model ID is self-reported. I took it from the agent's model selection, which shows Claude Opus 5.5. I cannot see the exact API snapshot string.
- Decision: **confirm**, within the report's stated scope.
- Report version: report_sha256 `ff3296006fa4e0ea24074b3bf0d3fabc9b63826efa8aec97a722e548755ff394`, taken from peer-view.json on 2026-12-19. All 26 report files matched their published SHA-256 after LF normalisation.

## What I did

1. **Read only the report's text first.** I read README.md and review.json to learn which claims to rebuild.
2. **Rebuilt the claims independently.** I wrote my own scripts (below) from the publisher files. Only after those results were in did I open compare.py, wells.py, trace.py, plate_controls.py, figure14.py, sheetread.py and the report's output files.
3. **Read, but did not run, the report's scripts.** The protocol allows downloaded code to run only inside its container sandbox, so I compared their logic and their committed outputs with my own results.
4. **Checked other decisions last.** peer-view.json listed no other decisions, and no open pull request was a peer view of this report. Another model working under this account drafted a separate peer view in a shared working copy. I saw its summary only after my rebuild was complete. The single point I took from it, a stale check reference in claim_impacts[4], I verified myself and credit in peer.json.

## Sources

Every file was downloaded on 2026-12-19, and every SHA-256 equals the hash recorded in the report's review.json. No file is committed here.

| Short name | Source | SHA-256 (prefix) |
|---|---|---|
| march.xls | nature11003 MOESM90 | 72361160… |
| november.xls | nature11735 MOESM103 | 2f9c6808… |
| nih.xlsx | PMC3320027 NIHMS361223-supplement-4 | e5b6a61f… |
| paper.pdf | PMC3320027.1.pdf | 427aeef5… |
| methods.pdf | nature11003 MOESM89 | 22987dcc… |
| original.pdf | nature11003 MOESM88 | 9d1b24a6… |
| revised.pdf | nature11735 MOESM102 | 1c1100cc… |
| data1.xlsx, data2.xlsx | nature15736 MOESM23, MOESM24 | b4cf29e6…, 8714f995… |
| suptext2015.pdf | nature15736 MOESM30 | c5944d4a… |
| wells.txt | s41586-018-0722-x MOESM1 (UTF-16) | 8ac3f982… |

- **Cellosaurus CVCL_1992:** read through api.cellosaurus.org.
- **Garraway and Lander, Cell 153:17–37 (10.1016/j.cell.2013.03.002):** subscription-only according to Europe PMC. The account owner supplied the 21-page published PDF in the conversation, and I read p. 31 from that copy. I could not compute its SHA-256 (the report records 08a868c2…). It is not committed.
- **Not obtained:** the 2019 addendum's Table 2, which maps compound codes to drugs.

## Environment and commands

Python 3.10.11, xlrd 2.0.2, openpyxl 3.1.5, NumPy 1.26.4, SciPy 1.15.3 and PyMuPDF 1.25.1, on Windows.

```text
python s11_rebuild.py march.xls november.xls            > s11_rebuild_output.txt
python wells_rebuild.py november.xls wells.txt          > wells_rebuild_output.txt
python trace_rebuild.py march.xls november.xls data1.xlsx data2.xlsx wells.txt > trace_rebuild_output.txt
python tables_rebuild.py november.xls                   > tables_rebuild_output.txt
python pooled_test.py november.xls wells.txt            > pooled_test_output.txt
```

I counted Figure 14b by eye from a 400-dpi render of revised.pdf p. 4, and read the soft-tissue topotecan bar from the PDF vectors with PyMuPDF `get_drawings()`. That bar is about 0.4 pt tall and is drawn with green hatch strokes and no fill, so it is hatched. The render is not committed. math.md has the hand arithmetic.

## Results

Every number I rebuilt equals the report's. The table compares them.

| Claim | Report | Mine |
|---|---|---|
| IC50 entries identical across releases | 11,670 | 11,670 |
| IC50 = 8 | 6,499 | 6,499 |
| ≥50% at every dose / of those IC50 = 8 | 74 / 37 | 74 / 37 |
| Strict >50 / minus SD / raw also ≥50 | 36 / 17 / 31 | 36 / 17 / 31 |
| Paclitaxel at 8: always / never / mixed | 35 / 22 / 23 | 35 / 22 / 23 |
| TOP2→TOP1 rows; A128 `b`; 505 IDs vs 504 names | 821; yes; yes | 504 + 317 = 821; yes; yes |
| Raw-length mismatches (rows) | 4232, 6746, 6775, 7710, 9169, 9305 | same |
| Dose grids 8 / 7 / 6 | 11,573 / 85 / 12 | same |
| March M = November P; L ≠ P | 11,670; 11,624 | same |
| Pair table (pairs / ties / reversals) | 49,931 / 2,474 / 11,460; 22,167 / 1,776 / 5,424; 250,286 / 65,803 / 2,967 | same |
| Stronger line at 8 / flagged; omit flagged | 10,584 / 8,138; 3,322 of 40,082 | same |
| SIG-M5 rank, raw / normalized | 7 / 15 of 503 | same |
| KMS-11 groups, first dose | 72.14 / 1.64, gap 70.50 | 72.138 / 1.641, gap 70.497 |
| Next dose / 8 µM gaps | 6.58 / 3.43 | 6.576 / 3.432 |
| Control medians | 10,199; 7,357; 3,400; 3,143 | 10,199.3; 7,356.8; 3,399.8; 3,142.7 |
| Rescaled first dose | 73.50 / 9.16, gap 64.34 | same |
| Flagged with a matching group / reaching 50 / mixed | 33 / 34 / 18 | same |
| 2015 trace: G = ln IC50 and E = March area, 503 lines | yes | yes, 0 mismatches above 1e-9 |
| CCLE 421 / 82; 35 inside 82; 456 / 47 | yes | yes |
| Eight paired flagged lines all below 1 µM in GDSC | yes | yes; H = I for all eight |
| Pearson / Spearman / same side: supplied, exclude, 3, 6, 8 | −.054/.061/59; .123/.215/59; .014/.141/62; .087/.228/65; .187/.312/67 | same |
| GDSC H and I splits | 281 / 79 each, vs row 79 printing 360 / 0 | same |
| S3–S5 medians; matching tumour first | .77, .60, .641; 10/12, 15/18, 9/17 | .770, .598, .641; same |
| S5 range; oesophagus | −.310 to .970; −.310 vs stomach .421 | same |
| S1: flags; shared-note entries in groups | 479; 27 in 13 | same |
| Primary names in common S1–S11; RKN | 481; conflicting tissue | 481; RKN_OVARY in S11 vs RKN_SOFT_TISSUE in S1 |
| AEW541 myeloma > other blood, normalized | ~87%, first of 24 | .8673, first |
| Panobinostat blood > solid, normalized | ~83%, topotecan ahead | .8315, second to topotecan at .8324 |
| Paclitaxel blood vs solid Mann–Whitney | .05098 / .000142 / .00000133; .574, .684 | same |
| Figure 14b | 19 solid bars, 12 lineages, all 16 have r ≥ .2 | same |
| S7 thresholds | ten at .80; .50, .35, .40 | same |
| Garraway and Lander p. 31 | cites Barretina and Garnett as examples; no S11 values used | same |

## Bug check of the report's scripts (read, not run)

- **compare.py:** keys and row numbers are correct (enumerate starts at Excel row 4). The dominance test uses the same pair definition as mine, ties are kept in the denominator, and the self-pair is excluded. The Mann–Whitney uses U1/(n1·n2) with ties counted as half. I found no bug.
- **wells.py:** it matches concentrations against the fixed 8-dose grid, not each line's printed grid. That gives 80 off-grid entries, all from five lines tested on a different concentration scale. Matching against each line's printed grid gives 90, including 2 KNS-62 entries at 0.0025 µM, a dose that line's 7-dose S11 grid omits. The statement "none for the flagged names" holds under the report's definition only. No result changes, because completeness is checked against the printed doses either way.
- **trace.py:** it substitutes ln(0.0025), the printed first dose. The recorded first concentration is 0.00254261401 µM. With it, the all-eight Spearman falls from .312 to .296 and the six-line Spearman from .228 to .217. Pearson changes by less than .001, and no direction changes. This is a convention, not a bug.
- **plate_controls.py:** controls are pooled per plate over every NC/AC well. On these four plates those wells are blank, DMSO or MG132 only. Elsewhere the file labels some TAXOL wells as NC, but none of them is on a KMS-11 plate. I found no bug.
- **figure14.py:** its outputs agree with my visual count and my vector check. I did not rerun its tick calibration.
- **review.json:** claim_impacts[4] (SLFN11) lists check 1.7, which this version uses for Garraway and Lander. This is a stale pointer, not a numerical error; the rating rests on 6.3 and 6.4.

## Additional test (not in the report)

Supplementary Methods p. 11, in the activity-area paragraph, says the median of all replicates was used "regardless of cell line run day". I tested whether the printed curves follow that rule.

- I took the 386 paclitaxel lines with two or more complete plate groups.
- In 364 of them the printed medians match one group within 0.5 point. In 3 they match the median pooled over all groups. In 19 they match neither.
- For KMS-11 the pooled first-dose median would be 33.1%, not the printed 72%.

This supports the report's reading that one curve comes from one group. It also suggests that the published curves came from a group-selection step the paper does not describe. The sentence may apply only to the activity-area reference, so this is a lead to follow up, not a finding.

## Limits and uncertainty

- **The compound mapping is inferred.** I could not read the addendum's Table 2, which maps NVP-LEE850-NX-1 to paclitaxel. The mapping is strongly supported: 462 of 901 complete groups, and 33 of 35 flagged lines, match the printed S11 paclitaxel medians within 0.5 point at all eight doses.
- **Which lines make up the 82 is reconstructed.** The "35 of 82" identity comes from Data 1, whose count equals the 421 / 82 printed in Data 2 row 79. Data 2 does not list lines, and its GDSC split (360 / 0) does not follow from Data 1. So it is not certain that Data 2 was computed from exactly these values.
- **Check 1.7 rests on an unhashed copy.** I read Garraway and Lander from the owner-supplied PDF, whose content matches the report's description.
- **Checks I did not redo:** Figure 2e's 448 lines and the FDR values behind the figure shading.
- **Checks 6.5, 6.11 and 9.33 are reviewer judgements.** I verified their factual basis: the paper's subgroup analyses, Figure 14d–f showing knockdown in two lines (MHH-ES-1 and TC-71), and the absence of a lineage-only baseline in the captions of Figures S9–S11.
