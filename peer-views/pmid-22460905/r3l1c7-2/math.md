# Worked arithmetic for the AI Peer View of reviews/pmid-22460905/r3l1c7-2

Every input below was read from the publisher files listed in README.md. Inhibition is −(printed activity). Rows are 1-based Excel rows.

## KMS-11 and KMS-12-BM, Table S11 paclitaxel (March rows 7910–7911, November rows 5469–5470)

| Dose (µM) | .0025 | .008 | .025 | .08 | .25 | .8 | 2.53 | 8 |
|---|---|---|---|---|---|---|---|---|
| KMS-11 inhibition | 72 | 92 | 95 | 95 | 96 | 97 | 96 | 97 |
| KMS-12-BM inhibition | 48 | 88 | 91 | 91 | 95 | 96 | 94 | 97 |

- KMS-11 is higher at 7 doses and tied at 8 µM (97 = 97).
- IC50 entries: 8 and 0.002641938. Ratio = 8 / 0.002641938 = 3028.08.
- First-dose gap = 72 − 48 = 24 points. First-dose SDs: 11.9 and 8.67.

## KMS-11 plate groups, 2019 Supplementary Data 1 (NVP-LEE850-NX-1, OUTPUT layer, two wells per dose per group)

- The lowest recorded concentration is 0.00254261401 µM.
- Group medians:
  - 2009_12_16 PM: 72.138%
  - 2010_07_30MdS: 1.641%
  - Gap: 70.497, rounded to **70.50**.
- Next dose: 92.103 − 85.527 = 6.576. The difference of unrounded medians is 6.575 to 6.576, so 6.58.
- 8 µM: 96.895 − 93.463 = 3.432, so 3.43.

Plate-control rescaling uses 100 × (median NC − raw) / (median NC − median AC), per plate:

| Plate | Group | NC median | AC median |
|---|---|---|---|
| VA40002533 | 2009_12_16 PM | 10199.3 | 35.6 |
| VA40002549 | 2009_12_16 PM | 7356.8 | 34.1 |
| VA40021621 | 2010_07_30MdS | 3399.8 | 19.8 |
| VA40039623 | 2010_07_30MdS | 3142.7 | 17.1 |

- Rescaled first-dose medians: 73.50% and 9.16%. Gap: **64.34**.

## 2015 consortium, fixed 1 µM rule (Supplementary Data 1 column G = ln IC50, so 1 µM ↔ 0)

- G < 0 gives 421 lines and G ≥ 0 gives 82. Data 2, Cell line counts, row 79 also prints 421 / 82.
- All 35 flagged paclitaxel lines have G = ln 8 = 2.0794 ≥ 0. Share: 35 / 82 = **42.68%**.
- Moving the 35 below the cutoff gives 421 + 35 = 456 and 82 − 35 = **47**.
- GDSC columns H and I each give 281 / 79, while row 79 prints 360 / 0. 281 + 79 = 360, so the totals agree and the split does not. The maximum of I is ln 8, reached by 31 capped entries.

## Pearson threshold, check 6.3

The formula is t = r √((n − 2)/(1 − r²)), with r = .2 and 1 − r² = .96, two-sided.

| n | t | p |
|---|---|---|
| 32 | 1.1180 | .2724 |
| 76 | 1.7559 | .0832 |
| 96 | 1.9791 | .0507 |
| 97 | 1.9896 | .0495 |

97 is the smallest n with p < .05.

## Pair reversals, check 7.14 and the order table

- An ordered pair (A, B) is counted when both have the same 8-dose grid, A ≥ B at every dose and A > B at one dose or more.
- A reversal is IC50(A) > IC50(B).
- Paclitaxel: 11,460 / 49,931 = **22.95%**.
- With a ten-point lead: 5,424 / 22,167 = **24.47%**.
- Other 23 drugs: 2,967 / 250,286 = **1.19%**.

## First-dose substitution sensitivity (not in the report)

The report substitutes ln(0.0025). With the recorded first concentration ln(0.00254261401):

| Scenario | Pearson (report → recorded dose) | Spearman (report → recorded dose) |
|---|---|---|
| All eight | .1868 → .1864 | .3124 → .2959 |
| Six | .0874 → .0871 | .2275 → .2171 |
| Three | .0137 → .0135 | .1409 → .1360 |

The same-side-of-1 µM counts do not change.
