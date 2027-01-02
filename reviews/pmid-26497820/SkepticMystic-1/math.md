# Worked sums

Counts come from `output.txt`. Section numbers refer to it.

## 1. The 2.2 points (section 7)

- Reported significant: 197,685 / 258,105 = 76.59%
- Computed significant: 192,066 / 258,105 = 74.41%
- Gap: 197,685 - 192,066 = 5,619 results = 2.18 points, as printed (2.2)

Where the 5,619 come from:

| Group | Results |
| --- | ---: |
| Reported significant, recomputed not: gross inconsistency | 3,075 |
| Reported significant, recomputed not: accepted by statcheck as consistent | 3,011 |
| Reported significant, recomputed not: inconsistent but not gross | 356 |
| Reported significant, no recomputed value | 46 |
| Reported nonsignificant, recomputed significant | -550 |
| Reported against a threshold above .05, recomputed significant | -319 |
| Sum | 5,619 |

Gross inconsistencies, both directions: 3,075 - 506 = 2,569. 2,569 / 258,105 = 1.00 point.

## 2. Share of gross inconsistencies reported as significant (section 8)

- Observed: 3,075 / (3,075 + 506) = 85.9%
- Expected with equal error rates: 197,639 / (197,639 + 52,432) = 79.0%

## 3. One-tailed tests (section 8)

A two-tailed p-value is twice the one-tailed one. 1,302 of the 3,075 cases match the printed p-value after halving. F and chi-square tests with more than one numerator degree of freedom are left out, as statcheck does.

- (3,075 - 1,302) / 197,639 = 0.90%
- 506 / 52,432 = 0.97%

This is a bound, not an estimate. It assumes that all 1,302 were one-tailed.

## 4. 94.3% of 236 (section 12)

- 222 / 236 = 94.07% and 223 / 236 = 94.49%. No whole number gives 94.3%.
- The coding file has 247 sampled results, 233 coded as significant: 233 / 247 = 94.33%.
- It has 236 distinct articles. 222 are coded as significant, 9 as not and 5 have no code.

## 5. Medians of Table 2

Inconsistent results, seven earlier studies in order: 4.3, 6.7, 10.6, 11.5, 11.9, 12.2, 14.3. Median 11.5.
With this study (9.7) added, the middle two are 10.6 and 11.5. Median 11.05, printed as 11.1.

## 6. Keyword counts (section 5)

- Bonferroni: 2,744 / 30,717 = 8.9%. Printed: 96 / 30,717 = 0.3%.
- Huynh: 234 / 30,717 = 0.8%. Printed: 9 / 30,717 = 0.03%.
- Any of five keywords: 5,513 / 30,717 = 17.9%.
