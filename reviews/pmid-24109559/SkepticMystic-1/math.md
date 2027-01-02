# Worked numbers

## The scale of the headline

R codes an ordered factor with two levels as -1/√2 and +1/√2, a distance of √2 = 1.41421.

- Coefficient in the authors' model: b = 0.084965, standard error 0.019614, 4,375 papers.
- Published: exp(b) = 1.0887, interval exp(b ± 1.96 × 0.019614) = 1.0476 to 1.1313. Printed as 9% (5% to 13%).
- Papers with data against papers without: exp(1.41421 × 0.084965) = exp(0.120159) = 1.1277.
- Interval: exp(0.120159 ± 1.96 × 0.027739) = 1.0680 to 1.1907. That is 13% (7% to 19%).

The same step for the other printed estimates, from unrounded coefficients (`rerun-output.txt`):

| Estimate | Printed | Between the groups |
| --- | --- | --- |
| Main model | 9% (5 to 13) | 13% (7 to 19) |
| 2007-style, covariates of 2007 | 47% (6 to 103) | 72% (9 to 172) |
| 2007-style, more covariates | 18% (-17 to 66) | 26% (-23 to 106) |
| Papers from 2004 | 30% (15 to 47) | 45% (22 to 72) |
| Papers from 2005 | 32% (19 to 47) | 48% (28 to 72) |
| Curated subset, Article S1 | 32% (11 to 57) | 49% (16 to 90) |

The printed yearly values are in the authors' rendered manuscript, `analysis/stats.md`. The paper shows them in Figure 2.

## How much of the benefit could be reuse

The 138 reviewed citations went to papers whose datasets were deposited in 2005. 8 of 138 = 5.8% (3.0% to 11.0%) were for reuse.

- Ratio for papers from 2005: 1.485. Share of their citations that is extra: (1.485 - 1) / 1.485 = 32.7%.
- If every reuse citation is an added one: 5.8 / 32.7 = 18% of the extra (9% to 34% from the interval of the 5.8% alone).
- With the printed 1.32: 0.32 / 1.32 = 24.2%, and 5.8 / 24.2 = 24%.
- PathOS handbook: 6 against the overall 9, "roughly two thirds". With 1.128: 0.128 / 1.128 = 11.3%, and 5.8 / 11.3 = 51%. This mixes citations for 2005 deposits with a benefit averaged over all years.

These are rough. Year of deposit and year of publication are not the same, and the ratio is for one plus the count.

## Papers lost from the main model

10,557 - 4,375 = 6,182 (58.6%). With data: 2,617 - 1,180 = 1,437 (54.9%). Without: 7,940 - 3,195 = 4,745 (59.8%).

## Reuse

- 2003 to 2007: (109 + 208 + 290 + 373 + 474) / (523 + 847 + 1,393 + 1,814 + 2,711) = 1,454 / 7,288 = 19.95%. The paper says 20%.
- False hits assigned to 2001 and 2002: 81 + 128 = 209 of 151 + 264 = 415 mentions, 50%.
- Deposits assigned to 2001 number 13, and 15 distinct datasets of that year have third-party mentions. The list of mentions and the count of deposits do not use the same dates, so "nearly all datasets published in 2001 were reused" cannot be read as a share.
