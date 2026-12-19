# Worked arithmetic for the AI Peer View of reviews/pmid-22759861/r3l1c7-2

All inputs come from the sources listed in README.md. "Bar" means a Dees et al. Figure 2 bar height read from the PDF's vector rectangles and calibrated to that panel's horizontal grid lines.

## Headline, Figure 3 (Dees p. 1592, PDF page index 4 of the supplied copy)

- RB1 has 6 marks and TP53 has 299. Four columns carry both.
- TP53 only = 299 − 4 = 295. RB1 only = 6 − 4 = 2.
- Exclusive-or = 295 + 2 = **297**, which matches the caption.
- Neither = 316 − 4 − 295 − 2 = 15.
- Column sizes 0–4 occur 14, 200, 85, 15 and 2 times. Check: 200 + 2·85 + 3·15 + 4·2 = 423 marks, and the 12 gene totals also sum to 423.

## Figure 2A against TCGA Table S2.2a

- Overall: bar 173.472 ÷ (1.74 × 10⁻⁶ × 10⁶ per Mb) = 173.472 ÷ 1.74 = **99.70**.
- The ratio across the eight entries runs from 96.82 (indels: 8.636 ÷ 0.0892) to 100.54 (CG transitions: 63.238 ÷ 0.629).
- Slope through the origin: Σ(bar·TCGA) ÷ Σ(TCGA²) = 99.85.
- The tracked-change parser shows 0.629 and 0.0892 are the inserted values; 0.630 and 0.0908 were deleted. With the deleted values the two ratios are 100.38 and 95.11. The overall rate (1.74) is the same in both versions.

## Selection rule in TCGA Table S2.3a

A gene is significant when CT FDR < .15 and (Fisher FDR < .15 or LR FDR < .15).

| Gene | CT FDR | Fisher FDR | LR FDR | Selected? |
|---|---|---|---|---|
| TP53 | 0 | 0 | 0 | yes |
| BRCA1 | .0008 | .2648 | .0069 | yes, by LR |
| CSMD3 | .0071 | .9450 | .0886 | yes, by LR |
| NF1 | .0154 | 1 | .0914 | yes, by LR |
| CDK12 | .0233 | 1 | .0784 | yes, by LR |
| FAT3 | .0236 | 1 | .0914 | yes, by LR |
| TTN | .0236 | 1 | .2257 | **no** |
| GABRA6 | .1181 | 1 | .0914 | yes, by LR |
| BRCA2 | .1426 | 1 | .0914 | yes, by LR |

Eight genes qualify. In seven of them Fisher alone fails.

## Figure 2B against −log10 P in TCGA Table S2.3a

- Example: BRCA1, convolution test. P = 7.62 × 10⁻⁸ gives −log10 P = 7.118. The bar reads 7.154, a difference of +0.036. This is the largest of the 21 comparisons.
- Across all 21 comparable bars the median absolute difference is 0.00358.

## Convolution test counterexample (Binomial(2, .3333), seven categories)

- P(0) = 0.6667² = 0.44448889 and P(1) = 2·0.3333·0.6667 = 0.44442222.
- Their −ln values are 0.810830 and 0.810980. Both fall in bin int(x ÷ 0.001) = 810, so the archived code merges them.
- Five ones, two zeros: 21 vectors with total probability 21·P(1)⁵·P(0)² = 0.071932. The exact inclusive tail is 0.660790; the archived code returns 0.004892.
- Six ones: probability 0.023974, exact tail 0.588859.
- Seven ones: probability 0.003424, exact tail 0.564885.
- Combined, these 29 vectors have null probability 0.09933.

## Second CT example and the LRT example

- n = 10⁶ trials, rate 0.9999 × 10⁻⁶, one observation in each of seven categories:
  - a = P(0) = 0.36791605 and b = P(1) = 0.36787962.
  - Exact tail = 1 − (a + b)⁷ + b⁷ = **0.884150**. The archived code returns 0.046799.
- LRT with one observation where five are expected (rate 5 × 10⁻⁶), seven categories:
  - Statistic = 2·7·[ln dbinom(1, 10⁶, 10⁻⁶) − ln dbinom(1, 10⁶, 5 × 10⁻⁶)] = 33.468.
  - Upper tail of χ²(7) = 2.17 × 10⁻⁵.

## Exact pair tail (uniform-margin null)

- RB1 and TP53, exact overlap distribution: P(3) = 0.000111, P(4) = 0.008129, P(5) = 0.157009, P(6) = 0.834751.
- Tail P(overlap ≤ 4) = 0.000111 + 0.008129 = **0.008240**.
- Expected overlap = 3(0.000111) + 4(0.008129) + 5(0.157009) + 6(0.834751) = 5.8264.

## Supplemental Table 3

- Sequential versus parallel coverage, wall clock: 35:48:05 ÷ 0:42:58 = 128,885 s ÷ 2,578 s = **49.99**.
- P-value summation, 1 versus 8 processors: 20:05 ÷ 14:09 = 1,205 s ÷ 849 s = **1.419**.

## Table 2 BH fit

For family size m, q_i = min over j ≥ i of p_j·m/j. Over the 25 visible ranks, m = 141 gives a maximum relative error of 0.97% and m = 140 gives 0.98%. Example, rank 1: 4.36 × 10⁻⁹⁰ × 141 = 6.15 × 10⁻⁸⁸, exactly as printed.
