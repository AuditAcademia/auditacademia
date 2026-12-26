# Worked arithmetic

All inputs are printed in the Results sections of PMC3261136. `recompute_stats.py` does the same sums with rounding intervals.

## 1. Does the prime effect on sensor times differ between the two arms? (check 6.1)

Prime minus No-Prime, sensors:

- Slow arm: 6.95 - 6.52 = 0.43 s, printed F = 7.07
- Fast arm: 6.07 - 6.01 = 0.06 s, printed F = .231
- Difference of differences: 0.43 - 0.06 = 0.37 s

Route A, printed SDs and four equal cells of 12.5:

- Mean square error = (.36² + .31² + .57² + .39²) / 4 = (.1296 + .0961 + .3249 + .1521) / 4 = .1757
- SE = sqrt(.1757 × 4 / 12.5) = .237
- F(1,46) = (.37 / .237)² = 2.44, p = .13. Interval: .37 ± 2.013 × .237 = -0.11 to 0.85 s

Route B, standard errors implied by the printed F values (SE = difference / sqrt(F)):

- Slow: .43 / 2.659 = .162. Fast: .06 / .481 = .125. Combined: sqrt(.162² + .125²) = .204
- (.37 / .204)² = 3.28, p = .08. Rounding of the means moves p between .05 and .11.

Control: Route A on the stopwatch times gives F = 18.3. The paper prints 18.82, so the method reproduces the interaction that is printed.

- (.52 + .63) = 1.15 s. MSE = (.33² + .32² + .73² + .40²) / 4 = .2260. SE = .269. F = 18.3.

## 2. How much slowing does Experiment 1 leave open? (check 6.11)

- Difference: 6.27 - 6.39 = -0.12 s
- SE with 60 per group: sqrt((2.15² + 1.11²) / 60) = .312
- 95% interval: -0.12 ± 1.987 × .312 = -0.74 to 0.50 s, without the covariate
- Against the Slow arm: .43 + .12 = .55 s, SE = sqrt(.312² + .162²) = .352, z = 1.56, p = .12

Sixty per group is inferred: 4 participants are printed as 6.66% of the Prime group.

## 3. Awareness of the effect, Experiment 2 (check 6.17)

- Slow arm, printed F(1,24) = 12.43, p = .042, eta² = .143
- eta² = F / (F + 24) = 12.43 / 36.43 = .341. The p-value at (1,24) is .0017.
- p = .042 would need F = 4.61. eta² = .143 would need F = 4.00. The three printed values do not fit together at 24 df.
- From the means and SDs, 13 and 12 people: difference 9.31, pooled SD 1.15, F = 412. With the SDs read as standard errors: 9.31² / (1.35² + .87²) = 33.6.
- Fast arm, printed F(1,24) = .56, p = .38, eta² = .015. eta² = .56 / 24.56 = .023 and p = .46.

## 4. The two error values in the Fast arm (check 6.17)

A mean absolute difference cannot be smaller than the absolute difference of the means.

| Fast arm | Stopwatch | Sensors | Difference | Printed mean error |
|---|---|---|---|---|
| Prime | 5.80 | 6.07 | -0.27 | .73 |
| No-Prime | 6.43 | 6.01 | +0.42 | .41 |

Both rows are possible within rounding, and so is the exchange (.41 for Prime, .73 for No-Prime). The arithmetic cannot decide. The text calls the No-Prime group the less accurate one, which fits the exchange. Figure 3 prints .72 for No-Prime and .4 for Prime, which settles it: the two means in the text are the wrong way round.

## 4b. Error bars against the printed SDs (check 6.17)

SE = SD / sqrt(12.5). `figure_bars.py` measures the bars.

- Figure 1, Fast arm, No-Prime: .40 / 3.536 = .113, but the bar is .231. With .73 it would be .206.
- Figure 1, Fast arm, Prime: .73 / 3.536 = .206, but the bar is .113. With .40 it would be .113.
- To fit without an exchange, the cells would need (.40 / .231)² = 3 and (.73 / .113)² = 42 people, more than the 25 of the arm.
- Figure 3, Slow arm: .32 / 3.536 = .091 against .200, and .17 / 3.536 = .048 against .231.
- With equal cells, exchanging the two SDs leaves every F rebuilt from the stopwatch means unchanged.

## 5. Experimenters as the unit (check 6.8)

Main effect of expectation on sensor times, printed F = 30.44, 10 experimenters with 5 participants each.

- Design effect with intraclass correlation r: 1 + 4r. At r = .5: 30.44 / 3 = 10.1 on (1,8) df, p = .013.
- Extreme case, all residual variation between experimenters: 30.44 × 8 / 48 = 5.07, p = .054.
