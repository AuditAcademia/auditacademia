# Worked calculations

Inputs are from Table 1 (mean, standard error), Participants, and Results, Behavioral data. HS: n = 14. LS: n = 10. `recompute_stats.py` does the same sums with more digits.

## 1. Mean effects on reaction time

| Group | Priming, wakefulness | Priming, suggestion | Mean priming | Slowing under suggestion |
|---|---|---|---|---|
| HS | 720 - 650 = 70 | 794 - 722 = 72 | 71 | (722 + 794)/2 - (650 + 720)/2 = 73 |
| LS | 720 - 641 = 79 | 778 - 700 = 78 | 78.5 | (700 + 778)/2 - (641 + 720)/2 = 58.5 |
| Mean of groups | | | 74.75 ms | 65.75 ms |

## 2. Spread implied by each F

For a within-person effect in this design, F(1,22) = (effect / SE)^2, with SE = SD x sqrt(1/14 + 1/10) / 2 = SD x 0.207. SD is the pooled spread between people of that effect.

- Slowing, F = 74.38: SE = 65.75 / 8.624 = 7.62, SD = 36.8 ms.
- Priming, F = 4.54: SE = 74.75 / 2.131 = 35.1, SD = 169.5 ms.
- Exchanged: slowing SD = 149 ms, priming SD = 42 ms.

## 3. Do the printed values fit together?

For each person let B be the mean RT at wakefulness, A the mean RT under suggestion, M = (A + B)/2 and D = A - B. Then B = M - D/2, so SD(B) >= SD(M) - SD(D)/2. The pooled SD obeys the triangle inequality, so this holds for it too.

- SD(M), from suggestibility F = 0.04 (p = 0.843): group means 721.5 and 709.75 differ by 11.75. SD(M) = 11.75 / (0.2004 x 0.414) = 141.6 ms.
- SD(D) = 36.8 ms, from F = 74.38.
- So SD(B) >= 141.6 - 18.4 = 123.2 ms.
- The most Table 1 allows is the mean of the two cell SDs. HS: 28 x sqrt(14) = 104.8. LS: 36.5 x sqrt(10) = 115.4. Pooled: 109.3 ms.

123.2 > 109.3, so the values as printed cannot all hold. With each mean and standard error moved by 0.5 in the most helpful direction at once, the requirement is 110.4 and the limit 111.0. That just fits, but needs perfect correlations.

## 4. Without the suggestibility F

SD(A) <= SD(B) + SD(D) <= 109.3 + 36.8 = 146.1 ms. The pooled cell SDs under suggestion are 199 (related) and 207 (unrelated). Their mean has an SD of 146.1 only if

r = (4 x 146.1^2 - 199^2 - 207^2) / (2 x 199 x 207) = 0.04.

Slow people are slow on both kinds of word, so a correlation near zero is not credible. The most helpful rounding gives 0.09.

## 5. With the two F values exchanged

SD(D) = 149 ms. Then SD(A)^2 + SD(B)^2 = 2 x 141.6^2 + 149^2 / 2. With SD(B) = 105, SD(A) = 200. Table 1 allows up to 203. The correlation of related and unrelated RT under suggestion is 0.95. Everything fits.

This shows that an exchange would repair the numbers. It does not prove that it happened. Different standard errors from the ones the caption describes, or a wrong suggestibility F together with an unusual correlation, would also do it.

## 6. What follows

F(1,22) = 74.38 gives p < 0.001 and F(1,22) = 4.54 gives p = 0.045. Either way, both effects are below .05.

## 7. Smaller checks

- Errors: (14 x 0.5 + 10 x 0.7)/24 = 0.58% of 30 trials gives 29.8 correct. The other three cells give 28.7, 29.5 and 27.9. All match the text. Overall 3.4%.
- Scan time: 350 x 2.2 s = 770 s. Printed: 774 s.
