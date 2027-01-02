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

## 5. Would exchanging the two F values repair this?

No. It repairs the spreads, but it breaks a printed interaction.

Spreads: with F = 4.54 for slowing, SD(D) = 149 ms. Then SD(A)^2 + SD(B)^2 = 2 x 141.6^2 + 149^2 / 2. With SD(B) = 105, SD(A) = 200. Table 1 allows up to 203. The correlation of related and unrelated RT under suggestion is 0.95. Nothing in sections 3 and 4 rules this out.

Interaction: the paper gives F(1,22) < 0.06 for suggestibility x relatedness. That test and the priming test use the same error term. With the two groups weighted equally, the priming effect is (HS + LS)/2 and the interaction is HS - LS, with standard errors SE and 2 x SE. So

F_interaction = F_priming x ((HS - LS) / (HS + LS))^2

Mean priming is HS (70 + 72)/2 = 71 and LS (79 + 78)/2 = 78.5. The ratio is (-7.5 / 149.5)^2 = 0.002517.

| F for priming | Interaction F | Most helpful rounding | Printed bound |
|---|---|---|---|
| 4.54, as printed | 0.0114 | 0.0061 | < 0.06, fits |
| 74.38, exchanged | 0.1872 | 0.1007 | < 0.06, does not fit |

Most helpful rounding moves every cell by 0.5 ms, which gives 72 and 77.5: 74.375 x (5.5 / 149.5)^2 = 0.1007. Weighting the groups by size gives 0.1851 and 0.0991, so the result does not depend on the weighting.

Read the other way, the bound allows an F for priming of at most 0.06 / 0.002517 = 23.8, or 44.3 with the most helpful rounding. 74.38 cannot be the F for priming if the bound and the means are right.

The suggestibility x treatment interaction cannot decide between the two. It would be 0.90 as printed and 0.055 exchanged, but the paper does not list it among the interactions with F < 0.06 and gives no value for it.

So the printed values do not fit Table 1, except at the extreme of rounding in section 3, and exchanging them does not fit either. The cause is unresolved. It could lie in an F value, the standard errors, the means or the interaction bound, and the printed numbers do not show which.

## 6. What follows

F(1,22) = 74.38 gives p < 0.001 and F(1,22) = 4.54 gives p = 0.045. Both printed main effects are below .05.

## 7. Smaller checks

- Errors: (14 x 0.5 + 10 x 0.7)/24 = 0.58% of 30 trials gives 29.8 correct. The other three cells give 28.7, 29.5 and 27.9. All match the text. Overall 3.4%.
- Scan time: 350 x 2.2 s = 770 s. Printed: 774 s.
