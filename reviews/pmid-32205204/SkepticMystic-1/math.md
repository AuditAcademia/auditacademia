# Worked sums

Counts come from Supplementary Table 1, one row per patient. `rebuild.py` does the same sums and `output.txt` shows its output. Patient numbers are those in the table.

## 1. Day 6, treated against untreated

- Treated, marked NEG on day 6: patients 18, 19, 20, 22, 23, 26, 27, 31, 32, 33, 34, 35, 36 = 13
- Patient 29: negative on days 2, 3 and 4, not tested on days 5 and 6. Counted negative: 13 + 1 = 14
- Untreated, marked NEG on day 6: patients 1 and 2 = 2
- 14 / 20 = 70.0%, 2 / 16 = 12.5%, difference 57.5 points, as printed
- Pearson chi-square: 36 × (14 × 14 - 6 × 2)² / (20 × 16 × 16 × 20) = 36 × 33,856 / 102,400 = 11.90, p = 0.0006

## 2. Azithromycin added, against hydroxychloroquine alone

- Both drugs: 6 / 6. Hydroxychloroquine alone: 8 / 14 (patient 29 included)
- 14 of the 20 are negative. Chance that all 6 patients on both drugs are among them: C(14,6) / C(20,6) = 3,003 / 38,760 = 0.0775
- The equally or less likely results on the other side are 2 of 6 (91 × 15 / 38,760 = 0.0352), 1 of 6 (14 × 6 / 38,760 = 0.0022) and 0 of 6 (1 / 38,760)
- Two-sided Fisher p = 0.0775 + 0.0352 + 0.0022 + 0.00003 = 0.115

The p-value printed in Table 3 for day 6 (< 0.001) compares three groups, untreated patients included.

With the six removed patients counted as not cleared:

| Removed patients on both drugs | Both drugs | Hydroxychloroquine alone | Fisher p |
| ---: | ---: | ---: | ---: |
| 0 | 6 / 6 | 8 / 20 | 0.017 |
| 1 | 6 / 7 | 8 / 19 | 0.081 |
| 2 | 6 / 8 | 8 / 18 | 0.216 |

The paper does not clearly say which row is right.

## 3. Effect by symptoms

- With symptoms: treated 12 / 18, untreated 0 / 12
- Without symptoms: treated 2 / 2, untreated 2 / 4
- All 12 negatives among those with symptoms were treated, and both treated patients without symptoms were negative. With 14 treated negatives in total, no other split is possible. The table holds no information on whether the effect differs.

## 4. Serum level

The 20 values add up to 10.237. 10.237 / 20 = 0.51. The paper prints 0.46.
