# Worked math (by hand, cross-checked by recheck.py)

## 1. Four-year survival order versus the death hazard ratio
Under proportional hazards, S_T(t) = S_C(t)^HR, so HR ≈ ln S_T / ln S_C.
- 3 y (text and figure agree): ln 0.943 / ln 0.917 = (−0.05870) / (−0.08665) = 0.677
- 4 y, text order (T 86.6, C 91.4): ln 0.866 / ln 0.914 = (−0.14387) / (−0.08992) = 1.600
- 4 y, figure order (T 91.4, C 86.6): (−0.08992) / (−0.14387) = 0.625
- Reported death HR = 0.67 (95% CI 0.48–0.93). Only the figure order fits. The printed difference "+4.8" (91.4 − 86.6) also has the same sign as the 3-y gain of +2.5.

## 2. Printed differences and CI midpoints (rounding)
| Quantity | Display difference | Printed | CI midpoint |
| --- | --- | --- | --- |
| OS 3 y | 94.3 − 91.7 = 2.6 | 2.5 | (0.1+5.0)/2 = 2.55 |
| OS 4 y | 91.4 − 86.6 = 4.8 | 4.8 | (0.6+9.0)/2 = 4.8 |
| DFS 3 y | 87.1 − 75.4 = 11.7 | 11.8 | (8.1+15.4)/2 = 11.75 |
| DFS 4 y | 85.3 − 67.1 = 18.2 | 18.2 | 18.2 |
| Distant 3 y | 90.4 − 81.5 = 8.9 | 8.8 | 8.8 |
| Distant 4 y | 89.7 − 73.7 = 16.0 | 15.9 | 15.95 |
Every gap of ±0.1 can come from rounding the two estimates separately. None of them reverses a sign.

## 3. Flow and events
- Treated assigned: 1019 + 814 = 1833. Control assigned: 1024 + 819 = 1843.
- Followed: (1 + 863) + (0 + 808) = 1672 treated, and (8 + 864) + (4 + 803) = 1679 control.
- Pending: 1833 − 1672 = 161 and 1843 − 1679 = 164.
- Table 2, treated: B-31 15+60+2+2+4 = 83; N9831 12+30+1+3+4 = 50; total 133.
- Table 2, control: B-31 35+111+6+15+4 = 171; N9831 22+63+0+3+2 = 90; total 261.
- Tipping value: (133+i)/1833 > 261/1843 requires i > 261·1833/1843 − 133 = 259.58 − 133 = 126.58, so i = 127.

## 4. Mantel–Haenszel RR with Greenland–Robins variance (Olson rows)
Each stratum is (a/n1 treated, c/n0 control), with N = n1 + n0.
- Strata: B-31 32/1055 vs 17/1046; N9831 45/1903 vs 21/1087; HERA 37/1703 vs 32/1698; PACS 11/260 vs 8/268.
- R = Σ a·n0/N, S = Σ c·n1/N, RR_MH = R/S = 1.346.
- Var(ln RR) = Σ[(a+c)·n1·n0 − a·c·N]/N² ÷ (R·S). This gives a 95% CI of 1.016–1.782 and P = 0.038. Olson printed 1.35 (1.02–1.78), P = 0.038.

## 5. EBCTCG Peto estimates
- RR = exp((O−E)/V), with 95% CI exp((O−E)/V ± 1.96/√V).
- Brain: exp(−7.5/78.7) = exp(−0.0953) = 0.909. The half-width is 1.96/√78.7 = 0.2209, giving 0.729–1.134.
- Five non-US trials, brain: O−E = −1.1 −5.4 +0.7 −1.3 +0.3 = −6.8 and V = 1.3+24.7+4.4+10.5+3.3 = 44.2, so RR = 0.857.
- Five non-US trials, elsewhere: O−E = −3.9 −96.2 −9.7 −42.3 −8.2 = −160.3 and V = 349.9, so RR = 0.632 (0.570–0.702).

## 6. Power
- Schoenfeld, 1:1 allocation: z = √(D/4)·|ln HR| − 1.96.
- HR 0.75, D = 710: √177.5·0.2877 = 3.833, so power = Φ(1.873) = 0.969.
- HR 0.784: 13.323·0.2433 = 3.242, so power = Φ(1.282) = 0.900.
