# Worked Mathematics for AI Peer View (`reviews/pmid-16236738/r3l1c7-1`)

All formulas below were worked out independently and cross-checked by `verify.py`.

## 1. Figure 2B Four-Year Overall Survival Vector Geometry (Romond 2005, p. 1679)

- X-axis ticks (Years 0 to 5): `x = [353.517, 377.636, 401.757, 425.876, 449.997, 474.116]` pt (uniform spacing `24.120 ± 0.001` pt/yr). Thus Year 4 is at `x_4 = 449.997` pt.
- Y-axis ticks (100% down to 50%): `y = [435.923, 463.792, 491.661, 519.529, 547.398, 575.267]` pt (uniform spacing `27.869` pt per 10 percentage points; `y_100 = 435.923`, `y_50 = 575.267`, span `139.344` pt).
- Horizontal stroke boundaries crossing `x_4 = 449.997`:
  - Upper curve (labeled Trastuzumab, `91.4%`): edges `[459.084, 460.022]`, center `y_U = 459.553` pt.
    $$\text{OS}_U = 100 - 50 \times \frac{459.553 - 435.923}{575.267 - 435.923} = 100 - 50 \times \frac{23.630}{139.344} = 91.521\%$$
  - Lower curve (labeled Control, `86.6%`): edges `[472.440, 473.378]`, center `y_L = 472.909` pt.
    $$\text{OS}_L = 100 - 50 \times \frac{472.909 - 435.923}{575.267 - 435.923} = 100 - 50 \times \frac{36.986}{139.344} = 86.729\%$$
  - Curve gap: `91.521 - 86.729 = 4.792` percentage points (matching printed `4.8` pp; uniform `+0.125` pp ≈ `0.35` pt drawing offset).

## 2. Crude First Events, Pending Tipping Point, and Exact Fisher Tests

- Assigned: Trastuzumab `1,019 + 814 = 1,833`; Control `1,024 + 819 = 1,843`.
- Followed: Trastuzumab `864 + 808 = 1,672`; Control `872 + 807 = 1,679`.
- Pending: Trastuzumab `1,833 - 1,672 = 161` (`8` declined + `153` accepted); Control `1,843 - 1,679 = 164` (`19` declined + `145` accepted).
- First DFS events (Table 2): Trastuzumab `83 + 50 = 133` (`133/1,672 = 7.9545%`); Control `171 + 90 = 261` (`261/1,679 = 15.5450%`); crude difference `-7.5904` pp; two-sided Fisher `P = 6.9986 × 10^-12`.
- Tipping point assuming all `164` pending controls stay event-free:
  $$\frac{133 + i}{1833} > \frac{261}{1843} \iff 133 + i > \frac{261 \times 1833}{1843} = 259.5838 \iff i \ge 127 \text{ of } 161.$$
- Declined protocol therapy: `9/1,833` (`0.491%`) vs `31/1,843` (`1.682%`); two-sided Fisher `P = 0.000638`.
- Isolated first brain metastases: B-31 `21/864` vs `11/872` (`P = 0.0762`); N9831 `12/808` vs `4/807` (`P = 0.0754`); Joint `33/1,672` vs `15/1,679` (`P = 0.00878`).
- B-31 first or subsequent brain metastases: `28/864` vs `35/872` (`P = 0.4418`), adding `7` treated and `24` controls.

## 3. Power, Holm Sensitivity, and EMA p. 25 O'Brien-Fleming OS Boundary

- Schoenfeld log-rank power for `D = 710` events, 1:1 allocation, two-sided `alpha = 0.05` (`z_0.975 = 1.959964`):
  - `HR = 0.75`: `delta = sqrt(710/4) * |ln(0.75)| = 3.8323`, `power = Phi(3.8323 - 1.959964) + Phi(-5.7923) = 0.96945` (`0.96945` with `z = 1.96`).
  - `HR = 0.784` (`(0.91)(0.95)(25%) = 21.6%` attenuated): `delta = sqrt(710/4) * |ln(0.784)| = 3.2422`, `power = 0.90010` (`0.90009` with `z = 1.96`).
- Six-test Holm step-down on Table 3 secondary rows `[0.0001, 0.0001, 0.015, 0.02, 0.48, 0.002]`:
  Sorted multipliers `6, 5, 4, 3, 2, 1` with step-down monotonicity give `[0.0006, 0.0006, 0.045, 0.045, 0.48, 0.008]`.
- EMA/234266/2011 p. 25 OS interim monitoring boundary:
  - Information fraction at 154 deaths of 710 planned: `t = 154 / 710 = 0.2169` (~22%).
  - Formal O'Brien-Fleming two-sided boundary reported by EMA p. 25: `P = 1.5 × 10^-6` (`|z| = 4.8112`).
  - Romond 2005 OS `P = 0.015` corresponds to `|z| = 2.4324`, far short of the `4.8112` formal boundary.

## 4. Olson et al. 2013 Meta-Analysis & Sensitivities

For 2×2 counts `(a_i, n_i, c_i, m_i)`:
- **Mantel–Haenszel RR with Greenland–Robins variance**:
  $$R = \sum \frac{a_i m_i}{n_i + m_i}, \quad S = \sum \frac{c_i n_i}{n_i + m_i}, \quad \text{RR}_{\text{MH}} = \frac{R}{S}, \quad \text{Var}(\ln \text{RR}_{\text{MH}}) = \frac{\sum \left[(a_i+c_i)n_i m_i - a_i c_i(n_i+m_i)\right]/(n_i+m_i)^2}{R S}.$$
  - As printed `[(32,1055,17,1046), (45,1903,21,1087), (37,1703,32,1698), (11,260,8,268)]`: `RR_MH = 1.3459 (95% CI 1.0164–1.7823), P = 0.0381`; `RR_IV = 1.3419 (1.0121–1.7792), P = 0.0410`.
  - N9831 sequential only `(15,1097,21,1087)`: `RR_MH = 1.2153 (0.9037–1.6343), P = 0.1971`.
  - N9831 concurrent only `(29,973,19,971)`: `RR_MH = 1.4331 (1.0728–1.9145), P = 0.0149`.
  - Swap Arm B only `(41,2046,21,1087)`: `RR_MH = 1.2843 (0.9690–1.7020), P = 0.0817`.
  - Drop B-31: `RR_MH = 1.2126 (0.8785–1.6739), P = 0.2411`.
- **DerSimonian–Laird among printed mixed denominators** `[(32,137,17,243), (45,313,21,225), (37,369,32,458), (11,44,8,52)]`:
  `Q = 6.2589`, `tau^2 = 0.08536`, `RR_DL = 1.8522 (95% CI 1.2408–2.7648), P = 0.00256`.

## 5. EBCTCG 2021 Peto Log-Rank Pooling (Supplement p. 19)

$$\text{RR} = \exp\left(\frac{\sum (O_i - E_i)}{\sum V_i}\right), \quad 95\%\text{ CI} = \exp\left(\frac{\sum (O_i - E_i)}{\sum V_i} \pm \frac{z_{0.975}}{\sqrt{\sum V_i}}\right).$$
- Distinct women: `8,299 + 8,328 - 1,697 (HERA 3-way) - 1,066 (N9831 3-way) = 13,864`.
- All 8 rows (printed totals): brain `O-E = -7.5, V = 78.7` → `RR = 0.909 (0.729–1.134), P = 0.398`; outside brain `O-E = -287.4, V = 560.7` (row sum `560.8`) → `RR = 0.599 (0.551–0.651), P = 6.70 × 10^-34`.
- Five non-US trials (FinHer, HERA, PACS 04, BCIRG 006, NOAH): brain `O-E = -6.8, V = 44.2` → `RR = 0.857 (0.638–1.151), P = 0.306`; outside brain `O-E = -160.3, V = 349.9` → `RR = 0.632 (0.570–0.702), P = 1.04 × 10^-17`.
