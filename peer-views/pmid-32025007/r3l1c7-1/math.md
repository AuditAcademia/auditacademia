# Worked Calculations for AI Peer View (`reviews/pmid-32025007/r3l1c7-1`)

All calculations below were performed independently from the publisher files (`s41586-020-1969-6.pdf`, `41586_2020_1969_MOESM1_ESM.pdf`, `41586_2020_1969_MOESM2_ESM.pdf`, `41586_2020_1969_MOESM3_ESM.zip`) and public comparison tables, and cross-checked in [verify_pmid_32025007.py](verify_pmid_32025007.py).

## 1. Headline: Plinian vs Strombolian L1 Source Elements (Table S7, pp. 90–91, Extended Data Fig. 12c)

### 1.1 Row 24 (`2q24.1`) and Plinian allele-count decomposition
From `Supplementary Table 7.xlsx` (rows 5–118; 114 loci: 70 non-reference, 44 reference, 22 fixed at 100%):
- Row 24 (`2q24.1`, `activityType = plinian`): `alleleCount = 974`, `alleleFreq = 18.4872439813%`, `percSamples = 1.7208413001912%` (`< 2%`), `activityRate = 6.44444444444444` (`> 5`).
- Sum of `alleleCount` across all 8 Plinian loci:
  $$13 + 974 + 10 + 2 + 102 + 43 + 2 + 2 = 1{,}148$$
- Sum of `alleleCount` across the 7 Plinian loci other than `2q24.1`:
  $$1{,}148 - 974 = 174$$
  Even if every one of those 174 copies occurred in a distinct donor, the other seven Plinian loci could cover at most $174 / 2{,}814 = 6.18\%$ of donors.
- Reported carrier rate (p. 91): $1{,}075 / 2{,}814 = 0.382018$ ($38.20\%$).
- Union bound if all 8 autosomal Plinian loci had insertion allele frequency $p_i \le 0.02$ in the same fully observed diploid cohort of $N$ donors ($2N$ alleles per locus):
  $$\Pr\left(\ge 1\text{ Plinian copy}\right) \le \sum_{i=1}^{8} \frac{2 N p_i}{N} \le 8 \times 2 \times 0.02 = 0.32 \quad (32\%)$$
  Since $38.20\% > 32\%$, the universal $\text{MAF} \le 2\%$ claim is arithmetically incompatible with the reported carrier frequency under common diploid coverage, and Table S7 row 24 directly shows why (`2q24.1` contributes 974 of 1,148 alleles).

### 1.2 Mann–Whitney U test: insertion frequency vs minor allele frequency
- **Strombolian insertion `alleleFreq` (%) ($n_1 = 8$):**
  `[100.0, 51.671408, 28.101671, 100.0, 14.148596, 100.0, 75.043414, 55.930949]`
- **Plinian insertion `alleleFreq` (%) ($n_2 = 8$):**
  `[0.248845, 18.487244, 0.177746, 0.035600, 1.885450, 0.799858, 0.035562, 0.035575]`
- Pairwise comparisons ($8 \times 8 = 64$): only `14.148596 < 18.487244` favors Plinian; the other 63 pairs favor Strombolian, so $U_1 = 63$.
- With one 3-way tie at `100.0` ($t = 3$, $t^3 - t = 24$), $N = 16$:
  $$\mu_U = \frac{n_1 n_2}{2} = 32, \qquad \sigma_U = \sqrt{\frac{n_1 n_2}{12}\left((N+1) - \frac{t^3 - t}{N(N-1)}\right)} = \sqrt{\frac{64}{12}\left(17 - \frac{24}{240}\right)} = \sqrt{90.133333} = 9.493858$$
  With continuity correction ($\Delta = 0.5$):
  $$z = \frac{|63 - 32| - 0.5}{9.493858} = \frac{30.5}{9.493858} = 3.212603, \qquad P = 2\,\Phi(-3.212603) = 0.001315$$
  This matches Extended Data Fig. 12c (`U = 63`, `P = 0.0013`). Without continuity correction, $z = 31 / 9.493858 = 3.265269$, $P = 0.001094$. Exact two-sided midrank permutation across $\binom{16}{8} = 12{,}870$ splits yields $4 / 12{,}870 = 0.000311$.
- **Folded minor allele frequency $\min(f, 100 - f)$ (%)**:
  - Strombolian MAF: `[0.0, 48.328592, 28.101671, 0.0, 14.148596, 0.0, 24.956586, 44.069051]`
  - Plinian MAF: identical to insertion `alleleFreq` (all $< 50\%$).
  - The 3 fixed loci (`MAF = 0.0%`) lose to all 8 Plinian loci ($3 \times 8 = 24$ losses), plus `14.148596 < 18.487244` ($1$ loss), leaving $U_1 = 64 - 25 = 39$.
  - Same tie structure ($t = 3$ at `0.0`), same $\sigma_U = 9.493858$:
    $$z = \frac{|39 - 32| - 0.5}{9.493858} = \frac{6.5}{9.493858} = 0.684653, \qquad P = 2\,\Phi(-0.684653) = 0.493563$$
  - Exact two-sided midrank permutation: $6{,}488 / 12{,}870 = 0.504118$.

### 1.3 Source-element contribution denominator
- Common integer denominators of Table S7 columns `contribution` and `percSamples`: $m = 3{,}541$ germline transductions and $a = 1{,}046$ active samples.
- Sum of the 16 hot elements: $2{,}440$.
  - Over the 114-source denominator: $2{,}440 / 3{,}541 = 68.91\%$.
  - Over the companion Table 2 non-rearranged `Orphan + Partnered` row count ($3{,}669 = 3{,}471\text{ GERMLINE} + 198\text{ SOMATIC}$): $2{,}440 / 3{,}669 = 66.50\%$ (printed as $67\%$ on p. 91).

## 2. Driver Averages, Marginal Sum Inequality, and No-Driver Bounds (Fig. 2a, pp. 84–87)

- Published point-driver totals (p. 85): $785$ non-coding out of $5{,}913$ driver point mutations $\implies 5{,}913 - 785 = 5{,}128$ coding point mutations ($785 / 5{,}913 = 13.28\%$; TERT $237 / 785 = 30.19\%$).
- Across all $n = 2{,}583$ white-listed tumors:
  - Non-coding point drivers per tumor: $785 / 2{,}583 = 0.3039$ (vs conditional-on-positive $1.2$; check $0.25 \times 1.2 = 0.30$).
  - Coding point drivers per tumor: $5{,}128 / 2{,}583 = 1.9853$ (vs conditional-on-positive $2.6$; check $0.76 \times 2.6 = 1.976$).
- All-driver mean including zeros from Fig. 2a (`91%`, `4.6`):
  $$0.91 \times 4.6 = 4.186, \qquad \text{rounding interval } [0.905 \times 4.55,\; 0.915 \times 4.65] = [4.11775,\; 4.25475]$$
- Sum of the five category means weighted by their positive proportions (`Coding`, `Non-coding`, `Rearrangements`, `SCNA`, `Germline`):
  $$0.76(2.6) + 0.25(1.2) + 0.26(1.3) + 0.73(3.4) + 0.17(1.1) = 1.976 + 0.300 + 0.338 + 2.482 + 0.187 = 5.283$$
  Rounding lower bound:
  $$0.755(2.55) + 0.245(1.15) + 0.255(1.25) + 0.725(3.35) + 0.165(1.05) = 5.12775 > 4.25475$$
  In the open ICGC driver catalog ($1{,}782$ non-US samples, $1{,}613$ positive, $8{,}469$ rows), $1{,}520$ of $6{,}702$ unique `(sample_id, gene)` pairs span multiple categories (predominantly biallelic `SDeletion/SMutation`), reducing the per-positive average from $8{,}469/1{,}613 = 5.2505$ raw rows to $6{,}917/1{,}613 = 4.2883$ (biallelic-collapsed) or $6{,}702/1{,}613 = 4.1550$ (unique gene hits).
- No-driver count bounds for $n = 2{,}583$:
  - $90.5\% \le 100k/2583 < 91.5\% \iff k \in [2{,}338,\, 2{,}363] \implies 2{,}583 - k \in [220,\, 245]$.
  - $5.25\% \le 100r/2583 < 5.35\% \iff r \in \{136, 137, 138\}$ ($169 - r \in \{33, 32, 31\}$).

## 3. Benchmark, Age Regressions, Read Lengths, and Caller Metrics

- **Methods 8.5 benchmark:** $982 / 1{,}032 = 95.16\%$ (full onCohortDrive), $805 / 1{,}032 = 78.00\%$ (rule-only). Exact two-sided 95% Clopper–Pearson lower confidence limit for $12 / 12$ independent benign variants:
  $$p_L = 0.025^{1/12} = 0.735352$$
- **Age regressions (Table S1, $n = 2{,}554$ for SNVs/Indels, $n = 2{,}530$ for SVs):**
  - Pooled OLS slope $\hat{\beta} = S_{xy}/S_{xx}$, Gaussian MLE likelihood-ratio statistic $\Lambda = n \ln(\text{RSS}_0 / \text{RSS}_1) \sim \chi^2_1$, verified alongside exact $F_{1, n-k-1}$ tests:
    - SNVs pooled: $+198.26\text{ /yr}$ ($p_{\text{LR}} = 0.01748$, $p_F = 0.01754$); within 39 histologies: $-131.43\text{ /yr}$ ($p_{\text{LR}} = 0.2838$, $p_F = 0.2877$); omitting top 5 burdens: $+69.80$; omitting `ColoRect-AdenoCA`: $+8.65$; $\log(1+\text{SNV})$: $+0.01284$ ($p_{\text{LR}} = 2.67 \times 10^{-24}$); $22 / 26$ groups with $n \ge 20$ have positive slope.
    - Indels pooled: $+21.69\text{ /yr}$ ($p_{\text{LR}} = 2.53 \times 10^{-5}$); within histologies: $+12.04$ ($p_{\text{LR}} = 0.1284$).
    - SVs pooled: $+1.412\text{ /yr}$ ($p_{\text{LR}} = 7.38 \times 10^{-16}$, $p_F = 7.63 \times 10^{-16}$); within histologies: $+0.469$ ($p_{\text{LR}} = 0.0280$).
- **Table S10 read lengths ($N = 5{,}436$):**
  - Counts: $107$ samples $< 100\text{ bp}$, $1{,}514$ at $100\text{ bp}$, $3{,}553$ at $101\text{ bp}$, $262$ samples $> 101\text{ bp}$.
  - Cumulative counts: $\le 100\text{ bp} = 1{,}621$ ($29.82\%$); $\le 101\text{ bp} = 5{,}174$ ($95.18\%$).
  - Hence both exclusive and inclusive 25th, 50th, and 75th percentiles are `[100, 101, 101]` (vs printed `100-112`). Weighted mean $= 101.381\text{ bp}$, sample s.d. $= 5.298\text{ bp}$ (vs Methods p. 20 `mean = 106.2, s.d. = 16.7`).
- **Table S19 (top panel, HCC1143) DKFZ Sensitivity:**
  $$\frac{\text{TP}}{\text{TP} + \text{FN}} = \frac{14{,}627}{14{,}627 + 4{,}217} = \frac{14{,}627}{18{,}844} = 0.776215 \quad (\text{printed } 0.77,\; \text{error } 0.006215 > 0.005)$$
  All other 47 of 48 metrics in Tables S18–S19 round within $\pm 0.005$.
