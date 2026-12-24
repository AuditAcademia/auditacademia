# Worked Mathematical & Statistical Verification (`reviews/pmid-32025007/r3l1c7-1`)

## 1. Plinian vs. Strombolian L1 Insertion Frequency vs. Minor Allele Frequency

From `Supplementary Table 7.xlsx` (`MOESM3`, internal tab `Supplementary Table 6`, rows 5–118, $N_{\text{loci}} = 114$), Euclidean DBSCAN clustering on $(x_i, y_i) = (\text{percSamples}_i, \text{activityRate}_i)$ with $\varepsilon = 0.8$ and $\text{min\_samples} = 5$:
$$N_\varepsilon(i) = \left\{ j \in \{1,\dots,114\} : \sqrt{(x_i - x_j)^2 + (y_i - y_j)^2} \le \varepsilon \right\}, \qquad C = \{ i : |N_\varepsilon(i)| \ge 5 \}$$
yields a single core-connected cluster of $98$ `no-hot` loci ($i$ with $N_\varepsilon(i) \cap C \ne \emptyset$) and $16$ noise/outlier loci ($N_\varepsilon(i) \cap C = \emptyset$) across the exact continuous radius window $\varepsilon \in [0.77436393, 0.81525365)$. Applying Supplementary Methods 3.1.7 ($y_i > 5$ and $x_i < 2 \implies \text{Plinian}$, otherwise $\text{Strombolian}$) reproduces all $114/114$ `activityType` labels ($8$ Strombolian, $8$ Plinian).

- **Row 24 (`2q24.1`) counterexample to universal $\text{MAF} \le 2\%$**:
  - `alleleCount` $= 974$, `alleleFreq` $f_{24} = 18.487244\%$ (implied genotyped alleles $974 / 0.18487244 \approx 5{,}268.5$), `percSamples` $= 1.720841\% < 2\%$, `activityRate` $= 6.444444 = 58/9 > 5$.
  - Because $f_{24} < 50\%$, its minor allele frequency is $\min(f_{24}, 100 - f_{24}) = 18.487244\% > 2\%$.
- **Diploid carrier upper bound check**:
  - Main text p. 91 states $1{,}075 / 2{,}814 = 38.2018\%$ of donors carried $\ge 1$ Plinian element.
  - Under a common fully genotyped diploid denominator ($2N$ alleles across $N$ donors), if all $8$ Plinian elements had insertion allele frequency $f_k \le 0.02$, Boole's inequality bounds the maximum possible number of carriers (assigning at most 1 copy per donor with zero co-occurrence) by:
    $$\frac{1}{N}\sum_{k=1}^{8} (2N f_k) = 2\sum_{k=1}^{8} f_k \le 2 \times 8 \times 0.02 = 0.3200 < 0.382018.$$
- **Mann–Whitney $U$ and exact $\binom{16}{8} = 12{,}870$ rank-sum permutation tests**:
  1. **Insertion allele frequency $f$ (as plotted in Extended Data Fig. 12c)**:
     - Strombolian ($n_1 = 8$): $\{100, 100, 100, 75.043414, 55.930949, 51.671408, 28.101671, 14.148596\}$.
     - Plinian ($n_2 = 8$): $\{18.487244, 1.885450, 0.799858, 0.248845, 0.177746, 0.035600, 0.035575, 0.035562\}$.
     - Only pair $(14.148596, 18.487244)$ has $f_{\text{Strom}} < f_{\text{Plin}}$, so $U_1 = 8 \times 8 - 1 = 63$, rank sum $R_1 = U_1 + \frac{8 \times 9}{2} = 99$, null mean $\mu_R = \frac{8 \times 17}{2} = 68$, $|R_1 - 68| = 31$.
     - One 3-way tie at $100\%$ ($t = 3$, midrank $(14+15+16)/3 = 15$): tie-adjusted variance is:
       $$\sigma_U^2 = \frac{n_1 n_2}{12}\left[(N + 1) - \frac{t^3 - t}{N(N - 1)}\right] = \frac{64}{12}\left[17 - \frac{24}{240}\right] = \frac{16}{3} \times 16.9 = 90.1\overline{3}, \quad \sigma_U = 9.493858.$$
     - With continuity correction: $z = \frac{|63 - 32| - 0.5}{\sigma_U} = \frac{30.5}{9.493858} = 3.212603 \implies P_{\text{two-sided}} = 2\Phi(-3.212603) = 0.00131538$ (matching `U = 63, P = 0.0013` printed inside Extended Data Fig. 12c and `P = 0.001` on p. 91).
     - Exact permutation count over all $\binom{16}{8} = 12{,}870$ subsets: only $\{16,15,15,15,13,12,11,10\}$ ($R=96$, Wait: midranks are $\{15,15,15,13,12,11,10,9\}$ giving $R_{\max} = 100$ and replacing rank $10$ by $9$ gives $R = 99$, plus complements $R = 36, 37$) achieve $|R - 68| \ge 31$, giving $4 / 12{,}870 = 0.00031080$.
  2. **Minor allele frequency $\text{MAF} = \min(f, 100 - f)$ (as named on pp. 90–91)**:
     - The three fixed $100\%$ Strombolian reference insertions (`1p12`, `9q32`, `22q12.1`) map to $\text{MAF} = 0.0\%$ ($t = 3$ tie at ranks $1,2,3 \implies$ midrank $2$):
       $$\text{Strombolian MAF} = \{48.328592, 44.069051, 28.101671, 24.956586, 14.148596, 0, 0, 0\}.$$
     - The 5 polymorphic Strombolian elements beat 7 of 8 Plinian elements cleanly (with $14.148596 < 18.487244$ losing to `2q24.1`), giving $5 \times 8 - 1 = 39$ wins, while the three $0\%$ loci lose to all 8 Plinian elements ($0$ wins): $U_1 = 39$, $R_1 = 75$, $|R_1 - 68| = 7$.
     - Tie variance is identical ($\sigma_U = 9.493858$), so $z = \frac{|39 - 32| - 0.5}{9.493858} = \frac{6.5}{9.493858} = 0.684653 \implies P_{\text{two-sided}} = 0.493563$; exact permutation count $= 6{,}488 / 12{,}870 = 0.504118$.

## 2. Conditional vs. Unconditional Driver Means & Marginal Sum Inequality (Fig. 2a, pp. 84–85)

Let $p_c = K_c / N$ be the fraction of tumors with $\ge 1$ driver in category $c$, and $\mu_{c \mid +} = T_c / K_c$ be the mean count among positive tumors. Then the cohort-wide unconditional mean (including zeros) is:
$$\mu_c = \frac{T_c}{N} = p_c \, \mu_{c \mid +}.$$

- **Exact point-mutation totals (p. 85)**: $T_{\text{point}} = 5{,}913$, $T_{\text{noncoding}} = 785$ ($785 / 5{,}913 = 13.2758\%$; `TERT` promoter $= 237 / 785 = 30.1911\%$, $237 / 2{,}583 = 9.1754\%$), $T_{\text{coding}} = 5{,}913 - 785 = 5{,}128$.
  - Over $N = 2{,}583$: $\mu_{\text{noncoding}} = 785 / 2{,}583 = 0.303910$ (matching $0.25 \times 1.2 = 0.30$, whereas quoting $1.2$ per tumor across $2{,}583$ implies $3{,}099.6$ calls) and $\mu_{\text{coding}} = 5{,}128 / 2{,}583 = 1.985288$ (matching $0.76 \times 2.6 = 1.976$).
- **All-driver mean vs. sum of 5 printed component marginals**:
  - Allowing nearest-unit rounding on $p$ ($\pm 0.5\%$) and nearest-tenth rounding on $\mu_{\cdot \mid +}$ ($\pm 0.05$):
    $$\mu_{\text{all}} \in \left[\frac{90.5 \times 4.55}{100},\, \frac{91.5 \times 4.65}{100}\right] = [4.11775,\, 4.25475] \quad (\text{point product } 0.91 \times 4.6 = 4.186).$$
  - Summing the 5 component lower bounds (`Coding point`, `Non-coding point`, `Rearrangements`, `SCNA`, `Germline`):
    $$\sum_{c=1}^{5} \mu_{c,\min} = \frac{75.5(2.55) + 24.5(1.15) + 25.5(1.25) + 72.5(3.35) + 16.5(1.05)}{100} = 1.92525 + 0.28175 + 0.31875 + 2.42875 + 0.17325 = 5.12775 > 4.25475.$$
  - Thus total component calls strictly exceed the `All` total by at least $5.12775 - 4.25475 = 0.873$ per tumor, requiring either merged multi-hit gene events (e.g., biallelic point + deletion counted once in `All`), excluded germline/sub-categories in `All`, or distinct denominators.

## 3. Age Regressions & Concentrated Gaussian Likelihood Ratio (Table S1, p. 84)

For $y_{gi} = \alpha_g + \beta x_{gi} + \varepsilon_{gi}$ across $N$ complete pairs in $G$ strata ($G = 1$ pooled, $G = 39$ within histology labels), demean within each stratum $\tilde{x}_{gi} = x_{gi} - \bar{x}_g$, $\tilde{y}_{gi} = y_{gi} - \bar{y}_g$:
$$\hat{\beta} = \frac{S_{xy}}{S_{xx}} = \frac{\sum_{g,i}\tilde{x}_{gi}\tilde{y}_{gi}}{\sum_{g,i}\tilde{x}_{gi}^2}, \qquad \text{RSS}_0 = \sum_{g,i}\tilde{y}_{gi}^2, \qquad \text{RSS}_1 = \text{RSS}_0 - \hat{\beta} S_{xy}.$$
- **Pooled ($G = 1$)**:
  - `all.SNVs` ($N = 2{,}554$): $\hat{\beta} = +198.26348\text{ SNVs/yr}$, $2\Delta\ell = N \ln(\text{RSS}_0 / \text{RSS}_1) = 5.6472 \implies P_{\chi^2_1} = 0.017482$ ($P_{F(1,2552)} = 0.017537$).
  - `all.Indels` ($N = 2{,}554$): $\hat{\beta} = +21.68612\text{ indels/yr}$, $P_{\chi^2_1} = 2.5347 \times 10^{-5}$ ($P_{F(1,2552)} = 2.5579 \times 10^{-5}$).
  - `SV.events` ($N = 2{,}530$): $\hat{\beta} = +1.41242\text{ SVs/yr}$, $P_{\chi^2_1} = 7.3844 \times 10^{-16}$ ($P_{\text{R anova Chisq}} = 4.9435 \times 10^{-16}$, $P_{F(1,2528)} = 7.6290 \times 10^{-16}$).
- **Within histology ($G = 39$, including 1 singleton `Bone-Benign`)**:
  - Raw `all.SNVs`: $\hat{\beta} = -131.43229\text{ SNVs/yr}$ ($P_{\text{MLE, }2554} = 0.283807$; dropping singleton $N = 2{,}553$ gives $P = 0.283901$; exact $F(1,2514)$ gives $P = 0.287657$).
  - Omitting top 5 hypermutated tumors gives $\hat{\beta} = +69.79721$ ($P = 0.1911$); omitting `ColoRect-AdenoCA` gives $+8.64832$; $\ln(1 + \text{SNV})$ gives $+0.01284$ ($P = 2.67 \times 10^{-24}$); and $22 / 26$ histologies with $n_g \ge 20$ have positive slopes.

## 4. Clopper–Pearson Lower Bound & Caller Benchmark Rounding (`onCohortDrive` & Tables S18–S19)

- In Methods 8.5, `onCohortDrive` (with known-mutation lookup withheld) classifies $982 / 1{,}032 = 95.1550\%$ of known driver observations ($468$ unique SNVs; rule-only: $805 / 1{,}032 = 78.0039\%$) and $12 / 12$ benign SNVs as passengers; under i.i.d. binomial sampling, the exact two-sided $95\%$ Clopper–Pearson lower specificity bound for $12 / 12$ is $(0.025)^{1/12} = 0.735352$.
- Across all $4 \times 4 \times 3 = 48$ printed `Precision`, `Sensitivity`, and `F1` cells in Supplementary Tables 18–19, 47 match nearest-hundredth rounding of $\text{TP}/(\text{TP}+\text{FP})$, $\text{TP}/(\text{TP}+\text{FN})$, and $2\text{TP}/(2\text{TP}+\text{FP}+\text{FN})$, while Table S19 top panel (`HCC1143`) `DKFZ Sensitivity` prints `0.77` for $14{,}627 / (14{,}627 + 4{,}217) = 14{,}627 / 18{,}844 = 0.776215$ (rounds to `0.78`).
