# Worked Mathematical Derivations for `reviews/pmid-20668451/r3l1c7-1`

## 1. Benjamini–Hochberg Step-Up Multiplicity Adjustment and Score Rounding (`S5-qscore`)

In Supplementary Table 5 (`MOESM273_ESM.xls`, sheet `S5-qscore`, Excel rows `3..17693`), there are $M_{\text{all}} = 17{,}691$ printed gene-by-stratum comparisons spanning $1{,}470$ genes across $13$ strata ($12$ strata with $1{,}470$ rows each plus `Lung Cancer (Carcinoma Small Cell)` with $51$ mutation-positive rows: $12 \times 1{,}470 + 51 = 17{,}691$).

- Exactly $M_+ = 3{,}311$ rows have protein-altering event count $k_i = \text{mut\_count}_i > 0$ (all with $p_i = \text{pval\_mut}_i < 1$).
- The remaining $M_0 = 14{,}380$ rows have $k_i = 0$, $p_i = 1.0$, sample size $N_i \ge 8$, and displayed `qscore_mut` $= 0$.

For an ordered family of $m$ p-values $p_{(1)} \le p_{(2)} \le \cdots \le p_{(m)}$, the Benjamini–Hochberg (BH) step-up adjusted value and displayed score are:

$$q_{(i)}(m) = \min\left(1,\; \min_{j \ge i} \frac{m \, p_{(j)}}{j}\right), \qquad S_{(i)}(m) = \operatorname{round}\!\left(\min\bigl(16,\; -\log_{10} q_{(i)}(m)\bigr),\; 2\right).$$

1. **Positive-only family ($m = M_+ = 3{,}311$)**:
   - Evaluating $S_{(i)}(3{,}311)$ reproduces all $3{,}311$ printed `qscore_mut` values in column `Q` with zero discrepancies (`0.00` maximum difference in both IEEE-754 binary64 and 50-digit decimal arithmetic).
   - Thresholding on the rounded score $S_{(i)}(3{,}311) \ge 1.00$ selects $149$ rows across $77$ genes, matching `mut_sigificant == "Y"` in column `S`.
   - Thresholding on the unrounded adjusted p-value $q_{(i)}(3{,}311) \le 0.10$ selects $146$ rows across $74$ genes. Three genes (`EXOC2` row `9210`, `MNAT1` row `15447`, and `ROS1` row `9933`) tie at rank $149$ with raw $p = 0.0045274819$ (step-up governed by rank $149$):
     $$q = \frac{3{,}311 \times 0.0045274819}{149} = 0.1006005375 > 0.10, \qquad -\log_{10}(0.1006005375) = 0.9973997 \xrightarrow{\text{2 d.p.}} 1.00.$$

2. **All printed comparisons ($m = M_{\text{all}} = 17{,}691$)**:
   - Because all $14{,}380$ zero-event rows have $p_j = 1.0$, every rank $j \le 3{,}311$ retains its exact ordering while the BH multiplier before capping increases by:
     $$\frac{M_{\text{all}}}{M_+} = \frac{17{,}691}{3{,}311} = 5.34309876\ldots$$
   - For example, `IL1A` (`S5` row `16194`, $k = 1$ in $N = 5$ small-cell lung tumors, $p = 0.0043564829$, rank $145$, governed by rank $146$ where $p_{(146)} = 0.0043866171$) shifts from:
     $$q(3{,}311) = \frac{3{,}311 \times 0.0043866171}{146} = 0.09947803 \quad \text{to} \quad q(17{,}691) = \frac{17{,}691 \times 0.0043866171}{146} = 0.53152096.$$
   - Across all $17{,}691$ rows, $62$ rows covering $21$ distinct genes satisfy $q(17{,}691) \le 0.10$ (identical whether unrounded or rounded to 2 decimal places). Padding `Lung Cancer (Carcinoma Small Cell)` with $1{,}419$ unit p-values ($m = 1{,}470 \times 13 = 19{,}110$) also leaves $62$ rows and $21$ genes.

3. **Zero-truncated (conditional) Poisson adjustment on $M_+ = 3{,}311$**:
   - Under $X \sim \operatorname{Poisson}(\lambda)$, the upper tail for $k \ge 1$ is the regularized lower incomplete gamma integral:
     $$p = \Pr(X \ge k \mid \lambda) = \sum_{j=k}^{\infty} \frac{e^{-\lambda}\lambda^j}{j!} = \frac{1}{(k-1)!}\int_0^{\lambda} t^{k-1}e^{-t}\,dt = P(k, \lambda),$$
     which is strictly increasing in $\lambda > 0$, so $\lambda = P^{-1}(k, p)$ is uniquely defined for $0 < p < 1$.
   - Conditioning on entry into the $X \ge 1$ subset yields:
     $$p_{\text{cond}} = \Pr(X \ge k \mid X \ge 1, \lambda) = \frac{\Pr(X \ge k \mid \lambda)}{1 - e^{-\lambda}} = \frac{p}{1 - e^{-\lambda}}.$$
   - For $k = 1$, $p = 1 - e^{-\lambda}$ gives $p_{\text{cond}} = 1$. For $k > 1$, as $p \to 0^+$ ($\lambda \to 0^+$), $p \sim \lambda^k / k!$ and $1 - e^{-\lambda} \sim \lambda$, so $\lim_{\lambda \to 0^+} p_{\text{cond}} = \lim_{\lambda \to 0^+} \lambda^{k-1}/k! = 0$ (covering the $18$ stored zero tails in `KRAS`, `PIK3CA`, and `TP53`, all with $k \ge 5$).
   - Applying BH across the $3{,}311$ conditional p-values yields $66$ rows across $23$ genes at $q_{\text{cond}} \le 0.10$.

4. **Two-stage gene-level multiplicity check**:
   - Applying a 13-stratum Bonferroni correction per gene $p_g^{\text{Bonf}} = \min\bigl(1,\, 13 \min_{s} p_{g,s}\bigr)$ followed by BH across the $1{,}470$ genes yields $18$ genes at $q \le 0.10$ (Šidák $1 - (1 - \min_s p_{g,s})^{13}$ and stratum-count Bonferroni $\min(1, k_g \min_s p_{g,s})$ likewise yield $18$ genes).

---

## 2. Copy-Number Binomial Upper Tail on Matched Inputs (`S5` vs. `S10b`)

In `S10b - bkgd alteration freq` row `3` (`Breast Cancer`), the CGH sample count is $N = 156$ and the background copy-altered rate is:

$$p_0 = 0.04841666666666666 \quad \left(= \frac{37.765}{780} \approx 0.0390192308 + 0.0093974359\right).$$

For a gene in `Breast Cancer` with $N = 156$, $5$ copy gains, and $2$ copy losses ($k = 5 + 2 = 7$ altered samples under mutually exclusive per-gene calls), the exact binomial upper tail is:

$$\Pr\bigl(\operatorname{Binomial}(156, p_0) \ge 7\bigr) = 1 - \sum_{j=0}^{6} \binom{156}{j} p_0^j (1 - p_0)^{156 - j} = 0.63428261.$$

Eight `Breast Cancer` rows in `S5` share identical `(N=156, gain=5, loss=2)` inputs (`BMP4` row `103`, `FGF10` row `390`, `FOXG1B` row `435`, `GRM1` row `490`, `MYSM1` row `770`, `RASD2` row `1063`, `RBBP8` row `1075`, `XRCC2` row `1445`), yet column `P` (`pval_copy_altered`) prints `0.0`, `0.70850`, `0.63488`, `0.46833`, `0.98463`, `0.49341`, `0.49341`, and `0.0`.

---

## 3. Replication Colony Two-Sample $t$-Test and Exact Rank-Sum Lattice

### A. Unpaired Equal-Variance $t$-Test (`counts.xlsx` `Sheet3 C6:D8`)

Observed colony counts ($>200\;\mu\text{m}$ diameter, $n_1 = n_2 = 3$):
- `GNAO1 R243H`: $x = (268, 312, 324)$, $\sum x_i = 904$, $\bar{x} = \frac{904}{3} = 301.333333$, sample variance $s_x^2 = \frac{1}{2}\sum (x_i - \bar{x})^2 = \frac{2608}{3} = 869.333333$ ($s_x = 29.484459$; note `Sheet3` row `10` stores `=STDEVP(...)` $= 24.073960$).
- `GNAO1 WT`: $y = (216, 184, 196)$, $\sum y_i = 596$, $\bar{y} = \frac{596}{3} = 198.666667$, sample variance $s_y^2 = \frac{1}{2}\sum (y_i - \bar{y})^2 = \frac{784}{3} = 261.333333$ ($s_y = 16.165808$; `STDEVP` $= 13.199327$).

Pooled variance, standard error, test statistic ($\text{df} = 4$), and Cohen's $d$:

$$s_p^2 = \frac{s_x^2 + s_y^2}{2} = \frac{1696}{3} = 565.333333, \qquad \operatorname{SE} = \sqrt{s_p^2\left(\frac{1}{3} + \frac{1}{3}\right)} = \sqrt{\frac{3392}{9}} = 19.413626,$$

$$t = \frac{\bar{x} - \bar{y}}{\operatorname{SE}} = \frac{308 / 3}{\sqrt{3392 / 9}} = \frac{308}{\sqrt{3392}} = \frac{77}{\sqrt{212}} = 5.28838171, \qquad d = \frac{\bar{x} - \bar{y}}{s_p} = \frac{308 / 3}{\sqrt{1696 / 3}} = 4.31794559.$$

For $\nu = 4$ degrees of freedom, the Student-$t$ density is $f_4(z) = \frac{3}{8}(1 + z^2/4)^{-5/2}$, which integrates in closed form with $u = t / \sqrt{4 + t^2} = 77 / \sqrt{6777} = 0.93534457$:

$$p_{\text{two-sided}} = 2\int_t^{\infty} \frac{3}{8}\left(1 + \frac{z^2}{4}\right)^{-5/2} dz = 1 - \frac{3u - u^3}{2} = 0.00613520,$$

matching Errington et al. (2021) Figure 3A (`t(4) = 5.29, p = 0.0061`) and `meta.csv` (`d = 4.31794558650874`).

### B. Exact Finite-Sample Rank-Sum Resolution (`power.xlsx` `Protocol 3 G30:G32`)

With $n_1 = 3$ and $n_2 = 3$ untied observations, there are $\binom{6}{3} = 20$ equiprobable rank allocations under the exchangeability null. Complete separation assigns ranks $\{4, 5, 6\}$ ($U = 9$, 1 allocation) or $\{1, 2, 3\}$ ($U = 0$, 1 allocation), giving the minimum attainable exact nonrandomized two-sided p-value:

$$p_{\min} = \frac{1 + 1}{\binom{6}{3}} = \frac{2}{20} = 0.10 > 0.05.$$

Hence exact nonrandomized two-sided Wilcoxon–Mann–Whitney power at $\alpha = 0.05$ with $n_1 = n_2 = 3$ is identically $0$, whereas G*Power 3.1.7 (`power.xlsx` `Protocol 3` cell `G30` $= 0.9995$, printed as `99.9%` in Sharma et al. 2016 p. 17) reports an asymptotic Pitman-ARE normal/t approximation rather than exact discrete permutation power.
