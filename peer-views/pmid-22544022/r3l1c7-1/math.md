# Worked Mathematical Derivations (`reviews/pmid-22544022/r3l1c7-1`)

## 1. Equation 9 Double-Counting Proof & 1-Based R Indexing Origin (`headline`, `1.7`, `5.9`, `6.8`, `6.14`, `6.17`, `9.26`, `10.8`)

Let $X \sim \operatorname{Binom}(n, u)$ have point mass $B(n, u, m) = \binom{n}{m} u^m (1-u)^{n-m}$ and upper tail $T(n, u, m) = \mathbb{P}_u(X \ge m)$ ($T(n, u, 0) = 1$). Under a uniform per-base sequencing error rate $\varepsilon = 10^{-3}$, one specific alternate nucleotide arises by error with probability $q = \varepsilon / 3 = \frac{1}{3000}$. For false-positive limit $A = 5 \times 10^{-7}$, Carter et al. (2012, Online Methods p. 13 / NIHMS p. 20) define:

$$k = \arg\min_m \bigl[ P(m) \le A \bigr], \qquad P(m) = T(n, q, m), \qquad d = \frac{A - P(k)}{P(k-1) - P(k)} = \frac{A - T(n, q, k)}{B(n, q, k-1)} \in [0, 1)$$

A size-$A$ Neyman–Pearson randomized binomial test rejects with probability $1$ when $X \ge k$ and with probability $d$ when $X = k - 1$, yielding exact Type I error $T(n, q, k) + d\, B(n, q, k-1) = A$ and power:

$$\operatorname{Pow}_{\text{corrected}}(n, f) = 1 - \sum_{i=0}^{k-1} B(n, f, i) + d\, B(n, f, k - 1) = T(n, f, k) + d\, B(n, f, k - 1) \in [0, 1]$$

Both the typeset journal article (PDF p. 13, Eq. 9) and the NIHMS368579 manuscript (p. 20, Eq. 9) instead print $+ d\, B(n, f, k)$:

$$\operatorname{Pow}_{\text{printed}}(n, f) = T(n, f, k) + d\, B(n, f, k)$$

which counts $X = k$ with weight $1 + d > 1$. In `getzlab/ABSOLUTE` `v1.5/Power_calc.R` lines 37–48 (`orig_PowerCalc`), 1-based R vectors store $X = 0$ at index `1`, so `ks <- min(which(pv <= fdr))` equals $k + 1$ and `p1[ks - 1]` evaluates $B(n, f, k - 1)$ (`pow <- 1 - sum(p1[c(1:(ks - 1))]) + cval * p1[ks - 1]`), showing how `p1[ks - 1]` in 1-based R was transcribed into 0-based notation as $\operatorname{Binom}(k \mid n, f)$ instead of $\operatorname{Binom}(k - 1 \mid n, f)$.

### Headline Four-Read Worked Calculation (`MFH664`, Supplementary File 1 line 1630: $n = 4$, $f = 0.89$)

With $q = \frac{1}{3000}$ and $A = 5 \times 10^{-7}$ at $n = 4$:
- $P(0) = 1$, $P(1) = 1 - (2999/3000)^4 = 1.3325928 \times 10^{-3}$, $P(2) = 6 q^2 (1-q)^2 + 4 q^3 (1-q) + q^4 = 6.6637043 \times 10^{-7} > 5 \times 10^{-7}$
- $P(3) = 4 q^3 (1-q) + q^4 = 1.4811112 \times 10^{-10} \le 5 \times 10^{-7} \implies k = 3$
- $d = \frac{5 \times 10^{-7} - P(3)}{P(2) - P(3)} = 0.750277935259\dots$

At $f = 0.89$:
- $B(4, 0.89, 4) = 0.89^4 = 0.62742241$
- $B(4, 0.89, 3) = 4 (0.89)^3 (0.11) = 0.31018636$
- $B(4, 0.89, 2) = 6 (0.89)^2 (0.11)^2 = 0.05750646$
- Hard threshold ($X \ge 3$): $0.62742241 + 0.31018636 = 0.93760877$
- **Printed Eq. 9**: $0.93760877 + 0.750277935259 \times 0.31018636 = \mathbf{1.17033475}$ ($117.03\% > 100\%$)
- **Corrected interpolation**: $0.93760877 + 0.750277935259 \times 0.05750646 = \mathbf{0.98075460}$ ($98.08\%$)

Across all $2{,}420$ numerical rows in Supplementary File 1, $7$ rows exceed $100\%$ under printed Eq. 9 (`LouNH91` $117.2223\%$, `Meso 1028/507` $117.2231\%$, `MFH664` $117.0335\%$, `SM-11SM` $116.6940\%$, `PO-103T` $102.0561\%$, `TH7 redissection_02` $102.0561\%$, `TCGA-02-0271-01A-01D-0275-01` $101.5168\%$) and remain strictly above $100\%$ over their entire four-field joint rounding intervals.

At the $1$-in-$8$ worked example ($\alpha = 0.5, q_t = 6 \implies f = 1/8 = 0.125$), $n = 33$ gives $k = 3$, $d = 0.48779209$, hard power $79.8868\%$, corrected interpolated power $79.9546\%$ (first reaching $80\%$ at $n = 34$: $81.5852\%$), whereas under $(q = 10^{-3}, A = 10^{-7})$ $n = 33$ gives $60.7048\%$ (first reaching $80\%$ at $n = 48$: $80.3257\%$).

---

## 2. Four-Field Joint Rounding Bounds & Incompatible `FPR` Witnesses (`1.5`, `5.8`, `6.7`, `7.9`, `8.9`)

With purity $\alpha$, ploidy $\tau$, mean-locus allelic index $\delta = \frac{\alpha}{2(1-\alpha) + \alpha \tau} = \frac{1}{g + \tau}$ where $g = \frac{2}{\alpha} - 2$, and cancer DNA fraction $r = \tau \delta = 1 - g \delta$, all four displayed columns $(\hat{\alpha}, \hat{\tau}, \hat{\delta}, \hat{r})$ are rounded to hundredths ($\pm 0.005$). Requiring overlap of $[\hat{r}-0.005, \hat{r}+0.005]$, $[\tau_L \delta, \tau_H \delta]$, and $[1 - g_H \delta, 1 - g_L \delta]$ yields exact bounds $[\delta_L, \delta_H]$:

$$\delta_L = \max\!\left(\hat{\delta} - 0.005,\; \frac{\hat{r} - 0.005}{\hat{\tau} + 0.005},\; \frac{1 - \min(\hat{r}+0.005, 1)}{g_H},\; \frac{1}{g_H + \hat{\tau} + 0.005}\right)$$

$$\delta_H = \min\!\left(\hat{\delta} + 0.005,\; \frac{\hat{r} + 0.005}{\hat{\tau} - 0.005},\; \frac{1 - \hat{r} + 0.005}{g_L}\;\text{[if } g_L > 0\text{]},\; \frac{1}{g_L + \hat{\tau} - 0.005}\right)$$

Under Neyman–Pearson optimality (for $f > q$, likelihood ratio $(f/q)^m ((1-f)/(1-q))^{n-m}$ increases strictly in $m$), achieving exact $80\%$ power at $(n, f)$ requires minimum Type I error $A^*(n, f; q) = T(n, q, k_{0.8}) + d_{0.8}\, B(n, q, k_{0.8}-1)$ where $T(n, f, k_{0.8}) + d_{0.8}\, B(n, f, k_{0.8}-1) = 0.8$. Thus any common false-positive limit $A$ explaining listed first-crossing depth $n_i$ must satisfy $A \ge A^*(n_i, \delta_{H,i}; q)$ and $A < A^*(n_i - 1, \delta_{L,i}; q)$:

- At $q = 10^{-3}/3$: `MRC618` (line 2085, $n = 11$) requires $A \ge 3.686735 \times 10^{-9}$, whereas `98-45T` (line 1119, $n = 121$) requires $A < 4.773296 \times 10^{-10}$ — disjoint by a factor of $7.72$.
- At $q = 10^{-3}$: $\max_i A^*(n_i, \delta_{H,i}; 10^{-3}) = 9.923098 \times 10^{-8} < 10^{-7} < 1.007527 \times 10^{-7} = \min_i A^*(n_i - 1, \delta_{L,i}; 10^{-3})$, so $(q = 10^{-3}, A = 10^{-7})$ fits **all $2{,}420 / 2{,}420$** depths (with all $\sum_{i=1}^{2420} (n_i - 1) = 48{,}996$ smaller positive depths strictly $< 80\%$).

---

## 3. Scale Transformation Invariance for `MFH4` (`9.39`) & Contingency / Regression Checks (`6.3`, `6.13`)

For scale factor $s > 0$, transforming $(\alpha, \tau, q_1, q_2, m) \mapsto (\alpha', s\tau, s q_1, s q_2, s m)$ with:

$$\alpha' = \frac{\alpha}{s + (1 - s)\alpha}$$

scales $D = 2(1-\alpha) + \alpha \tau$ and $L = 2(1-\alpha) + \alpha(q_1 + q_2)$ by the identical factor $\frac{s}{s + (1-s)\alpha}$:

$$D' = 2(1-\alpha') + \alpha'(s\tau) = \frac{2s(1-\alpha) + s\alpha\tau}{s + (1-s)\alpha} = \frac{s}{s + (1-s)\alpha} D$$

leaving cancer DNA fraction $\alpha\tau / D$, total copy ratio $L/D$, homologous copy ratios $2(1-\alpha+\alpha q_j)/D$, allelic balance $(1-\alpha+\alpha q_1)/L$, and scaled-multiplicity variant allele fraction $\alpha m / L$ identically invariant, while shifting the allelic fraction of a *new* multiplicity-$1$ mutation from $\delta = \alpha / D$ to $\delta' = \delta / [s + (1-s)\alpha]$ (at $s = 1/2$ for `MFH4`, $\alpha = 0.52 \implies \alpha' = \frac{0.52}{0.5 + 0.26} = \frac{13}{19} \approx 0.684211$, $\tau' = 1.175$, doubling new single-copy $\delta$ from $0.23831$ to $0.47663$ and reducing required depth from $22 \to 8$ at $(10^{-3}, 10^{-7})$ or $17 \to 8$ at $(10^{-3}/3, 5\times 10^{-7})$).

- **Ovarian `NF1` two-sided Fisher exact test (`6.3`)**: If $13$ non-doubled and $2$ doubled events occur in distinct tumors across all $214$ ovarian pairs ($93$ non-doubled, $121$ doubled), $\begin{pmatrix} 13 & 80 \\ 2 & 119 \end{pmatrix}$ gives $p = 0.00062414$; holding $13/93$ fixed and varying the eligible doubled denominator $n_2$ yields $\operatorname{round}(p, 3) = 0.002$ for $n_2 \in [97, 109]$ ($p \in [0.001926, 0.002485]$).
- **Ovarian `Fig. S7f` OLS slope test (`6.13`)**: From $t = \sqrt{(N - 2) R^2 / (1 - R^2)}$, $N = 214$ and $R^2 \in [0.235, 0.245)$ give two-sided $p \in (1.2589 \times 10^{-14},\, 5.1816 \times 10^{-14}]$, whereas $P = 2.7 \times 10^{-13}$ ($[2.65, 2.75) \times 10^{-13}$) matches $R^2 \in [0.235, 0.245)$ for effective sample sizes $N \in [193, 202]$.

---

## 4. Downstream `PureCN` Two-Bug Decomposition & `10^{-10}` Buffer Edge Case (`1.7`, `10.8`, `bug_check`)

In `PureCN` `2.20.0` (`R/powerDetectSomatic.R` lines 85–114), `.pk(m)` evaluates the **point mass** $B(n, q, m)$ instead of the upper tail $T(n, q, m)$ (`k_pt = min{m : pk(m) < A}`), and lines 93–94 copy Eq. 9's `.d(k) * dbinom(k, size = coverage, prob = f)`.

Across the $2{,}639$ documentation grid points (`S7b`: $7 \times 31 = 217$; `S7c`: $7 \times 346 = 2{,}422$), evaluating in 60-digit `Decimal` shows that **120** inputs strictly exceed $1$ in exact mathematics (and in R's IEEE-754 double output `results/sandbox.csv`), while **119** exceed $1 + 10^{-10}$ (the buffer used in `source_math.py` line 109 and `verify.py` lines 49–55). The single case inside $(1,\, 1 + 10^{-10}]$ is `S7c` at $n = 268$, $\text{purity} = 1$, $\text{ploidy} = 2$, $\text{cell.fraction} = 0.2$ ($f = 0.1$, $k_{\text{pt}} = 5$, $d_{\text{pt}} = 0.72891865$):

$$\sum_{i=0}^{4} B(268, 0.1, i) = 5.21306608 \times 10^{-11}, \qquad d_{\text{pt}}\, B(268, 0.1, 5) = 6.84958145 \times 10^{-11}$$

$$\operatorname{Pow}_{\text{PureCN}}(268, 0.1) = 1 - 5.21306608 \times 10^{-11} + 6.84958145 \times 10^{-11} = 1 + 1.63651537 \times 10^{-11} > 1$$

Replacing `dbinom(k, ...)` with `dbinom(k - 1, ...)` removes all $120$ exceedances ($0$ above $1$) and moves $7$ documentation points below the $80\%$ cutoff (including unit test `n = 330, f = 0.02`: $80.0504\% \to 79.7711\%$ with both fixes), while at `n = 442, f = 0.01` the point-mass helper chooses $k_{\text{pt}} = 5$ even though $T(442, 1/3000, 5) = 5.009920 \times 10^{-7} > 5 \times 10^{-7}$ requires $k = 6$.
