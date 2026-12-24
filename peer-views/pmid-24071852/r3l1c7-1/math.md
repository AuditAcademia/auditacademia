# Worked Mathematical Derivations and Bug-Audit Proofs

Reviewed report: `reviews/pmid-24071852/r3l1c7-1` (`report_sha256`: `b99434a3abbfdfea532daffdf70d5af66048af3acd4522ad9b3dcf63f208b979`)  
Paper: Zack et al. (2013), *Nature Genetics* 45:1134–1140 (`PMID: 24071852`, `doi:10.1038/ng.2760`)

---

## 1. Headline Whole-Genome Doubling (WGD) Rate (`headline`, `1.5`, `4.8`, `7.3`)

From Supplementary Table 1 (`MOESM70_ESM.xls`, sheet `2013-03-19`, rows 5–16) and vector extraction of Figure 1a (`ng.2760.pdf` p. 1135, PDF p. 2):

- Specimens considered across 11 TCGA lineages (`B5:B15`): $4{,}957$
- Specimens passing QC (`C5:C15`): $4{,}934$ ($4{,}957 - 4{,}934 = 23$ exclusions)
- Specimens with ABSOLUTE purity/ploidy calls across 10 called lineages (`H5:H15`, with `AML*` uncalled): $n_{\text{called}} = 3{,}847$, leaving $4{,}934 - 3{,}847 = 1{,}087$ QC-passing tumors without a call
- Figure 1a ploidy scatter markers across the 10 called lineages:
  $$n_0 = 2{,}311 \text{ (near-diploid)}, \qquad n_1 = 1{,}332 \text{ (1 WGD)}, \qquad n_{2+} = 204 \text{ (2+ WGD)},$$
  with $2{,}311 + 1{,}332 + 204 = 3{,}847$ and $n_{\text{WGD}} = n_1 + n_{2+} = 1{,}332 + 204 = 1{,}536$ (matching `J16 = 1536`).

Resulting frequencies:
$$\frac{n_{\text{WGD}}}{n_{\text{called}}} = \frac{1{,}536}{3{,}847} \approx 0.39927216 \quad (39.93\%, \text{ matching cell } \texttt{K16}),$$
$$\frac{n_{\text{WGD}}}{n_{\text{QC}}} = \frac{1{,}536}{4{,}934} \approx 0.31130928 \quad (31.13\%), \qquad \frac{n_{\text{WGD}} + 1{,}087}{n_{\text{QC}}} = \frac{2{,}623}{4{,}934} \approx 0.53161735 \quad (53.16\%).$$

Excluding all $204$ `2+ WGD` tumors from both numerator and denominator yields a different population and definition:
$$\frac{n_1}{n_0 + n_1} = \frac{1{,}332}{3{,}643} \approx 0.36563272 \quad (36.56\%, \text{ which rounds to } 37\%).$$

---

## 2. In Silico Admixture Removal (ISAR) Mixture Algebra (`1.4`, `6.7`, `10.8`)

In Online Methods p. 9 (*"Impurity-corrected GISTIC"*), let $\alpha \in (0, 1]$ denote tumor purity, $\tau > 0$ mean cancer-cell ploidy, and $q(x) \ge 0$ cancer-cell copy number at locus $x$ mixed with diploid ($2$-copy) normal cells:
$$D = \alpha \tau + 2(1 - \alpha), \qquad R(x) = \frac{\alpha q(x) + 2(1 - \alpha)}{D}.$$

Solving for $q(x)$ matches the third printed equation:
$$q(x) = \frac{D \cdot R(x) - 2(1 - \alpha)}{\alpha} = \frac{D \cdot R(x)}{\alpha} - \frac{2(1 - \alpha)}{\alpha}.$$

Dividing both terms by $\tau$ yields the true cancer-cell relative copy ratio $R'_{\text{true}}(x) = q(x)/\tau$:
$$R'_{\text{true}}(x) = \frac{q(x)}{\tau} = \frac{D \cdot R(x)}{\alpha \tau} - \frac{2(1 - \alpha)}{\alpha \tau} = \frac{D \cdot R(x) - 2(1 - \alpha)}{\alpha \tau}.$$

By contrast, the fourth printed equation on p. 9 drops the factor $D/\tau$ from the first term:
$$R'_{\text{printed}}(x) = \frac{R(x)}{\alpha} - \frac{2(1 - \alpha)}{\alpha \tau}.$$

Subtracting $R'_{\text{true}}(x)$ from $R'_{\text{printed}}(x)$ gives the exact signed discrepancy:
$$R'_{\text{printed}}(x) - R'_{\text{true}}(x) = R(x)\left(\frac{1}{\alpha} - \frac{D}{\alpha \tau}\right) = R(x)\frac{\tau - [\alpha \tau + 2(1 - \alpha)]}{\alpha \tau} = \frac{R(x)(1 - \alpha)(\tau - 2)}{\alpha \tau}.$$

Exact rational substitutions:
1. **Tetraploid single-copy relative loss** ($\alpha = \tfrac{1}{2}, \tau = 4, q = 3$):
   $$D = \frac{1}{2}(4) + 2\left(\frac{1}{2}\right) = 3, \quad R = \frac{\frac{3}{2} + 1}{3} = \frac{5}{6}, \quad R'_{\text{true}} = \frac{3}{4} = 0.75, \quad R'_{\text{printed}} = \frac{5/6}{1/2} - \frac{1}{2} = \frac{5}{3} - \frac{1}{2} = \frac{7}{6} \approx 1.1667.$$
2. **Tetraploid neutral locus** ($\alpha = \tfrac{1}{2}, \tau = 4, q = 4$):
   $$D = 3, \quad R = 1, \quad R'_{\text{true}} = 1, \quad R'_{\text{printed}} = 2 - \frac{1}{2} = \frac{3}{2} = 1.5.$$
3. **Hypodiploid relative gain** ($\alpha = \tfrac{1}{2}, \tau = \tfrac{3}{2}, q = 2$):
   $$D = \frac{3}{4} + 1 = \frac{7}{4}, \quad R = \frac{1 + 1}{7/4} = \frac{8}{7}, \quad R'_{\text{true}} = \frac{4}{3} \approx 1.3333, \quad R'_{\text{printed}} = \frac{16}{7} - \frac{4}{3} = \frac{20}{21} \approx 0.9524.$$

### Exact Hall-Matching Lower Bound on Unpaired Marginals (`6.7` & `math/check_margins.py`)

At reference input $R = 1$ and threshold $h > 1$, $R'_{\text{printed}}(1) = 1 + \frac{(1 - \alpha)(\tau - 2)}{\alpha \tau} > h$ holds if and only if $\tau > 2$ and
$$\alpha < c(\tau, h) \equiv \frac{\tau - 2}{h \tau - 2}.$$

Given sorted purities $\alpha_{(1)} \le \dots \le \alpha_{(n)}$ and descending ploidies $\tau_{[1]} \ge \dots \ge \tau_{[n]}$ within a lineage of size $n$, let $L_k = |\{i : \alpha_{(i)} < c(\tau_{[k]}, h)\}|$ for $\tau_{[k]} > 2$. Because $c(\tau, h)$ increases monotonically with $\tau$ for $h > 1$, each of the top $k$ ploidies exceeds $h$ whenever paired with any of those $L_k$ purities. By pigeonhole / Hall's Marriage Theorem, any bijection forces at least
$$b = \max\left(0, \max_{k : \tau_{[k]} > 2} (k + L_k - n)\right)$$
pairs above $h$, and pairing $\tau_{[b+1 \dots n]}$ in descending order with $\alpha_{(n \dots b+1)}$ achieves $b$ exactly because for every $r \in \{1, \dots, n - b\}$, rank $k = b + r$ satisfies $L_{b+r} \le n - r$, so at least $r$ purities are $\ge c(\tau_{[b+r]}, h)$.

---

## 3. Controlled Permutation Simulated-Annealing Acceptance Rule (`6.8`)

Online Methods p. 9 (*"Correlation analysis"*) prints acceptance probability $p = 1 - E_{\text{total}}$ with
$$E_{\text{total}} = T_{\text{amp}} \sum_j \frac{A_j^{t+1} - A_j^0}{A_j^0 + 1} + T_{\text{del}} \sum_j \frac{D_j^{t+1} - D_j^0}{D_j^0 + 1}.$$

With $D_j^{t+1} = D_j^0$ and $T_{\text{amp}} = 1$:
- For baseline $A^0 = (1, 9)$ and proposed $A^{t+1} = (0, 10)$:
  $$E_{\text{total}} = \frac{0 - 1}{1 + 1} + \frac{10 - 9}{9 + 1} = -\frac{1}{2} + \frac{1}{10} = -\frac{2}{5} = -0.4 \implies p = 1 - \left(-\frac{2}{5}\right) = \frac{7}{5} = 1.4 > 1.$$
- For baseline $A^0 = (1, 9)$ and proposed $A^{t+1} = (4, 6)$:
  $$E_{\text{total}} = \frac{4 - 1}{2} + \frac{6 - 9}{10} = \frac{3}{2} - \frac{3}{10} = \frac{6}{5} = 1.2 \implies p = 1 - \frac{6}{5} = -\frac{1}{5} = -0.2 < 0.$$
- For equal baselines $A_1^0 = A_2^0 = a$, conservation $A_1^{t+1} + A_2^{t+1} = 2a$ makes $\frac{A_1^{t+1} - a}{a + 1} + \frac{A_2^{t+1} - a}{a + 1} = 0$ identically ($p = 1$ for any marker transfer).

---

## 4. Benjamini–Hochberg Family-Size Bounds Under 6-Decimal Rounding (`6.4` & `tables/audit_tables.py`)

Let displayed 6-decimal values $(p_i, q_i)$ ($i = 1, \dots, n$) be sorted by $(p_i, q_i)$, where $q_1 \le q_2 \le \dots \le q_n$ holds empirically on all four S4 sheets, and let $\varepsilon = 5 \times 10^{-7}$.

1. **Lower bound (valid even with omitted earlier tests and tied $p$ blocks)**:  
   For any $j \in \{1, \dots, n\}$, consider the first $j$ listed tests $S_j = \{1, \dots, j\}$. Every $s \in S_j$ satisfies $p_s^{\text{true}} \le p_s + \varepsilon \le p_j + \varepsilon$. Let $s^* \in S_j$ attain the largest true rank $r^* = \max_{s \in S_j} \text{rank}(s)$ in the full family of $m$ tests. By pigeonhole, $r^* \ge j$. Can $q_{s^*} < q_j$? No: if $q_{s^*} < q_j$, then because 6-decimal rounding is monotone non-decreasing, we must have $q_{s^*}^{\text{true}} < q_j^{\text{true}}$, which by BH monotonicity implies $\text{rank}(s^*) < \text{rank}(j)$, contradicting the choice of $s^*$ as maximizing $\text{rank}(s)$ over $S_j \ni j$. Thus $q_{s^*} = q_j$, giving $q_{s^*}^{\text{true}} \ge q_j - \varepsilon$. Since $q_{(r^*)}^{\text{true}} \le m \cdot p_{(r^*)}^{\text{true}} / r^*$,
   $$m \ge \frac{r^* \cdot q_{s^*}^{\text{true}}}{p_{s^*}^{\text{true}}} \ge \frac{j (q_j - \varepsilon)}{p_j + \varepsilon}.$$
   At `Anti_correlations_all_SCNAs` sorted index $j = 369$ (Excel row `370`, `A370 = 0.015312`, `D370 = 0.251142`):
   $$m \ge \frac{369 \times 0.2511415}{0.0153125} = 6{,}051.9976163\dots \implies m \ge 6{,}052.$$

2. **Upper bound (assuming complete leading ranks $1, \dots, n$)**:  
   Whenever $q_{j+1} > q_j + 2\varepsilon$, we have $q_{j+1}^{\text{true}} > q_j^{\text{true}}$, so the BH reverse cumulative minimum strictly jumps after rank $j$, forcing $q_j^{\text{true}} = m \cdot p_j^{\text{true}} / j$ and hence
   $$m = \frac{j \cdot q_j^{\text{true}}}{p_j^{\text{true}}} \le \frac{j (q_j + \varepsilon)}{p_j - \varepsilon}.$$
   At sorted index $j = 324$ (Excel row `325`), $m \le 6{,}052.0009846\dots$, uniquely pinning $m = 6{,}052$ (versus $\binom{112}{2} - \sum_c \binom{n_c}{2} = 5{,}906$ interchromosomal small-peak pairs). For `Anti_correlations_high_level`, $1{,}093.999508 \le m \le 1{,}094.010317$, uniquely pinning $m = 1{,}094$.
