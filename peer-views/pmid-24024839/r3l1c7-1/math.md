# Worked Mathematical & Statistical Checks (`reviews/pmid-24024839/r3l1c7-1`)

## 1. Zero-Information Cox Partial Likelihood Within NRAS Exon 3-Mutated Patients (Checks `headline`, `1.6`, `6.17`, `9.39`)

In Supplement Table S1 (PDF pp. 24–37, 641 tested `KRAS` exon 2-wild-type specimens), cross-tabulating `NRAS` exon 3 (column 4 of the 6 expanded assays) against `BRAF` exon 15 V600E (column 6) yields:

| `NRAS` exon 3 \ `BRAF` exon 15 | Wild-type (`WT`) | Mutated (`V600E`) | Failed (`FAIL`) | Row total |
| :--- | :---: | :---: | :---: | :---: |
| Wild-type (`WT`) | 538 | 53 | 19 | 610 |
| Mutated (`Q61H/K/L/R`) | **26** | **0** | **0** | **26** |
| Failed (`FAIL`) | 2 | 0 | 3 | 5 |
| **Column total** | **566** | **53** | **22** | **641** |

Restricting a Cox proportional-hazards model to the $n = 26$ patients with `NRAS` exon 3 mutations sets the `BRAF` indicator $x_i = 0$ for every $i \in \{1, \dots, 26\}$. For any event time $t_{(m)}$ with risk set $\mathcal{R}_m \subseteq \{1, \dots, 26\}$, the log partial likelihood contribution for $\beta_{\text{BRAF}}$ is:

$$\ell_m(\beta) = \beta x_{(m)} - \ln \sum_{j \in \mathcal{R}_m} \exp(\beta x_j) = 0 - \ln(|\mathcal{R}_m| \cdot 1) = -\ln|\mathcal{R}_m|,$$

so $\partial \ell / \partial \beta \equiv 0$ and the observed Fisher information $I(\beta) = -\partial^2 \ell / \partial \beta^2 \equiv 0$ identically for all $\beta \in \mathbb{R}$, regardless of stratification or censoring times. Even if all 3 double-`FAIL` rows (`NRAS` exon 3 = `FAIL` and `BRAF` = `FAIL`) harbored unobserved dual mutations, those 3 records lack observed genotypes and cannot enter a complete-case subgroup comparison.

## 2. Ascertainment Denominators: Composite `RAS or BRAF` vs Joint `(RAS, BRAF)` (Checks `4.7`, `7.3`)

Across $N = 1{,}183$ randomized patients ($593$ panitumumab–FOLFOX4, $590$ FOLFOX4 alone):
- Previously `KRAS` exon 2-mutated (not retested for `BRAF` or other `RAS` exons): $440$ ($221 + 219$).
- Previously `KRAS` exon 2-wild-type: $656$ ($325 + 331$), of whom $641$ ($320 + 321$) appear in Table S1 and $15$ had no expanded testing.
- Within the $641$ Table S1 rows:
  - Patients 290 and 300 failed all 6 assays ($641 - 2 = 639$ with $\ge 1$ result).
  - Patient 377 carries two `KRAS` exon 3 calls (`Q61H, Q61R`), yielding $109$ mutation calls across $108$ newly `RAS`-positive patients ($107$ `BRAF` WT, $1$ `BRAF` FAIL).
  - `RAS` status is known for $512 + 108 = 620$ of $641$ ($21$ unknown due to $\ge 1$ `RAS` exon `FAIL` with all other `RAS` exons `WT`), giving overall `RAS` ascertainment $(440 + 620) / 1183 = 1060 / 1183 = 89.6027\%$ (`90%`), and newly `RAS`-positive fraction:
    $$\frac{108}{620} = 17.4194\%, \quad \frac{108}{641} = 16.8487\%, \quad \frac{108}{656} = 16.4634\%.$$
  - Composite `RAS or BRAF` status is known whenever *either* marker is positive ($440 + 108 + 53 = 601$, matching Table 3 `296 + 305 = 601` and Figure S6 `N = 601`) or *both* are negative ($446$, matching Table 3 `228 + 218 = 446`), totaling $(440 + 607)/1183 = 1047/1183 = 88.5038\%$ (`89%`).
  - Separately known `RAS` *and* `BRAF` requires non-missing `BRAF` as well, excluding the $440$ untested `KRAS` exon 2 positives and the $1$ `BRAF`-failed newly `RAS`-positive patient: $446 + 53 + 107 = 606$ ($606/1183 = 51.2257\%$; $602$ have zero `FAIL`s across all 6 columns).

## 3. Subgroup Subtraction & 73,500 Crude Death-Proportion Allocations (Checks `4.2`, `4.5`, `4.8`)

With arms ordered `[Pmab+FOLFOX4, FOLFOX4 alone]`:
- Pooled `RAS`-mutated equals original `KRAS` exon 2-mutated plus newly `RAS`-mutated at every snapshot:
  - Sample size: $[221, 219] + [51, 57] = [272, 276]$ (whereas Figure S3A prints `205/275 (75)` next to `No. at risk = 272`; both $205/272 = 75.37\%$ and $205/275 = 74.55\%$ round to `75%`).
  - Primary PFS events: $[167, 157] + [38, 35] = [205, 192]$.
  - Primary OS deaths: $[152, 142] + [35, 33] = [187, 175]$.
  - Updated OS deaths: $[193, 195] + [46, 46] = [239, 241]$.
- Subtracting `RAS`-wild-type ($[259, 253]$) and newly `RAS`-mutated ($[51, 57]$) from `KRAS` exon 2-wild-type ($[325, 331]$) leaves $[15, 21]$ unresolved patients with:
  - Primary PFS events: $[199, 215] - [156, 170] - [38, 35] = [5, 10]$.
  - Primary OS deaths: $[165, 190] - [128, 148] - [35, 33] = [2, 9]$.
  - Updated OS deaths: $[256, 279] - [204, 218] - [46, 46] = [6, 15]$.
- Partitioning the $[15, 21]$ unresolved patients into (died by primary OS cut, died between primary and updated cuts, no recorded death by updated cut) gives $[2, 4, 9]$ in the combination arm ($(2+1)(4+1)(9+1) = 150$ sub-choices $(i,j,k)$) and $[9, 6, 6]$ in the control arm ($(9+1)(6+1)(6+1) = 490$ sub-choices $(r,s,z)$), or $150 \times 490 = 73{,}500$ joint integer allocations.
- For the $108$ newly `RAS`-positive patients ($35/51 = 68.63\%$ vs $33/57 = 57.89\%$, gap $+10.73$ pts at primary OS; $46/51 = 90.20\%$ vs $46/57 = 80.70\%$, gap $+9.49$ pts at updated OS), reversing *both* crude death gaps requires:
  $$\frac{35 + i}{51 + i + j + k} < \frac{33 + r}{57 + r + s + z} \quad \text{and} \quad \frac{46 + i + j}{51 + i + j + k} < \frac{46 + r + s}{57 + r + s + z}.$$
  Setting $i=j=s=z=0$ minimizes total added patients $k + r$ subject to $0 \le k \le 9$, $0 \le r \le 9$, and $35(57 + r) < (33 + r)(51 + k) \iff 1995 + 35r < 1683 + 33k + 51r + kr \iff 33k + 16r + kr > 312$. At $k + r = 9$, the maximum of $33k + 16(9-k) + k(9-k) = 144 + 26k - k^2$ on $k \in \{0,\dots,9\}$ occurs at $k=9, r=0$, yielding $144 + 234 - 81 = 297 \le 312$ (no solution). At $k=9, r=1$ ($k + r = 10$), $33(9) + 16(1) + 9(1) = 322 > 312$, giving $35/60 = 58.33\% < 34/58 = 58.62\%$ (primary) and $46/60 = 76.67\% < 47/58 = 81.03\%$ (updated). Thus $10$ is the exact minimum.

## 4. Schoenfeld Event Target & Log-HR Wald Approximations (Checks `4.1`, `6.2`, `6.3`, `6.5`, `7.15`, `10.8`)

- Balanced Schoenfeld event formula at two-sided $\alpha = 0.05$, $1 - \beta = 0.90$, and $\text{HR} = 0.714$ (Protocol PDF p. 348 / internal p. 71):
  $$D = \frac{4(z_{0.975} + z_{0.90})^2}{(\ln 0.714)^2} = \frac{4(1.959964 + 1.281552)^2}{(-0.336872)^2} = 370.3613 \text{ events (vs 380 planned)}.$$
- For a printed $\text{HR}$ with 95% limits $[L, U]$, $\text{SE}(\ln \text{HR}) \approx \frac{\ln(U/L)}{2 z_{0.975}}$:
  - Pooled `RAS`-mutated updated OS (`1.21 [1.01–1.45]`): $\text{SE} = \frac{\ln(1.45/1.01)}{3.919928} = 0.092250$, $z = \frac{\ln 1.21}{0.092250} = 2.0663$, $P_{\text{within}} = 0.0388$ (printed `0.04` in Table 2 and `0.040` in Fig. S3C).
  - Interaction vs `RAS`-wild-type updated OS (`0.77 [0.64–0.94]`, $\text{SE} = 0.098047$):
    $$\text{SE}_{\text{diff}} = \sqrt{0.092250^2 + 0.098047^2} = 0.134637, \quad z = \frac{\ln(1.21 / 0.77)}{0.134637} = 3.3571, \quad P_{\text{int}} = 0.000788 \text{ (printed } 0.001\text{)}.$$
    Udar et al. (2018, p. 2009) mispaired `HR = 1.21` with the adjacent interaction column `P = 0.001`.

## 5. Exact Clopper–Pearson Response Reconciliation & Safety Overlaps (Checks `5.10`, `7.1`, `7.2`, `7.11`)

- ClinicalTrials.gov (`NCT00364013`, Outcome 3) central ORR counts reproduce to 2 decimal places under exact Clopper–Pearson 95% intervals: `175/317 = 55.21% (49.55–60.77)`, `154/323 = 47.68% (42.12–53.28)`, `85/215 = 39.53% (32.95–46.41)`, `85/211 = 40.28% (33.61–47.24)`.
- Matching EMA pp. 12–13 rounded ORRs and 95% CIs (`40% [26, 55]` for $n \le 51$ and `54% [40, 67]` for $n \le 57$) yields `(19/48, 20/50)` and `(29/54, 30/56)` under both half-up and half-even rounding; nesting with `RAS`-WT (`149/254` and `114/246` or `114/247`) and pooled `RAS`-MT (`40% [34, 46]` and `43% [37, 49]`) narrows the control arm uniquely to `30/56` (`53.57%`).
- Table 4 `RAS`-mutated serious adverse events: $121/268$ (`45.15%`) vs $84/275$ (`30.55%`), Fisher exact two-sided $P = 0.0005437$ ($16 \times P = 0.00870$); difference-in-differences vs `RAS`-WT ($110/256 - 92/250 = +6.17$ pts) is $+8.44$ pts ($\text{SE} = 5.99$ pts, $P = 0.1588$).
- Discontinuation overlap ($N_{\text{nonserious}} + N_{\text{serious}} - N_{\text{any}}$): `48 + 24 - 65 = 7` and `28 + 15 - 40 = 3` (`RAS`-WT arms; sum `10`), and `50 + 17 - 60 = 7` and `24 + 14 - 37 = 1` (`RAS`-MT arms; sum `8`).
