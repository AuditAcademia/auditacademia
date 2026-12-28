# Worked Calculations — Škrtić et al., *Cancer Cell* 2011 (PMID 22094260)

## 1. Primary AML Cohort Counts (Published PDF p. 675 vs Table S1, `mmc1.pdf` p. 2)
- **Within-text sums (Published PDF p. 675):**
  - Newly diagnosed + relapsed/refractory: $18 + 2 = 20$ (matches printed `20 primary AML samples`).
  - Insensitive ($\text{LD}_{50} > 10\ \mu\text{M}$) + sensitive ($\text{LD}_{50} < 5\ \mu\text{M}$): $7 + 13 = 20$ ($13/20 = 65.0\%$ sensitive; matches printed `20 AML patients`).
- **Table S1 row count (`mmc1.pdf` p. 2):**
  - Sensitive ($\text{LD}_{50} < 5\ \mu\text{M}$): $20$ rows ($11\text{ M}, 9\text{ F}$; median age $52.0$ years; cytogenetic risk: $1$ good, $14$ intermediate, $4$ poor, $1$ not done).
  - Resistant ($\text{LD}_{50} > 5\ \mu\text{M}$): $8$ rows ($7\text{ M}, 1\text{ F}$; median age $57.0$ years; cytogenetic risk: $1$ good, $6$ intermediate, $1$ poor).
  - Total: $20 + 8 = 28$ patients ($20/28 = 71.4\%$ sensitive), differing from Published PDF p. 675 / Fig 1D p. 676 by $+8$ patients ($+7$ sensitive, $+1$ resistant) and changing the resistance threshold from $>10\ \mu\text{M}$ to $>5\ \mu\text{M}$.
  - Two-sided Fisher exact tests on Table S1: sex ($11/20$ vs $7/8$ male) $p = 0.1937$; poor cytogenetic risk excluding not done ($4/19$ vs $1/8$) $p = 1.0000$.

## 2. Figure 6F Pearson Correlation $p$-Values (Published PDF p. 682 & Fig 6F p. 683)
Using $t = r \sqrt{\frac{\text{df}}{1 - r^2}}$ with $\text{df} = n - 2$ and two-tailed Student $t$ probability:

- **At $n = 9$ (Published PDF p. 682 and 9 plotted points in Fig 6F p. 683, $\text{df} = 7$):**
  - $5\ \mu\text{M}$ ($r = -0.71$): $t = -0.71 \sqrt{7 / (1 - 0.5041)} = -0.71 \times 3.7571 = -2.6675 \implies p = 0.03211$ (rounding range for $|r| \in [0.705, 0.715]$: $[0.03038, 0.03391]$). Follows $p < 0.05$.
  - $10\ \mu\text{M}$ ($r = -0.69$): $t = -0.69 \sqrt{7 / (1 - 0.4761)} = -0.69 \times 3.6555 = -2.5222 \implies p = 0.03968$ (rounding range $[0.03769, 0.04174]$). Follows $p < 0.05$.
- **At $n = 11$ (Published Fig 6F caption p. 683, $\text{df} = 9$):**
  - $r = -0.71$: $t = -3.0247 \implies p = 0.01437 < 0.05$.
  - $r = -0.69$: $t = -2.8599 \implies p = 0.01878 < 0.05$.

## 3. ArrayExpress `E-MTAB-814` Yeast HIP Fitness-Defect Reanalysis
From `het_damp.rawsummary` ($13{,}890$ barcode probes across $5{,}925$ unique yeast ORFs; median-normalized per array to $1{,}000$):
- Batch-matched $\log_2(\text{control}/\text{drug})$ fitness defects (`10_12_10_tigecycDMSOctrl` for tigecycline; mean of `10_11_24_YPGE_DMSO` and `10_11_24_YPGE_DMSO_2` for chloramphenicol, linezolid, doxorubicin).
- Across $41$ present mitochondrial large ribosomal subunit ORFs (`GO:0005762` core set):
  - `TIG 80.5 uM`: LSU median $+0.184$ vs background $+0.021$; one-sided Mann-Whitney U $p = 4.68 \times 10^{-6}$; $11/41$ in genome-wide top 100 (Fisher exact $p = 3.76 \times 10^{-11}$). All 10 Figure 2C genes rank `#6` to `#82` out of $5{,}925$ (median rank `#23.5`, 99.6th percentile).
  - `CAP 0.99 mM`: LSU median $+0.728$, MWU $p = 2.98 \times 10^{-17}$, $20/41$ in top 100 (Fisher $p = 9.70 \times 10^{-26}$).
  - `LIN 47.1 uM`: LSU median $+0.855$, MWU $p = 9.83 \times 10^{-16}$, $19/41$ in top 100 (Fisher $p = 6.33 \times 10^{-24}$).
  - `DOX 12.5 uM`: 10 Figure 2C genes drop to median rank `#1,304.5` (range `#24` to `#5,874`).

## 4. Pharmacology, Molarity, HPLC LLOQ, and BSA Dose Scaling
- **Tetracycline (Fig 4D):** $\text{MW} = 444.435\ \text{g/mol}$ (free base) $\implies 0.1\ \mu\text{g/mL} = \frac{0.1}{444.435} \times 1000 = 0.2250\ \mu\text{M}$ (printed `0.22 uM`, truncated).
- **Tigecycline ($	ext{MW} = 585.65\ \text{g/mol}$):**
  - In vitro $\text{IC}_{50}$ $3\text{–}8\ \mu\text{M} = 1.76\text{–}4.69\ \mu\text{g/mL}$; primary assay $5\ \mu\text{M} = 2.93\ \mu\text{g/mL}$.
  - Mouse plasma HPLC lower limit of quantification (`mmc1.pdf` p. 25): $6.25\ \mu\text{g/mL} = \frac{6.25}{585.65} \times 1000 = 10.67\ \mu\text{M}$ (above the $3\text{–}8\ \mu\text{M}$ active range).
- **Mouse-to-human BSA conversion (FDA factor $12.3$, 70 kg adult):**
  - $50\ \text{mg/kg daily} \to 4.07\ \text{mg/kg/day} = 285\ \text{mg/day}$.
  - $50\ \text{mg/kg b.i.d.}$ or $100\ \text{mg/kg daily}$ ($100\ \text{mg/kg/day}$) $\to 8.13\ \text{mg/kg/day} = 569\ \text{mg/day}$.
  - $100\ \text{mg/kg b.i.d.}$ ($200\ \text{mg/kg/day}$) $\to 16.26\ \text{mg/kg/day} = 1{,}138\ \text{mg/day}$.
- **Phase 1 AML unbound exposure (Reed et al. 2016, PMID 27734609, MTD 300 mg/day IV):**
  - Reported total $C_{\max} \approx 12\ \mu\text{M}$, steady-state trough $\approx 1\ \mu\text{M}$, plasma protein binding $>87\%$ above $2\ \mu\text{M}$:
  - Unbound $C_{\max} \le 12 \times (1 - 0.87) = 1.56\ \mu\text{M}$; unbound trough $\le 1 \times 0.13 = 0.13\ \mu\text{M}$ (below the $3\text{–}8\ \mu\text{M}$ in vitro $\text{IC}_{50}$).

## 5. Figure S5B Serum ALP Non-Overlapping Control vs Tigecycline Check
- In Figure S5B (`mmc1.pdf` p. 9), all 5 Control mice have ALP $\approx 90\text{–}110\ \text{IU/L}$ while all 5 Tigecycline mice have ALP $\approx 55\text{–}85\ \text{IU/L}$ (zero overlap).
- Exact two-sided Mann-Whitney U probability for complete separation of $n_1 = 5, n_2 = 5$: $p = \frac{2}{\binom{10}{5}} = \frac{2}{252} = 0.00794$.
