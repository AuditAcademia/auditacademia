# Worked Math and Sensitivity Calculations

Primary sources verified by SHA-256:
- Published typeset PDF (`article.pdf`, PMC12221974.1.pdf): `a0eb78c4823c9357a60af8719f7a2616f7fb3b0ffabe51300dff3ab385344caf`
- Supplementary Tables 1–57 (`s3.xlsx`, MOESM3_ESM.xlsx): `b56bb4a30669ae5f9bb5408d05de06d2a8035263de0de974d3a11dca4dd53bfa`
- Pinned analysis repository (`Mutographs_CRC`): commit `2d9ba2253652de8c117ed12fad0c63b2c46362a3`

## 1. Prevalence Ratios vs. Adjusted Odds Ratios (Checks 1.5, 6.12, 6.17, 7.1)

From Fig. 3c (p. 235), Tables 11–12, and Table 19 (late-onset 50+ vs. early-onset <50, denominators $n_{<50} = 27 + 70 = 97$ and $n_{50+} = 136 + 279 + 290 = 705$):

- **ID18**: $a = 13 + 27 = 40$ of $97$ ($41.24\%$), $b = 28 + 46 + 39 = 113$ of $705$ ($16.03\%$).
  - Raw prevalence ratio: $(40/97)/(113/705) = 2.5728$; Katz log-scale 95% CI:
    $$\exp\!\left(\ln 2.5728 \pm 1.96\sqrt{\tfrac{1}{40}-\tfrac{1}{97}+\tfrac{1}{113}-\tfrac{1}{705}}\right) = [1.922, 3.444]$$
  - Crude odds ratio (<50 vs. 50+): $(40 \times 592)/(57 \times 113) = 3.6764$.
  - Table 19 adjusted OR (50+ vs. <50): $0.252117 \implies$ inverted adjusted OR $= 1/0.252117 = 3.9664$ (matches the paper's "4 times").
- **SBS88**: $a = 9 + 16 = 25$ of $97$ ($25.77\%$), $b = 27 + 28 + 29 = 84$ of $705$ ($11.91\%$).
  - Raw PR: $(25/97)/(84/705) = 2.1631$ (95% CI $[1.460, 3.204]$); crude OR $= 2.5670$; inverted Table 19 adjusted OR $= 1/0.399849 = 2.5009$ (matches "2.5 times").
- **SBS89**: counts by age band `[1, 2, 2, 2, 2]`, so $a = 3/97$ ($3.09\%$) vs. $b = 6/705$ ($0.85\%$), absolute gap $= 2.24$ percentage points.
  - Raw PR $= (3/97)/(6/705) = 3.6340$; crude OR $= (3 \times 699)/(94 \times 6) = 3.7181$; inverted Table 19 adjusted OR $= 1/0.259259 = 3.8571$; two-sided Fisher $P = 0.08376$.
  - Even `<40` vs. `70+` gives $(1/27)/(2/290) = 5.3704$. None matches the printed `5.8` (which requires e.g. $4/97$ vs. $5/705 \implies 5.8144$).
  - Table 20 nominal $p_{\text{trend}} = 0.04719 \implies q_{\text{within-SBS}} = 0.09962$, $q_{\text{pooled-57}} = 0.13782$.

## 2. Combined Colibactin Age Cutoffs (Checks K5, 1.7, 7.3, 8.15)

From independent vector-tick calibration of Fig. 3d ($n = 802$, max integer rounding residual $0.00084$ yr) reconciled with Fig. 3e ($n = 802$) and Tables 11–12 ($93$ both, $16$ SBS88-only, $60$ ID18-only, $169$ union, Fisher $P = 7.35 \times 10^{-63}$):

- Inclusive `<40` vs. `70+` (`0_Create_df.R` line 62: `age_diag > 69`):
  - $14/27$ ($51.85\%$) vs. $45/290$ ($15.52\%$), absolute gap $= 36.33$ pp, $\text{PR} = 3.3416$ (95% CI $[2.127, 5.251]$, Fisher $P = 4.20 \times 10^{-5}$).
- Strict `<40` vs. `>70` (excluding the $29$ patients aged exactly 70, of whom $2$ are positive):
  - $14/27$ ($51.85\%$) vs. $43/261$ ($16.48\%$), $\text{PR} = 3.1473$ (95% CI $[1.997, 4.959]$, Fisher $P = 8.46 \times 10^{-5}$).
- Inclusive `<50` vs. `50+`: $43/97$ vs. $126/705$, $\text{PR} = 2.4804$; strict `>50` (excluding $13$ patients aged 50, $4$ positive): $43/97$ vs. $122/692$, $\text{PR} = 2.5144$.

## 3. Common-Signature Dichotomization, Hotspot Filter, and ID2 Fold Change (Checks 5.9, 6.8, 7.9, 9.26, 9.39)

- **ID14 (Table 12)**: $704/802$ ($87.78\% > 70\%$) have nonzero activity; median $= 114.0$; $396$ are strictly above $114$ ($6$ ties at $114$). Fig. 3c bars (`3c-e_Signature_Trends_age_group.R` line 44) plot `> 0` ($704$ positives), while the logistic trend test (lines 78, 99, 305) models `> median` ($396$ positives).
- **ID2 (Tables 12 & 38)**: All $802/802$ MSS tumors are positive; $401$ exceed median $346.5$ (yielding finite Table 19 OR $= 1.7178$, $p = 0.0251$, $q = 0.0439$). Across MSI ($n=153$) vs. MSS ($n=802$):
  - Median ratio (Supplementary Note p. 6): $94{,}829 / 346.5 = 273.6768$ (printed `273.7`; two-sided Mann–Whitney $P = 9.87 \times 10^{-86}$).
  - Mean ratio (`Stats_enrichment_clock-like_MSI.R` lines 24–25): $96{,}251.013 / 416.697 = 230.9856$.
- **Hotspot >10 boundary**: Seven scripts filter `colSums(d_rec[,-1]) > 10`, excluding exact 10-carrier sites despite text stating "at least 10 cases." In Table 54 ($m = 14$, BRAF c.1799T>A rank 1, $p = 0.0029905$), $q = 14 \times 0.0029905 = 0.04187$; adding 3 tests at $P = 1$ gives $q = 17 \times 0.0029905 = 0.05084$, while adding 1 test at $P = 0.001$ moves BRAF to rank 2, giving $q = \frac{15}{2} \times 0.0029905 = 0.02243$.

## 4. Concurrent `pks+` Bacterial Detection & Stationary-Exposure Accelerated-Latency Competing Hypothesis (Checks 1.8, 4.8, 5.5, 8.17, 8.19)

From independent vector readout of Fig. 4c ($n = 800$, omitting 2 Genomic− MSS cases aged 71 and 85):
- `Genomic− / pks−`: $549$ (mean $65.60$ yr, median $66.0$, bands `[12, 34, 100, 198, 205]`)
- `Genomic− / pks+`: $82$ (mean $67.70$ yr, median $68.5$, bands `[1, 7, 5, 31, 38]`)
- `Genomic+ / pks−`: $148$ (mean $59.47$ yr, median $61.0$, bands `[14, 27, 26, 41, 40]`)
- `Genomic+ / pks+`: $21$ (mean $62.10$ yr, median $64.0$, bands `[0, 2, 5, 9, 5]`)

Key cross-tabulations:
- Overall `pks+`: $21/169$ ($12.43\%$) in Genomic+ vs. $82/631$ ($13.00\%$) in Genomic−; $\text{OR} = 0.9500$, two-sided Fisher $P = 0.8978$ (adjusted Firth $P = 0.787$).
- Among all $103$ `pks+` tumors, $82/103$ ($79.61\%$) have zero SBS88 and zero ID18.
- Among `<40` Genomic+ tumors: $0/14$ ($0.0\%$) are `pks+` vs. $1/13$ ($7.69\%$) in `<40` Genomic− (Fisher $P = 0.4815$). Among `<50` Genomic+: $2/43$ ($4.65\%$) vs. $8/54$ ($14.81\%$) in `<50` Genomic− (Fisher $P = 0.1774$). Across all 800 MSS cases, `pks+` trends slightly older (mean $66.55$ vs. $64.30$ yr; logistic OR/decade $= 1.179$, $P = 0.074$).

**Stationary-exposure accelerated-latency derivation (0% secular increase in childhood exposure):**
In a single-period cross-sectional cohort (diagnosis year $t_{\text{diag}}$ roughly fixed around 2017–2021), age at diagnosis $a$ and birth cohort $c = t_{\text{diag}} - a$ are collinear. Suppose a **constant** fraction $p$ of every birth cohort is exposed in childhood (zero secular rise), and exposed individuals have onset age density $f_1(a)$ shifted earlier than unexposed $f_0(a)$ (for example, Weibull shape $k = 6.5$, unexposed scale $70.0$ yr matching median $\approx 66.2$ yr, and exposed scale $70.0\tau$ reflecting colibactin + tissue promoter accelerating onset by $(1-\tau)\times 66.2$ yr). By Bayes' rule, the case-only probability of exposure at age $a$ is:
$$P(E = 1 \mid \text{CRC at age } a) = \frac{p f_1(a)}{p f_1(a) + (1 - p) f_0(a)}.$$
Calibrating constant $p$ so the cohort mean over the 802 observed MSS ages equals $169/802 = 21.07\%$:
- $\tau = 0.920$ ($5.3$-yr median acceleration), constant $p = 21.5\% \implies$ `<40` $= 31.8\%$, `70+` $= 12.0\%$, $\text{PR}(<40/70+) = 2.64\times$, mean age $60.3$ vs. $65.8$ yr.
- $\tau = 0.905$ ($6.3$-yr median acceleration), constant $p = 21.76\% \implies$ `<40` $= 34.4\%$, `70+` $= 10.3\%$, $\text{PR}(<40/70+) = 3.33\times$, mean age $59.5$ vs. $66.0$ yr — matching the observed $3.34\times$ ratio and $59.8$ vs. $65.9$ yr mean ages with **0% rise** in childhood exposure across birth cohorts.
- $\tau = 0.880$ ($7.9$-yr median acceleration), constant $p = 22.4\% \implies$ `<40` $= 39.3\%$, `70+` $= 7.7\%$, $\text{PR}(<40/70+) = 5.12\times$, mean age $58.1$ vs. $66.4$ yr.

Thus, a case-only `<40` vs. `70+` enrichment cannot separate a rising birth-cohort exposure from a stationary exposure with shorter latency.

## 5. Driver Indel Enrichment and Press-Release Denominator Check (Checks 7.4, 7.11, 10.6)

- From Fig. 5f (`5e-f_Drivers_Signature_Probabilities.R` lines 294–303):
  - ID18 assigned to APC driver indels: $21/83$ ($25.30\%$) vs. TP53 driver indels $2/15$ ($13.33\%$), two-sided Fisher $P = 0.5094$.
  - ID18 assigned to APC driver indels ($21/83$) vs. other driver indels $13/77$ ($16.88\%$), two-sided Fisher $P = 0.2464$.
  - ID18 assigned to APC driver indels ($21/83$) vs. all non-APC driver indels $15/92$ ($16.30\%$), two-sided Fisher $P = 0.1896$.
- From Fig. 5a, 5e–f, and Table 21:
  - Total colibactin-assigned APC driver mutations in the 169 colibactin-positive MSS tumors: $(9 + 5 + 21)/(14 + 129 + 83) = 35/226 = 15.49\%$.
  - Across all 802 MSS tumors, $702$ carry APC driver mutations (Fig. 5a, Table 21), so $35$ mutations correspond to at most $35/702 = 4.99\%$ of APC-mutated MSS tumors (and $\approx 3\%$ of all MSS APC driver mutations), contradicting the UCSD press release's unqualified "approximately 15% of ... APC driver mutations ... in colorectal cancer."
