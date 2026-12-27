# Worked math for the peer view of reviews/pmid-40267983/r3l1c7-1

All inputs are quoted from the published article (PMC12221974, PDF sha256 a0eb78c4...), its Supplementary Tables workbook or the plotted vector data. Script output is in `out_*.txt`.

## 1. Headline ratios
- ID18, Fig. 3c printed labels: under 50 = 13/27 + 27/70 = 40/97; 50 and older = 28/136 + 46/279 + 39/290 = 113/705.
- Prevalence ratio = (40/97) / (113/705) = 0.41237 / 0.16028 = 2.5728.
- Table 19 ID18 OR = 0.25212, so 1/OR = 3.966. Article text: "SBS88 and ID18 were 2.5 and 4 times more common". SBS88: OR 0.3998, 1/OR = 2.501.
- Either pattern, Extended Data Fig. 7c labels 14/27 and 45/290: (14/27) / (45/290) = 0.51852 / 0.15517 = 3.342.
- Katz interval: SE = sqrt(1/14 - 1/27 + 1/45 - 1/290) = sqrt(0.053166) = 0.2306; exp(ln 3.342 +/- 1.96 x 0.2306) = 2.13 to 5.25.

## 2. Fig. 4b cross-tab (concurrent pks reads)
Counts from the redrawn Fig. 4c (800 dots) match the legend: genomic- pks- 549, genomic- pks+ 82, genomic+ pks- 148, genomic+ pks+ 21.
- pks+ among signature-positive: 21/169 = 12.43%. Among signature-negative: 82/631 = 13.00%.
- OR = (21 x 549) / (148 x 82) = 11529 / 12136 = 0.9500. Woolf SE = sqrt(1/21 + 1/148 + 1/82 + 1/549) = sqrt(0.068392) = 0.2615; CI = exp(ln 0.95 +/- 1.96 x 0.2605) = 0.569 to 1.586.
- Two-sided Fisher P = 0.8978. Uncorrected chi-square P = 0.8444. The article's printed P = 0.787 is a Firth logistic model adjusted for age, sex, country, subsite and purity (Fig. 4 legend); it cannot be recomputed without the controlled-access covariates.

## 3. How informative is 0 of 14?
Under 40 there are 14 signature-positive and 13 signature-negative tumors; pks+ counts are 0 and 1.
- Fisher for [[0,14],[1,12]] gives P = 0.4815.
- If the true pks+ rate were q, P(0 of 14) = (1 - q)^14.
  - q = 21/169 = 0.1243: 0.8757^14 = 0.156; expected positives 14 q = 1.74.
  - q = 82/631 = 0.1300: 0.8700^14 = 0.142.
  - q = 1/27 = 0.0370 (all tumors under 40): 0.9630^14 = 0.590.
- One-sided 5% bound: 0 of 14 rejects only q with (1 - q)^14 < 0.05, i.e. q > 1 - 0.05^(1/14) = 0.1926.
- Exact 95% upper bound for 0/14 (Clopper-Pearson) = 0.232.
- Age profile of pks+ among all 800: under 40, 1/27 = 3.7%; 40-49, 9/70 = 12.9%; 50-59, 10/136 = 7.4%; 60-69, 40/279 = 14.3%; 70 and older, 43/288 = 14.9%. Under 40 vs 70+: Fisher P = 0.147.

## 4. Fig. 4a sign counts
Tick strokes: 1.0 at y = 128.432, 0.5 at 156.38, 2.0 at 72.538 (left panel), unit = (156.38 - 72.538)/1.5 = 55.895 pt per unit. SBS88 column (n = 89): 65 below 1, 24 above; exact two-sided binomial P = 1.61e-5. ID18 (n = 88; ticks 58.026 ... 161.678 for 1.75 ... 0.5): 68 below, 20 above; P = 2.77e-7.

## 5. Constant-exposure illustration (not an estimate)
Assumed: unexposed onset ~ Normal(67, 11); exposed onset = unexposed - delta; equal lifetime risk; constant prevalence p chosen so the overall exposed share among cases is 169/802 = 0.211. Exposed share among cases in an age band = p P_E(band) / (p P_E(band) + (1 - p) P_N(band)).
- delta = 5 years: share under 40 = 0.463, share 70+ = 0.137, ratio 3.38.
- delta = 10: 0.698 / 0.075 = 9.35.
Observed in Fig. 4c: signature-positive mean age 59.79 vs 65.88 (gap 6.1 years), medians 62 vs 67. The numbers show only that a case-only age ratio near 3.3 does not require a change in exposure prevalence; the size depends on the assumed tails.

## 6. Other recomputations
- ID14 any signal = 704/802; median 114; strictly above median 396; 6 ties.
- ID2 MSI/MSS: means 96,251.01 / 416.70 = 230.99; medians 94,829 / 346.5 = 273.68.
- SBS89: (3/97) / (6/705) = 3.634; (4/97) / (5/705) = 5.814.
- BH on Table 54 with three extra P = 1 tests: q for BRAF c.1799T>A rises 0.04187 to 0.05084.
