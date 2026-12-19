# Worked arithmetic for the AI Peer View of reviews/pmid-20668451/r3l1c7-1

All inputs come from the publisher workbook s.xls (SHA-256 710104e0…) unless noted. Rows are 1-based Excel rows.

## Benjamini–Hochberg (BH) as used here

For m tests with p-values sorted ascending p(1) ≤ … ≤ p(m), the adjusted value at rank i is

q(i) = min over j ≥ i of min(1, m · p(j) / j).

The score is min(16, −log10 q), rounded to two decimals. S5 marks a gene when its score is at least 1.

## Headline

- S5 has 17,691 rows (Excel rows 3–17693): 12 groups × 1,470 + 51 small-cell rows.
- 3,311 rows have at least one protein-altering event. The other 14,380 all have p = 1.
- With m = 3,311, the BH scores equal column Q in all 3,311 rows.
- Score ≥ 1 selects 149 rows covering 77 genes, the same set as the S flags.
- Unrounded q ≤ 0.10 selects 146 rows covering 74 genes. EXOC2, MNAT1 and ROS1 each have q = 0.10060054, which rounds to a score of 1.00.
- With m = 17,691, 62 rows covering 21 genes pass.

## IL1A, row 16194

- One event in 5 small-cell tumours, p = 0.0043564829, rank 145 among the 3,311 positive rows.
- With m = 3,311: 3,311 × p / 145 = 0.09948.
- With m = 17,691: 17,691 × p / 145 = 0.53152.
- Ratio of the two multipliers: 17,691 / 3,311 = 5.343.

## Counterexample

1 − 0.995^1470 = 1 − e^(1470 · ln 0.995) = 1 − e^(−7.368) = 0.9994.

## Copy-number example (rows 103, 390 and 770)

- Each row has 5 gains and 2 losses among 156 breast tumours, so k = 7.
- S10b gives a breast copy-altered rate of p = 0.0484166667.
- Upper tail: P(X ≥ 7) = 1 − Σ_{j=0}^{6} C(156, j) p^j (1 − p)^(156−j) = **0.6342826**.
- The printed values are 0 (BMP4), 0.70850 (FGF10) and 0.98463 (MYSM1).

## Poisson conditional tail

- Solve P(X ≥ k; λ) = p for λ, the gene's Poisson mean.
- The tail conditional on at least one hit is p / (1 − e^(−λ)).
- For k = 1 this equals 1, because p = 1 − e^(−λ).
- Applying BH to these tails over the 3,311 positive rows gives 66 rows covering 23 genes.

## Replication colony counts (OSF counts.xlsx, Sheet3, rows 6–8)

- R243H: 268, 312, 324; mean 301.33, sample SD 29.48.
- WT: 216, 184, 196; mean 198.67, sample SD 16.17.
- Pooled sp = √((29.48² + 16.17²) / 2) = 23.78.
- t = (301.33 − 198.67) / (23.78 · √(2/3)) = 102.67 / 19.41 = **5.288**, df = 4, two-sided p = 0.006135.
- 95% CI: 102.67 ± 2.776 × 19.41 = **48.77 to 156.57**.
- Standardised difference d = 102.67 / 23.78 = **4.318**, matching meta.csv (4.31794558650874).
- Exact rank test with 3 per arm: C(6, 3) = 20 allocations. The most extreme allocation in each direction gives a minimum two-sided p of 2/20 = **0.10**.
- Normal approximation at complete separation: U = 9, E[U] = 4.5, Var[U] = 3·3·7/12 = 5.25, so z = 4.5 / 2.291 = 1.964 and p = 0.0495. With continuity correction z = 4 / 2.291 = 1.746 and p = 0.0809.
- Planning effect size from the two historical runs (WT 106, 121; R243H 213, 190): (201.5 − 113.5) / √((10.607² + 16.263²) / 2) = 88 / 13.729 = 6.4095, matching power.xlsx B25.
