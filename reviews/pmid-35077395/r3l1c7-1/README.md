# Mouse lung damage holds up. The lowest effective dose is uncertain.

[Margaroli et al., JCI Insight 2022](https://doi.org/10.1172/jci.insight.153560) · PMID 35077395 · First review

The mice that received vesicles from inflamed lungs generally had larger air spaces. Blocking an enzyme called neutrophil elastase reduced the effect. These observations survive a check of the published dots. The precise dose at which damage starts is much less certain.

**Why this matters.** [Rasmussen et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12420224/), Methods on mouse EV transfer, cite this paper as reference 24 for a minimum of ten million vesicles. That dose worked in both strains here. A lowest tested dose showing a difference depends on the strain and the test. A true biological threshold was never located. This check has not changed the later paper's own measurements.

## What we could recover

We read the centers of the markers on the original embedded images in [Figures 2 and 4, pages 4 and 6](https://df6sxcketz7bb.cloudfront.net/manuscripts/153000/153560/jci.insight.153560.v2.pdf#page=4). The vertical scale is mean linear intercept (Lm), a measure of air-space size in micrometers. The unit here is one plotted recipient, assuming each point is the average for one lung. The 36 within-lung counts in Methods never enter as separate mice.

There are 115 marker positions in the 23 groups used by the 12 brackets. Two comparisons use the same five LPS points in 4A. The four additional saline-only reference groups are left out of the tests. We could distinguish only four square locations in each of the two reference groups in Figure 2, so two of 135 nominal slots are blank. Adjacent symbols and summary bars obscure some centers. Ordinals are labels for points, never animal identifiers or pairing keys. The author data would supersede these estimates.

## What the plotted ranks show

Both study figures name the paired Wilcoxon signed-rank test. The smallest two-sided exact probability with five nonzero pairs is 2/32 = 0.0625. Separate recipient groups appear on the plots. The paper gives no pairing key. We therefore tried the independent two-sided rank-sum test, enumerating all 252 assignments within each comparison. All eight printed double stars and all four NS marks agree with that unadjusted test at the digitized centers. A mislabeled test is one explanation. The original analysis file would resolve it.

| Panel and contrast | Approx. medians, µm | Exact P | Holm by figure |
| --- | ---: | ---: | ---: |
| 2B A/J, 100 thousand | 45.2 vs 44.8 | .405 | .810 |
| 2B A/J, 1 million | 50.8 vs 45.1 | .00794 | .0635 |
| 2B A/J, 10 million | 59.4 vs 45.0 | .00794 | .0635 |
| 2B A/J, 100 million | 65.5 vs 54.7 | .00794 | .0635 |
| 2E C57BL/6, 100 thousand | 38.8 vs 38.7 | .690 | .810 |
| 2E C57BL/6, 1 million | 41.7 vs 39.7 | .111 | .333 |
| 2E C57BL/6, 10 million | 51.3 vs 39.2 | .00794 | .0635 |
| 2E C57BL/6, 100 million | 49.1 vs 41.8 | .00794 | .0635 |
| 4A LPS vs depleted | 51.5 vs 44.4 | .00794 | .0317 |
| 4A LPS vs inhibitor | 51.5 vs 44.8 | .00794 | .0317 |
| 4C wild-type donors, LPS vs saline EVs | 51.8 vs 37.6 | .00794 | .0317 |
| 4C elastase-null donors, LPS vs saline EVs | 39.9 vs 37.4 | .0952 | .0952 |

Figure 2 compares LPS-derived EVs to saline-derived EVs at each matching dose. Follow the plotted labels and Results for Figure 4. The legend assigns the knockout and depletion experiments to the opposite panels. In 4A the remaining vesicle mixture after removal and the inhibitor condition both have lower values than untreated LPS EVs. In 4C, comparing two significance labels alone would be inadequate. A direct interaction estimate appears below.

## How much does the choice of correction matter?

We chose one family per figure for two distinct questions, eight dose comparisons in Figure 2 and four mechanistic comparisons in Figure 4. This is a retrospective decision. No prespecified family or matching plan was available. Comparisons share data and Holm controls familywise error under dependence.

| Two-sided analysis at .05 | Figure 2 | Figure 4 |
| --- | ---: | ---: |
| Unadjusted exact rank test | 5/8 | 3/4 |
| Holm within each panel | 5/8 | 3/4 |
| Holm within each figure | 0/8 | 3/4 |
| Holm on all 12 brackets together | 0/8 | 0/4 |
| Benjamini-Hochberg on all 12, exploratory false discovery control | 5/8 | 3/4 |
| Unequal-variance t tests of means, Holm by figure | 5/8 | 3/4 |

With five mice per arm, even perfect rank separation gives 2/252 = .00794. Holm's first cutoff is .00625 for eight tests. It is mathematically impossible for any single Figure 2 rank result to pass this rule. The combined 12-test rule has the same constraint. These failures cannot establish the absence of lung injury. Mean tests ask a different question and require stronger distributional assumptions at this sample size.

## What survives beyond the individual brackets?

- **Overall effect.** We summed the centered rank-sum statistics across the four doses in each strain and convolved their exact null distributions. This tests a consistent direction under a global null of exchangeability within each dose. Of 252⁴ allocations, 8,192 in A/J and 4,503,024 in C57BL/6 were as extreme in either direction. Holm across the two strains yields P about .0000041 and .00112. These tests do not identify a threshold.
- **Trend.** A secondary linear contrast of the mean LPS-minus-control differences estimates an increase per tenfold dose of 3.96 µm in A/J (95% CI 1.56 to 6.36) and 3.92 in C57BL/6 (2.40 to 5.43). The second strain shows a smaller gap at the last dose than at the previous one. A strict increase at every step is unsupported.
- **Mechanism.** The wild-type mean LPS-minus-saline EV difference is 14.58 µm and the knockout difference is 2.33 µm (95% CI −0.55 to 5.22). Their difference is 12.24 µm (95% CI 8.13 to 16.36). This is evidence that removing donor elastase reduces the response. It does not establish zero residual effect. The two trends and this interaction use separate-group Welch–Satterthwaite contrasts and pointwise intervals. All three survive Holm within this secondary family. These are exploratory model-based estimates.
- **Precision.** Allowing each center to move up or down two native pixels leaves seven of eight complete separations intact. The closest one, A/J at ten million, has a gap of only 2.5 pixels. Its unadjusted P could reach .0159 if two ranks cross. The main figure-level Holm decisions hold across the bounds. This checks reading error, not sample provenance, pairing, selective display or donor-batch dependence.
- **Limits.** Donor material was pooled within groups. Replication across independent donor pools cannot be recovered. Figure 2 shows a representative experiment and Figure 4 reports one experiment. The tests describe recipient variation conditional on the preparations used. These plots alone cannot validate a mechanism in human COPD, an exclusive cause of lung injury, or a treatment.

## A separate image and statistics issue

[Supplement, page 5](https://df6sxcketz7bb.cloudfront.net/manuscripts/153000/153560/jci.insight.153560.sd.pdf#page=5). In S4 the first LPS EV image (one dose, 100 million) and last saline EV image (three doses, one billion) show the same lung field under different labels. Among 120 pairs in S4 and S5, the highest local green-channel correlation was .904 and the next .122. This translation-only screen compares internal tissue regions without scale bars. It does not rule out other image transformations. The brackets compare matched schedules, not these two panels with each other. The images alone cannot tell us whether the measurements were duplicated.

S4 states four mice per group. Even complete separation has exact two-sided P = 2/70 = .0286 for independent groups or 2/16 = .125 for four pairs. Both exceed its .01 and .001 cutoffs. The figure does not directly test equivalence of the dosing schedules. We did not use any S4 point to calculate the main results above. Ask for original slides, animal and donor-pool keys, per-lung values, both runs and statistical exports to settle these issues.

## Reproduce

Download the article and supplement linked above. Use Python 3.10 or later with NumPy, SciPy, statsmodels, PyMuPDF, Pillow and opencv-python. The checker uses only the submitted coordinates and the two local PDFs. No network or study code is needed.

    python ranks.py
    python verify.py article.pdf supplement.pdf

[centres.csv](centres.csv) gives manually read x,y coordinates, top left origin in the first native raster on each page, 1640 × 1461 for Figure 2 and 1961 × 1236 for Figure 4. L and S denote LPS and saline donor EVs, with the exponent after each letter. In 4C WT and KO denote donor genotype. [points.csv](points.csv) translates positions to approximate µm. Use the original marker centers for recomputation. Extra decimals prevent rounding before ranking. [comparisons.csv](comparisons.csv) includes U for the first group, median differences, pointwise mean intervals, test families and rank uncertainty. [overall.csv](overall.csv) and [secondary.csv](secondary.csv) give the additional estimates.

[ranks.py](ranks.py) holds the endpoints for axis calibration and evaluates both tails by absolute deviation, retaining midranks at ties. The sensitivity bounds use every untied U between extreme opposing marker shifts. [verify.py](verify.py) checks all tick marks in a separate linear fit, uses SciPy label permutations, compares adjusted P values against statsmodels and rebuilds the stratified tails from pairwise wins. This checks arithmetic on a single extraction. It is not a second blinded digitization. PDF hashes and software named by the authors are in [review.json](review.json). Article and figures by Margaroli et al., CC BY 4.0. These marker readings are the reviewer's estimates.
