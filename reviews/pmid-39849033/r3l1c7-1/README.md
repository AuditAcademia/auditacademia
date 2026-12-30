# How many different profiles support the comparison?

Zhihong et al., Scientific Reports 15, 3015 (2025), [DOI 10.1038/s41598-025-87594-4](https://doi.org/10.1038/s41598-025-87594-4). This is an independent reconstruction of a cross-sectional comparison of acute coronary syndrome (ACS) with other coronary disease.

## What changes

The 180 control rows hold five consecutive copies of the same 36 clinical profiles. The 175 ACS profiles are distinct. A reconstruction of the matched sample puts 33 distinct control profiles into 96 comparison slots. The CT measurements remain higher with ACS. The magnitude and precision of the advantage for density over volume depend on the unit counted.

A profile is a tuple of 25 measurements. Repetition alone cannot determine how many people were enrolled, whether a file changed at export or why records recur. Independent patient keys, matching weights, the model syntax and saved ROC coordinates could settle this. No patient-level records are redistributed here.

## Reproduce the calculations

Download the [article](https://pmc-oa-opendata.s3.amazonaws.com/PMC11758384.1/PMC11758384.1.pdf) and [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11758384.1/41598_2025_87594_MOESM1_ESM.xlsx) from PubMed Central. Hashes in review.json match the supplied copies. The script reads the original files and prints aggregate summaries.

```sh
python audit.py PMC11758384.1.pdf 41598_2025_87594_MOESM1_ESM.xlsx
```

Tested with Python 3.10, openpyxl 3.1.5, pandas 2.2.3, NumPy 1.26.4, SciPy 1.15.3, statsmodels 0.15.0, PyMuPDF 1.25.1, Pillow 12.0.0 and OR-Tools 9.15.6755. Versions describe the local environment. Use mutually compatible releases in a separate environment. No author code was available.

## How the records were reconstructed

1. Compare Sheet1 columns B through Z across rows 2–37, 38–73, 74–109, 110–145 and 146–181. Only the consecutive IDs change. The age mean and sample SD in the abstract match all 211 distinct profiles, while the percentage male matches all 355 rows. All nine pre-match standardized differences agree at three decimals using all 355 and subtracting the ACS mean from the comparison mean.
2. Extract the native Figure 2 bitmap on page 7. Use the ticks to map each profile to the three panels. Require a dark pixel at each rounded center. Cutoffs of 100, 110, 120, 130, 140 and 160 on a 0–255 scale select the same 96 case and 33 control profiles. A stricter cutoff of 80 loses points. Ink can come from other dots or the fitted line. This is a reconstruction, with unknown pairing.
3. Allow each visible control profile one through five slots, with the other three absent. Enforce 96 slots, six binary Table 3 totals, control BMI mean and SD rounding, and necessary order-statistic brackets for eleven sets of quartiles. The latter assume the percentiles lie between adjacent order statistics at ranks 24–25, 48–49 and 72–73. The solver excludes the found solution and tests for a second one. There is only one allocation under those constraints. Nine profiles have weight one, four weight two, eight weight three, five weight four and seven weight five. These weights are conditional on the pixel and summary rules.
4. Check quantities left out of the weight fit. All nine post-match standardized differences match. Mean age is 60.708, there are 109 men and the two density means are −95.896 and −111.604 HU. Sorted propensity logits from the nine named predictors permit pairing within 0.128. This proves feasibility for a 0.2 logit caliper. It does not identify a historical nearest-neighbor sequence. The LVEF medians differ and the reconstructed control density SD is 11.4749 against 11.48 in print. The three reported correlations match Pearson at three decimals. Spearman gives different coefficients with the same signs.

This is evidence that the repetition matters to published summaries. Some constraints were selected after inspecting the data. Neither unique person counts nor the complete historical analysis follow from this exercise.

## A check independent of the reconstruction

For a single continuous score on the same two groups, empirical AUC is U divided by the number of case–control comparisons, with half credit for a tie. Under the usual standardized Mann–Whitney test, ties can only reduce the null variance from 96 × 96 × 193 / 12. Even allowing half a unit for continuity and 0.0005 for rounding, Table 3's absolute Z of 3.952 bounds volume AUC by

```text
0.5 + (3.9525 × sqrt(96 × 96 × 193 / 12) + 0.5) / 9216 = 0.66517.
```

Table 5 reports 0.717. A different scoring model or sample would need explicit documentation. Also, at a common threshold each false negative ranks below each false positive. For volume the printed percentages imply 54 misses and 86 false alarms. The largest possible area is 1 − 54 × 86 / 9216 = 0.4961. For triglycerides it is 1 − 58 × 84 / 9216 = 0.4714. A column of false-positive rates explains those particular conflicts for the first three rows, but leaves the volume rank discrepancy.

## Four measurements on the same reconstructed rows

| Measure | Printed AUC | Figure 3 approximate area | Reconstructed AUC | Sensitivity | Specificity | Printed specificity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Density | 0.859 | 0.837 | 7688/9216 = 0.834 | 88/96 | 56/96 | 41.7% |
| Volume | 0.717 | 0.660 | 6129.5/9216 = 0.665 | 42/96 | 86/96 | 10.4% |
| Triglycerides | 0.635 | 0.634 | 5855/9216 = 0.635 | 38/96 | 84/96 | 12.5% |
| Age | 0.501 | 0.500 | 4618.5/9216 = 0.501 | 51/96 | 60/96 | 62.5% |

Thresholds use higher values as positive. For volume, 10/96 is the false-positive fraction and 86/96 is specificity. For age, the printed specificity already agrees. Figure 3 estimates use median colored pixels in each image column, linear interpolation across missing columns and constant endpoint extension where axes obscure traces. Moving the frame by three pixels in each direction checks calibration. Raster estimates do not determine the original ROC coordinates.

## What happens when repetitions count once?

| Data | Density AUC | Volume AUC | Difference | Illustrative 95% interval |
| --- | ---: | ---: | ---: | ---: |
| Candidate 96 vs 96, all slots | 0.834 | 0.665 | 0.169 | 0.076 to 0.262 |
| Same case profiles vs 33 distinct controls | 0.769 | 0.699 | 0.070 | −0.062 to 0.201 |
| All 175 vs 180 rows | 0.803 | 0.731 | 0.072 | 0.004 to 0.140 |
| All 175 vs 36 distinct controls | 0.803 | 0.731 | 0.072 | −0.037 to 0.181 |

The intervals use the paired-marker DeLong placement variance, treating rows within each group as independent. The repeated-row intervals illustrate the precision obtained under that questionable assumption. Counting each profile once changes post-match balance. None of these intervals accounts for estimating the match, uncertainty in membership or a missing pair map. They are sensitivity checks, not replacement clinical estimates.

The same direction survives for the raw measurements. Counting each selected profile once gives case and control median volumes of 124.98 and 112.66 cm³ and mean densities of −95.90 and −108.52 HU. Both imaging coefficients stay positive in a logistic refit using age, triglycerides, density and volume. The code reports odds ratios per sample SD in each scenario. It does not reproduce the undocumented scales or forward selection. In the weighted fit a sandwich correction by clinical profile alone shifts the age p value from 0.016 to 0.134. With one copy per selected profile, triglyceride p is 0.080. No such secondary p value is a clinical recommendation.

## Other discrepancies

Table 3’s density t statistic matches the 36 versus 175 comparison to three decimals, as do the magnitude of the ApoA t and ApoB rank statistics. The reconstructed matched ApoB rank test gives p around 0.005 versus 0.229 in print. The glucose entry marked as a rank test agrees with a t test (0.011), while the rank test gives 0.070. HDL similarly gives 0.054 by t and 0.043 by rank. LDL and total cholesterol agree with rank statistics despite t labels. Compare the original analysis exports before attributing any of these discrepancies to a specific cause.

## Citation check

To locate each passage offline, download the eight JATS files linked by the PMC identifiers below using the archive pattern `https://pmc-oa-opendata.s3.amazonaws.com/PMC12812273.1/PMC12812273.1.xml` with the appropriate identifier in both places. Run `python citations.py DIRECTORY` on the folder containing those XML files. The printed excerpts are for local verification. Read the full surrounding paragraphs to check context.

The [PubMed cited-by query](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=pubmed&db=pubmed&linkname=pubmed_pubmed_citedin&retmode=json&id=39849033) returned eight records at review. Check the surrounding paragraph of the indicated reference in each full text. These are citation contexts and carry different implications.

- [Liu, ref. 35](https://pmc.ncbi.nlm.nih.gov/articles/PMC12998298/) uses the between-group finding. The direction survives the sensitivity checks.
- [Min, ref. 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC13255140/) cites the CT method. Repeated rows in this workbook do not establish an error in that protocol.
- [Tang, Introduction](https://pmc.ncbi.nlm.nih.gov/articles/PMC12812273/) cites validation of pericoronary density for inflammation and risk. The whole epicardial measurement and current ACS classification do not validate that distinct marker or its clinical utility.
- [Szydełko, ref. 72](https://pmc.ncbi.nlm.nih.gov/articles/PMC12892446/), [Zhou, ref. 21](https://pmc.ncbi.nlm.nih.gov/articles/PMC13132759/), [Khanna, ref. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391349/), [ref. 10 in a metabolic review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13457019/) and [Xia, ref. 30](https://pmc.ncbi.nlm.nih.gov/articles/PMC13618579/) use broader background or mechanism statements. No inspected citation established that changing the two areas changes a later numerical result.

Related evidence includes a [94-patient infarction study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5570500/) and a [systematic review of CT density estimates](https://pubmed.ncbi.nlm.nih.gov/34482178/). Neither supplies the missing patient linkage.
