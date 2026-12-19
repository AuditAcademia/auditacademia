# Which findings did other studies use or repeat?

## The authors repeat the headline

The [October 2010 poster, P37](https://pmc.ncbi.nlm.nih.gov/articles/PMC3026267/) names the same 77 and 35 as the [Nature article](https://www.nature.com/articles/nature09208) and highlights GRM8, BAI3, AGTRL1 and LPHN3. This is a direct repetition by overlapping authors. The poster lists four tumor types for 441 tumors, omitting the eight pancreatic cases present in S1. The all-row adjustment retains GRM8, BAI3 and LPHN3. AGTRL1 moves from q = 0.06045 to 0.32298.

There is positive evidence for AGTRL1 outside that calculation. In [S6](results/followup.csv), two of 50 additional squamous lung tumors carry mutations in the gene, compared with three events in two of 63 original tumors. The five protein changes have different labels. The 50 new identifiers do not overlap S1. All 54 reported frequencies for 18 genes agree to rounding. Ten genes that pass the original squamous score threshold were assayed and all ten recur. Five of the other eight assayed genes also recur. The original list includes 19 squamous hits. The follow-up is targeted and does not repeat the discovery procedure.

## SPOP in a later review

[Garraway and Lander (2013)](https://doi.org/10.1016/j.cell.2013.03.002), in the paragraph on SPOP on PDF page 9, cite Kan with Barbieri and Le Gallo for an 8–14% range in prostate and endometrial cancers. Kan S5 row 15890 is two of 58 prostate tumors, 3.45%. It remains significant under the all-row calculation (q = 0.02233). S1 includes no endometrial cohort. [Barbieri et al.](https://pubmed.ncbi.nlm.nih.gov/22610119/) independently report 6–15% across prostate cohorts. Kan supports recurrence. The shared citation cannot establish that the reviewers calculated the range from Kan or inherited the multiple-testing issue.

## The registered fallback and the experiment that ran

[Sharma et al. (2016)](https://elifesciences.org/articles/11566), Protocol 3 and pp. 17–18, target Kan Fig. 3e. A sentence on page 1 says R243D. The protocol, S3 row 544 and [2021 experiment](https://elifesciences.org/articles/73430) identify R243H. The historical inputs used in planning give 106 and 121 colonies for wild type and 213 and 190 for mutant, in [Protocol 3, B5:C6](https://osf.io/download/4be3y/). Those inputs are sufficient to check the planned effect size. They are not a complete record of the original batches.

The plan describes a t-test with a possible nonparametric alternative and reports 99.9% power for Wilcoxon–Mann–Whitney at three per arm. The power sheet G30:G32 contains 0.9995, 3 and 3. Under the ordinary, nonrandomized, exact two-sided rank test, three of six labels can be arranged in 20 ways. Only one arrangement puts all three at the top and one puts all three at the bottom. Even complete separation gives p = 2/20 = 0.10. No arrangement can reject at 0.05, so power is zero under this exact rule. A normal approximation at complete separation gives 0.0495 without continuity correction and 0.0809 with it. The planning calculation cannot be read as exact finite-sample power. The protocol did not commit to the exact test alone.

[Errington et al. (2021), Fig. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC8651290/) report a t-test. [The public workbook](https://osf.io/download/c9kv8/) gives the following observations in Sheet3.

| Construct | Rows 6–8 | Mean | Sample SD |
| --- | --- | ---: | ---: |
| R243H, C | 268, 312, 324 | 301.33 | 29.48 |
| Wild type, D | 216, 184, 196 | 198.67 | 16.17 |

The unpaired equal-variance test gives a difference of 102.67 colonies, 95% CI 48.77 to 156.57, t = 5.2884, df = 4, two-sided p = 0.006135. The derived standardized difference of 4.31795 agrees with the [project effect-size file](https://osf.io/download/74wdh/). C10:D10 use population SD in the workbook. Use the individual observations to recover the sample variance. Welch’s p is 0.0121. Both the exact rank test and permutation of group means give 0.10. Those procedures make different assumptions and have different resolution. The t-test arithmetic reproduces. Three observations per arm provide little information about normality or experimental independence.

The replication team stopped the MAP2K4 growth experiment when cells grew beneath the agar. An uninterpretable experiment cannot establish a null effect. GNAO1 and MAP2K4 have maximum mutation scores of 0.56 and 0.58 in S5. Neither belongs to either headline list. The GNAO1 result is evidence for an incremental effect in engineered cells. The replication project did not attempt to validate the 77 or 35.

See [colony.py](colony.py), [the calculation output](results/colony_check.json), [the full verification steps](README.md) and the [OSF project](https://osf.io/jpeqg/).
