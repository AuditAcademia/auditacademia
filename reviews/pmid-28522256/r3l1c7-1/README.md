# All nine TGFBR1-positive tumors in Cho’s targeted test came from women. That changes the age comparison.

Sporadic Early-Onset Diffuse Gastric Cancers Have High Frequency of Somatic CDH1 Alterations, but Low Frequency of Somatic RHOA Mutations Compared With Late-Onset Cancers
[PMID 28522256](https://pubmed.ncbi.nlm.nih.gov/28522256/)

[Cho et al.](https://doi.org/10.1053/j.gastro.2017.05.012) reported a larger proportion of TGFBR1 mutations among patients diagnosed with diffuse gastric cancer at 45 or younger. Their targeted panel gives the stated percentages. The explanation gets harder when the women and men are counted separately.

| Targeted panel | Age ≤45 | Age ≥46 | Two-sided Fisher P |
| --- | ---: | ---: | ---: |
| TGFBR1, both sexes | 8/109 | 1/115 | .01654 |
| TGFBR1, women | 8/59 | 1/34 | .14764 |
| TGFBR1, men | 0/50 | 0/81 | No information on the odds ratio |
| CDH1, women | 31/59 | 4/34 | .000115 |
| CDH1, men | 15/50 | 16/81 | .207 |
| RHOA, women | 6/59 | 7/34 | .216 |
| RHOA, men | 4/50 | 15/81 | .127 |

## What changes when women are compared with women?

Women account for 54.1% of the younger group and 29.6% of the older group. All nine targeted TGFBR1 calls at the patient level came from women. Conditioning on the number of cases, the sex split and the number of positive tumors within each sex leaves only the women informative about age. The difference among women is 13.6% versus 2.9%. With nine events, the exact P is .148. The direction survives. A true difference remains possible. Restricting the claim reflects how uncertain that difference is.

Using the same mix of women and men in both groups (93 women in 224 patients), the standardized TGFBR1 difference is 4.41 percentage points, compared with 6.47 before standardization. The full sample shows concentration in women. Under equal female and male positivity within each age group, the probability all nine would fall in women is C(59,8)/C(109,8) × 34/115 = .00173. This directional calculation is exploratory. It answers a different question from the age test.

For each sex the exact distribution of younger positives, conditional on both margins, is hypergeometric. Convolve the two distributions and sum the masses no larger than that observed. For CDH1 the stratified P is .000389 and the Mantel–Haenszel odds ratio is 3.18. For RHOA these are .0324 and 0.406. Reported odds ratios here describe differences among cases.

The younger CDH1 association appears larger in women than men (ratio of age odds ratios 4.77, exploratory Wald P = .031). [Zhou, Figure 5](https://auditacademia.org/reviews/pmid-35498538/r3l1c7-1/) gives the reverse ordering of magnitudes, ratio 0.325, while both sexes still have higher proportions at younger ages. That series includes other histologies and places age 45 in the older group. There is no common subgroup estimate here.

## Counting patients and counting tests

S1 is the roster. Match S3 by cohort and integer ID and count each gene at most once per patient. Assume a patient with targeted sequencing and no listed call was negative for that gene. This recovers the article totals. No record for any of the ten genes appears in S3 for 55 of the 224 patients. The 346 records include 315 marked SNV, one marked MNV and 30 indels. The same CDH1 target classification appears in S4.

| Gene | Positive patients ≤45 vs ≥46 | Pearson P | Holm P using Pearson | Of first 80 | Of added 29 |
| --- | ---: | ---: | ---: | ---: | ---: |
| CDH1 | 46 vs 20 | .000047 | .000468 | 38 | 8 |
| TGFBR1 | 8 vs 1 | .01372 | .12346 | 8 | 0 |
| RHOA | 10 vs 22 | .03330 | .26644 | 6 | 4 |

Holm and Benjamini–Hochberg applied separately to the ten Figure 2C age comparisons both leave only CDH1 under .05, using either Pearson or Fisher. This is a sensitivity analysis. MutSig2CV had already screened genes using the 80 younger exomes. A ten-test adjustment does not undo that selection. The 29 additional patients included seven without resection and 11 with stage IV disease, versus 13 stage IV among 80 in discovery. Zero TGFBR1 positives in 29 has a two-sided exact 95% upper endpoint of 11.94%. The same 115 older controls enter the exploratory split. This is not independent replication.

Supplementary p. 1 gives TP53 proportions .28 and .44, two-sided size .05 and 80% power. Summing the joint probability of every pair of independent binomial counts rejected by the uncorrected Pearson test gives 69.80% at 109 per group and 70.76% at 109 and 115. A standard normal approximation requires about 140 per group. The original planning command is unavailable. The calculation concerns TP53, not the power for rarer mutations.

## What the exome labels say

Supplementary Figure 3 contains eight marks in seven female columns. Its sex row has 47 women and 33 men. Supplementary Table 9 lists seven TGFBR1-positive patients. Using 7/47 and 0/33 gives Pearson P = .0203 and Fisher P = .0375. I cannot derive the stated .014 for this comparison. Table S6, labeled as whole-exome status, instead gives 7/47 and 1/33 (Pearson .0817, Fisher .1312). See S6 row 18 against S1 EODGC row 17. The two 80-person exome rosters share 79 IDs. S6 row 27 maps to a case marked outside the exome group in S1 row 84. S1 row 40 is absent from S6.

S6 also gives 29 CDH1 and 24 TP53 positives where S9 gives 28 and 23. Different definitions of reportable mutations could resolve this. The discrepancies occur between exome outputs. The separate targeted analysis has its own assay and was never required to produce identical calls.

The six signature fractions add to one within rounding. The YF female versus male rank test gives .00514 on all 80 S6 rows and .00727 on 79 shared rows, near the reported .007. This does not identify the original filter. Within women, the two Figure 7E comparisons give .0790 and .1935. Pooled tests require the corresponding older TCGA fractions.

Figure 6B compares 61 older diffuse with 157 intestinal TCGA tumors. The bar heights, printed 3.3% for diffuse and Supplementary Figure 11A's 0% for intestinal indicate 2 versus 0 for TGFBR1. Pearson gives .02265. With only two positives, the chance both fall in diffuse under fixed margins is C(61,2)/C(218,2) = .07737, also the two-sided Fisher value. The observed zero does not establish specificity. S7 covers 147 diffuse tumors of mixed ages. It is a different denominator.

## What survives in the other figures?

- S4 classifies 58/109 and 37/115 as CDH1-altered using a target call, RNA anomaly, methylation fraction at least .25 or homozygous deletion. All 224 labels match S5. The two-sided Pearson P is .00145. The .0009 printed twice fits the younger female versus male comparison of 40/59 and 18/50.
- S3 shows a three-way tie for the most frequent younger RHOA substitution. R5W, R5Q and Y42C each occur twice. Combining both substitutions at position 5 gives four, consistent with the grouping in Results. The abstract singles out R5W.
- S5 contains 197 E-cadherin grades and 194 nuclear β-catenin measurements. Counting stages I–III gives 41 grade-zero without distant spread, versus 42 in the summary. The adjusted RHOA association in S11 is close. In an additive regression on RHOA and CDH1 status the RHOA P is .01028, or .0193 with HC3 standard errors. This is an association with staining.
- S1 records 88 older array measurements and S4 leaves exactly those other 27 patients without subtypes. The observed CIN comparison is 28/109 versus 26/88. Among those 27, 19 lacked EBV or MSI. Giving these two subtypes priority, plausible extreme older CIN counts are 26 to 45 of 115. The manuscript describes comparison with 115. Supplementary pp. 1 and 4 supply the narrower coverage.
- The Figure 6A grid has 30 CIN marks, two overlapping EBV or MSI. Applying subtype priority leaves 28. The 25 dark stage IV cells still differ from 24 in S1. Only one of 109 joint profiles then fails to match across 11 rows. The matched profiles do not determine identity.
- Figure 6A and Supplementary Figure 8A both label the lower curve CDH1-altered. At month 24 the readings are about 56% and 66%, and at month 49 about 30% and 35%. Near 60 months the supplementary curve falls to zero. Both plots show the same ordering. The journal Figure 6 agrees with the author manuscript. Patient-level risk sets, censoring and any change in analysis population are needed to reconcile the plots. A last step can reflect a very small risk set.

The plotting check samples the embedded images, with axes calibrated separately at ticks. Grid counts use median intensity at cell centers and thresholds 60, 97 and 135 on a 0–255 scale. The survival checks read horizontal runs using color, rejecting off-band labels. A plus sign or colored text can give another candidate. Read the plotted steps rather than treating these as event data. The script gives the calibration coordinates and alternate hits.

## Infection and timing

Supplementary p. 6 reports H. pylori in 53/109 younger samples and no significant associations with mutations or signatures. I found no infection key for individual tumors or a comparable older table. With those margins, 17 through 27 of the 46 CDH1-positive tumors could fall in the 53 positive samples while retaining two-sided Fisher P ≥ .05. The difference between infection groups could then range from −19.7 to +17.0 percentage points. These are examples consistent with the margins, not estimates of the actual overlap or confidence limits.

All seven younger EBV-positive tumors were from men. The 12 younger EBV or MSI cases contained no CDH1 alterations. Excluding those two subtypes changes the younger CDH1 sex comparison from 31/59 versus 15/50 to 31/57 versus 15/40 (Fisher .0205 to .148). This changes the question. Subtype selection can itself introduce bias. The recorded molecular and infection measurements cannot order inflammation, tumor development and the mutations. No incidence comparison between women and men is available.

## Citation trail

[Cordova-Delgado et al., reference 4](https://doi.org/10.21037/jgo-21-780) discuss the 80 exomes and female enrichment. [Mima et al., reference 36](https://doi.org/10.1080/19490976.2023.2269623) include TGFBR1 among significant genes. Recurrence in an exome scan and an age association are different tests. [Lin et al., Table 2](https://auditacademia.org/t/lin-2026-gastric.reuse.pooling/) print 36 twice where 46 gives their own percentage. The trace there recalculates the pooled estimate.

Supplementary p. 3 invokes [Zack’s ISAR correction](https://auditacademia.org/reviews/pmid-24071852/r3l1c7-1/) for copy-number analysis. In a synthetic example with purity 0.5, ploidy 4 and three copies, direct division gives 0.75 and the last printed equality in Zack gives 1.167. The later GDC data checked in that review follow the direct calculation. I found no Cho implementation to compare. No change to Cho's copy-number results follows from the citation alone. This step is separate from targeted mutation counts.

Use `Rscript --vanilla crosscheck.R results.txt` to retest the exported counts, exact conditional comparisons, power and feasible infection overlaps. See [R output](crosscheck-results.txt). R uses the Python extraction for the ten-gene count table and separately entered aggregate cells for the sex comparisons. No protected sequencing files or patient rows are redistributed.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [zcho/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/PMC6863080.1.pdf)
- [zcho/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/PMC6863080.1.xml)
- [zcho/NIHMS1058936-supplement-Table_S1.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S1.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S2.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S3.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S3.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S4.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S4.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S5.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S5.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S6.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S6.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S7.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S7.xlsx)
- [zcho/NIHMS1058936-supplement-1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-1.pdf)
- [zcho/cho-journal.pdf](https://kumel.medlib.dsmc.or.kr/bitstream/2015.oak/41482/1/oak-2018-1029.pdf)
- [zcho/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=25220842,19531677,25583476,25894828,24816255,25079317,24816253,25580355,20066747,20442388,21383288,17117405,22555008,22470475,23839036,25307412,24784840,22608084,23341533,25648022,23264079,16801346,23032617,26405193,18757409,25413277,11992112,25044415,15133493)
- [zhfw5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/PMC12888746.1.xml)
- [hpcr14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.xml)
- [chof2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11442451.1/PMC11442451.1.xml)
- [chof3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11407816.1/PMC11407816.1.xml)
- [chof4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10840796.1/PMC10840796.1.xml)
- [chof5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10730181.1/PMC10730181.1.xml)
- [chof6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9459214.1/PMC9459214.1.xml)
- [zhfw7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12639543.1/PMC12639543.1.xml)
- [hpcr14/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.pdf)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1, Pillow 12.0.0, statsmodels 0.15.0.

```sh
python -I audit.py zcho zhfw5 hpcr14 chof2 chof3 chof4 chof5 chof6 zhfw7
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
