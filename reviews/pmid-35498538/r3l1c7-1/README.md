# Five genes a later review called more common in younger patients were less common in Zhou’s data

Somatic Alteration Characteristics of Early-Onset Gastric Cancer
[PMID 35498538](https://pubmed.ncbi.nlm.nih.gov/35498538/)

[Zhou et al.](https://doi.org/10.1155/2022/1498053) correctly identify the direction of the genetic differences in §3.3. The reversal is in [Gómez-Valenzuela et al., p. 2, reference 9](https://www.spandidos-publications.com/10.3892/or.2025.8931/download#page=2). The six genes in that sentence break down as follows.

| Mutation | Under 45 / 308 | 45 or older / 1,380 | Sex-adjusted odds ratio for younger patients |
| --- | ---: | ---: | ---: |
| PIK3CA | 24 | 155 | 0.60 |
| NOTCH1 | 9 | 99 | 0.45 |
| ERBB4 | 10 | 121 | 0.37 |
| CDH1 | 95 | 164 | 2.60 |
| ATM | 11 | 102 | 0.49 |
| APC | 7 | 131 | 0.23 |

Only CDH1 was more common among younger patients. In a separate analysis, FGFR2 copy gains occurred in 25/308 versus 61/1,380. [Castillo et al., reference 32](https://doi.org/10.1002/cam4.72154) give the right direction for both findings, but elsewhere assign Zhou a clinical comparison at age 30. Zhou split at 45 and explicitly lacked clinical outcomes for that comparison.

## Reading the figure as data

Figure 5 contains 1,688 background tiles per row. Their midpoints locate the columns. The coloured rectangles mark the positive cells. I read the two upper tracks from rendered strips and the sex and alteration tracks from the drawing paths. Three renderings at different scales agreed with the paths in all 50,580 interior alteration cells. The black borders cover both outside columns in the rendered figure. I used the vector fills underneath. This recovered all 56 counts in S2 and all 28 adjusted odds ratios in S3. The right two columns of S2 give 662/1,380 as 45.0% for 20q. It is 48.0%. Five grey subtype cells lack a legend entry. Counting them as stable reconciles S1. No subject-level file is redistributed.

**The adjustment hides variation.** CDH1 appeared in 41/146 younger and 77/1,022 older men, compared with 54/162 and 87/358 women. The odds ratios are 4.79 and 1.56. The ratio of those odds ratios is 3.08 (95% CI 1.70–5.56). The Wald interaction P is .000193, or .0058 with a Bonferroni adjustment across the 30 visible rows. Absolute gaps are 20.55 and 9.03 percentage points. Their difference gives P = .046 before adjustment and .071 after omitting explicitly synonymous calls. These are exploratory comparisons in selected rows, sensitive to scale. They do not establish an underlying sex-specific mechanism.

## What happened to the ages?

The count on each Figure 3 bar divided by its height in PDF points is proportional to that age group's size. Calibrating each panel separately to 308 gives 308, 363, 537 and 480. Every estimate is within 0.09 of an integer. They sum to 1,688 and reproduce the younger and older totals in Figure 5.

| Gene | Counts in ascending age bands | Printed P | Pearson P for any difference | Ordered score P |
| --- | --- | ---: | ---: | ---: |
| TP53 | 175, 180, 320, 310 | .083 | .000188 | .00101 |
| ARID1A | 64, 82, 75, 80 | .30 | .00393 | .0147 |
| CDH1 | 95, 74, 60, 30 | .042 | 6.30 × 10⁻²² | 2.53 × 10⁻²³ |

The count-based tests use independent patients and no sex adjustment. All three Pearson tests survive Holm correction across these three comparisons. Only CDH1 moves steadily. The two-group, sex-adjusted analyses for TP53 and ARID1A give .963 and .285. Four bands and two groups ask different questions.

One possible reconstruction ranks the four percentages, giving equal weight to every band. It matches the printed P values only with an upper tail for TP53, two tails for ARID1A and a lower tail for CDH1. Exact two-sided permutation of four ranks cannot give less than 2/24. The paper specifies Cuzick tests for mutation burden and chromosome instability only. There is no evidence about the commands used for the gene plots. The archived function worked as expected.

## The definition of a mutation matters

The earlier [Zhang series](https://doi.org/10.1002/cam4.3765) lists 249 CDH1-positive tumors. Zhou has 259 after excluding 15 patients for missing age. Ten CDH1 cells are labelled synonymous. Omitting those gives 249. Across all 13 genes, I compared frequencies of anonymous 13-bit patterns, counting 178 samples absent from the earlier mutation workbook as zero for this exercise. The minimum number of binary alterations needed to reconcile the two collections after 15 free exclusions falls from 193 to 10. This comparison tests definitions and assumes the cohorts overlap as described in §2.4. It cannot identify particular patients or assign a cause to the residual differences.

A Benjamini–Hochberg calculation using 27 mutation, 12 gain and 37 arm tests, filling unseen P values with 1, closely matches S3. Alternative test families are possible. With 27 fixed mutation tests, removing cells labelled synonymous and requiring over 5% in one group reduces 11 highlighted mutation genes to four. With just the ten remaining eligible visible genes, seven pass. Multiple-mutation cells remain as drawn. This is a sensitivity analysis. Only the complete test file can resolve how many genes would pass a new screen.

## Independent checks

Run `Rscript --vanilla crosscheck.R results.txt` (R 4.6.1 here). The R code reads only the aggregate CELL rows, re-estimates the logistic models with profile likelihood intervals and independently checks Figure 3 and the interaction models. Compare [the R results](crosscheck-results.txt).

For the optional archived routine check, review [the pinned file](https://raw.githubusercontent.com/cran/PMCMRplus/8dbd0b4487e1191e9852d10fc728b2d746463867/R/cuzickTest.R) and [contrast.R](contrast.R) first. Place both files in a separate z-sandbox directory under their original names. Verify the hashes in review.json. With owner permission and an existing local image, from the repository run `node tools/run-sandbox.mjs --dir z-sandbox --image rocker/r-base:4.5.2 -- Rscript --vanilla contrast.R`. The network-isolated run is in [sandbox.txt](sandbox.txt).

The final 15 XML inputs are the accessible full texts from an 18-item Europe PMC citation search. The script indexes direct reference links. I checked the wording in context. The reference batch covers 24 of the original paper's 28 entries. The original patient file, unrounded purity, clinical outcomes and authors' scripts were unavailable.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [hpcr14/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.pdf)
- [hpcr14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.xml)
- [hpcr14/1498053.f1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/1498053.f1.docx)
- [hpplus/CAM4-10-2461-s001.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/CAM4-10-2461-s001.xlsx)
- [hpplus/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/PMC7982637.1.xml)
- [hpcr14/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=25220842,30944675,26808342,31576989,32451690,31937281,21424881,20601685,12824425,23315928,19192297,16471317,33751865,30561423,31988231,23398157,30568591,29589180,28522256,33048355,30355943,32934314,25752270,23674196)
- [hpcr14/DESCRIPTION](https://raw.githubusercontent.com/cran/PMCMRplus/8dbd0b4487e1191e9852d10fc728b2d746463867/DESCRIPTION)
- [zhfw8/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12199296.1/PMC12199296.1.pdf)
- [zhfw1/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC13428078.1/PMC13428078.1.pdf)
- [zhfw1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13428078.1/PMC13428078.1.xml)
- [zhfw2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13331280.1/PMC13331280.1.xml)
- [zhfw3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13171771.1/PMC13171771.1.xml)
- [zhfw4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13000511.1/PMC13000511.1.xml)
- [zhfw5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/PMC12888746.1.xml)
- [zhfw6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12860133.1/PMC12860133.1.xml)
- [zhfw7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12639543.1/PMC12639543.1.xml)
- [zhfw8/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12199296.1/PMC12199296.1.xml)
- [zhfw9/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12141012.1/PMC12141012.1.xml)
- [zhfw10/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11880774.1/PMC11880774.1.xml)
- [zhfw11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10807659.1/PMC10807659.1.xml)
- [zhfw12/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10527682.1/PMC10527682.1.xml)
- [zhfw13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10266247.1/PMC10266247.1.xml)
- [zhfw14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10091464.1/PMC10091464.1.xml)
- [zhfw15/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10410166.1/PMC10410166.1.xml)

Tested with Python 3.10.11, openpyxl 3.1.5, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1.

```sh
python -I audit.py hpcr14 hpplus zhfw1 zhfw2 zhfw3 zhfw4 zhfw5 zhfw6 zhfw7 zhfw8 zhfw9 zhfw10 zhfw11 zhfw12 zhfw13 zhfw14 zhfw15
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
