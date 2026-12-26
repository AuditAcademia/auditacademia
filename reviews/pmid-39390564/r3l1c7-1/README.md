# How many distinct cancers carry the proposed markers?

Mutational analysis differentiating sporadic carcinomas from colitis-associated colorectal carcinomas
[PMID 39390564](https://pubmed.ncbi.nlm.nih.gov/39390564/)

The paper uses CAC for cancer associated with colitis and sCRC for sporadic colorectal cancer. It compares 38 and 26 cases. A further 29 samples come from controls. The supplemental flowchart is the single image in the DOCX. Its diagnostic boxes show the 93 retained participants even though the chart also shows 96 sequenced. The Methods locate the three exclusions in the colitis control group.

## Count people once

The proposed panel has four CAC variants with published counts 5, 2, 2, 2. Between five and eleven distinct cancers can supply those calls. The sporadic counts 4, 3, 3, 2, 2 can cover four to fourteen cancers. For example, all of the smaller groups could fit inside the largest, or all groups could be disjoint. The simple bounds therefore give 9 to 25 people. The authors recommend a group of markers. Classifying everyone from G12D alone is included only as an illustration of what that single marker misses.

The script goes further. It constructs possible aggregate counts of gene profiles by cancer type, sex, morphology and bacterial test status. A listed variant requires its parent gene to be altered. MET is outside the eight plotted genes. Even keeping the two colitis-associated TP53 variants in separate people, the integer constraints admit both extremes. The script checks every returned count against the integer constraints. The calculation identifies logical possibilities, not actual patients or a confidence interval.

The tables cannot all use one eight-gene endpoint. Table 3 would leave four colitis-associated cancers with no mutation, while the subset of 35 in Table 4 already has six. The calculation retains the printed individual gene mutation counts, uses the group size of 21 for conventional SMAD4, and allows the Table 3 combined column to include other genes. It uses the sex and bacterial totals for the eight-gene union. This is one possible reconciliation. It does not determine which definition was used.

## Rebuild the figures and tests

The script reads the embedded charts on PDF pages 5 and 6. From the bar outlines and tick spacing it rounds to integer counts with the fixed denominators. The log includes top coordinates, counts and pixel residuals. All four repeated series in Figure 3 agree and the sex sums give Figure 2. Figure 4 is a manual transcription of the seven printed KRAS categories. The labels sum to 11 in each class.

For two by two tables the script sums fixed-margin probabilities at most as large as the observed probability, with an independent SciPy check. It also gives the uncorrected Pearson approximation, contingency coefficient and the observed-direction one-sided probability for comparison with the reported values. The one-sided result is diagnostic only. Exact binomial intervals describe same-sample fractions and omit selection uncertainty.

The seven-category calculation weights each allocation by its number of label assignments, totaling 705,432. It compares three orderings of the same sample space. One uses table probability, one the Pearson statistic and one the smallest two-sided Fisher P across seven variants. Holm adjustment is a separate sensitivity analysis, also applied to the eight gene comparisons and the 32 contrasts in Figure 3. These choices do not adjust for every earlier decision in selecting 50 genes or the variants.

## What the bacterial comparison tests

After fixing the margins within each stratum, convolution of the hypergeometric weights gives the null distribution for the sum of exposed cases with a variant. Fixing this sum as well cancels a common odds ratio and permits an exact test for interaction. Exchanging the two stratifiers gives the same interaction result for every gene. Mantel–Haenszel estimates accompany exact probability-ordered P values. The exact common-odds intervals use equal tails. The two tail conventions can disagree near 0.05.

The extra sex sensitivity calculation assumes the rounded coefficients refer to the 35 and 26 cases in Table 4 and are contingency coefficients paired with uncorrected Pearson probabilities. Only one pair of sex margins per class matches. The script varies the unknown overlap within those margins gene by gene. It then discards the two correlations and bounds the probabilities over a wider set of allocations, which need not all be feasible across genes at once. The printed inf denotes a zero denominator in a sparse table. It cannot establish the size of a population effect. Neither exercise recovers an individual record. No adjusted P is a clinical decision rule.

The last checks use the earlier cohort, Tong’s Table 2 and the cited Takeda workbook. The two ClinVar files document the coding and protein labels independently of the arithmetic. They do not identify which alteration was actually observed.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [t7/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11465924.1/PMC11465924.1.pdf)
- [t7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11465924.1/PMC11465924.1.xml)
- [t7/12964_2024_1856_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11465924.1/12964_2024_1856_MOESM1_ESM.docx)
- [kras/crc-23-0179-s01.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s01.xlsx)
- [kras/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/PMC10530411.1.xml)
- [spor/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4049792.1/PMC4049792.1.xml)
- [drprev/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10356651.1/PMC10356651.1.xml)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1, openpyxl 3.1.5.

```sh
python -I audit.py t7 kras spor drprev
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
