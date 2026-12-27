# Giang’s bacterial counts imply minus two tumors in one group. The network points to a different count.

Intratumoral Bacterial Profiles, Bacterial Co-Detection Patterns, and Molecular Alterations in Colorectal Cancer and Colorectal Polyps: A Vietnamese Cohort Study
[PMID 42943564](https://pubmed.ncbi.nlm.nih.gov/42943564/)

## A group cannot contain minus two people

Table 4 reports 69 cancers positive for the eae-positive E. coli marker. In Table 5 the samples can have more than one of the other three markers. Count those overlaps once each. Subtract the three pairs from 69, add back the three triple counts and subtract the four-marker count once.

**69 − 59 − 52 − 52 + 43 + 43 + 42 − 36 = −2.**

There is a second way to see the conflict. Each tumor with two detected markers contributes one pair, each with three contributes three and each with four contributes six. Table 6 requires 31 + 3 × 48 + 6 × 36 = 391. The six pair rows add to 397. The counts of individual markers and triples agree. Both checks work on all 109 polyps.

| Tumors by number of markers | None | One | Two | Three | Four |
| --- | ---: | ---: | ---: | ---: | ---: |
| Implied by Tables 4 and 5 | 25 | 3 | 37 | 48 | 36 |
| Printed in Table 6 | 19 | 15 | 31 | 48 | 36 |
| If 59 changes to 53 | 19 | 15 | 31 | 48 | 36 |

Inclusion and exclusion on all 16 marker patterns leaves exactly one single-count repair. It changes the ETBF and E. coli overlap from 59 to 53. This is a reconstruction. It is possible that the model inputs were already correct.

## What the drawing can settle

The printed pair gives a correlation of .294. With the six pair tests corrected together, that predicts a fifth link in the cancer group. Figure 4 shows four. At 53, the coefficient becomes .116 and the extra edge disappears. The four retained correlations give mean .371. All published polyp edges and their mean also reproduce.

To let several rows be wrong, I considered all 462 allocations of the six excess counts across the six pairs. Exactly 288 keep all 16 counts nonnegative and match Table 6. I also let counts rise or fall without a distance limit, while holding fixed the individual markers, four triples, all-four count, Table 6 and the four printed cancer edge coefficients. Each printed coefficient fixes one pair count. Only seven full tables remain. Two have the exact plotted pattern after six Pearson tests, four after six Fisher tests, each with Benjamini–Hochberg correction.

| Pair with the E. coli marker | Crude odds ratio as printed | Crude odds ratio after the single change |
| --- | ---: | ---: |
| ETBF | 9.55 | 8.04 |
| A. muciniphila | 9.20 | 9.20 |
| F. nucleatum | 7.81 | 7.81 |

All seven tables put A. muciniphila first among the six pairs before accounting for demographic and site differences. The abstract ranks **adjusted** odds ratios. The adjusted order cannot be recovered without the joint covariates. The 10.64 estimate may already come from a different count.

The within-group network tests ask whether each marker pair is associated within each group. To ask whether the associations differ, I conditioned on the two margins in each group and total overlap across both groups. Under equal odds ratios the common odds term cancels. For F. nucleatum with A. muciniphila, the within-group odds ratios are 6.23 in cancers and 1.38 in polyps. The two-sided exact probability is .00763, or .0458 after adjustment across six pairs in all seven tables. This exploratory comparison assumes independent specimens. It does not establish cooperation between organisms.

## What survives

ETBF and the E. coli marker are more frequent in the cancer specimens. In the one-row reconstruction the model containing all four marker indicators gives odds ratios 4.56 and 5.78. Both remain positive associations across all 288 minimum-change tables. These fits lack age, sex and site. Separate stratification checks using every allocation consistent with the sex margins or with the three site margins also preserve each direction. No calculation reconstructs all confounders jointly.

The 36 cancers and zero polyps with all four markers yield a very large, imprecise estimate. A saturated, unadjusted Firth model gives 110.44 against the zero-marker category. This makes the published adjusted value of 112 credible in scale. No molecular result reaches the authors’ corrected threshold. The ETBF quantity result by KRAS status moves from .037 to .444.

## How narrow could those intervals be?

Tables 7 and 8 describe binary detection comparisons. Consider ordinary independent observations, an intercept, unweighted maximum likelihood and model-based Wald intervals. With a binary predictor and groups of size n₀ and n₁, each record contributes at most 1/4 in logistic weight. After accounting for an intercept the information is at most n₀n₁ / [4(n₀+n₁)]. Additional nuisance covariates cannot raise that upper bound. The log odds ratio therefore has standard error at least 2√(1/n₀ + 1/n₁).

For a binary response with m positive out of n, the fitted probabilities sum to m by the intercept equation. Their logistic weights sum to at most m(n−m)/n by concavity. The weighted variance of a binary predictor is at most 1/4. This gives the same lower bound using the outcome margins.

| Row | Minimum standard error | Largest implied standard error allowing rounding |
| --- | ---: | ---: |
| T stage, 10 against 139 | .655 | .411 across four intervals |
| N stage, 15 against up to 134 | .545 | .314 across four intervals |
| E. coli and KRAS exon 2, even at perfect balance in 149 | .328 | .223 |

For the last interval, even widening 0.70–1.66 to 0.695–1.665 gives log(1.665/0.695)/(2 × 1.96) = .223. The most favorable binary split needs at least 323 independent observations for that precision. An ordinal predictor instead of the labeled split could produce a different answer for stage. Other possibilities include a different unit, weighting, non-Wald limits or a penalized method. The authors mention Firth estimation for separation. The bound is specific to the stated ordinary model assumptions. Request the original calls and covariance output.

## Who supplied the comparison tissue?

The Methods exclude epithelial dysplasia. Table 2 calls 91 of 109 polyps adenomatous. [Conventional adenomas are dysplastic](https://pmc.ncbi.nlm.nih.gov/articles/PMC6986966/). Clarify the diagnostic category and grade before removing anyone. Among those 91 the two differences must stay in the same direction given the totals. Among just the other 18, 13 ETBF positives or 9 E. coli marker positives would reverse the corresponding raw comparison. Each allocation is possible separately.

An [earlier report from the same hospital](https://doi.org/10.56535/jmpm.v50i2.1034) matches both group sizes and six molecular percentages. Its abstract gives a different recruitment window. I checked the earlier article through its journal text and retained the Crossref summary locally. The patient overlap remains unknown. The comparison with [Xia](https://doi.org/10.3389/fcimb.2025.1525609) also involves different reference groups. Neither paper establishes that bacterial DNA was inside cancer cells, that inflammation came first or that the measured genetic changes initiated disease.

The [R cross-check](crosscheck.R) uses an independently entered 16 by 16 incidence matrix, exact linear inversion and grouped logistic regression. Compare [R results](crosscheck-results.txt) and [Python results](results.txt). The supplement contains three technical tables. I checked the scope of the summaries and did not reconstruct laboratory procedures or infer patient data from standards.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [ietc1/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC13707697.1/PMC13707697.1.pdf)
- [ietc1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13707697.1/PMC13707697.1.xml)
- [ietc1/microorganisms-14-02325-s001.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC13707697.1/microorganisms-14-02325-s001.zip)
- [ietc1/earlycross.json](https://api.crossref.org/works/10.56535/jmpm.v50i2.1034)
- [metaet/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/PMC11926129.1.xml)
- [metaet/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/PMC11926129.1.pdf)
- [ietc1/nci.html](https://www.cancer.gov/types/colorectal/hp/colon-treatment-pdq)
- [gifr/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6986966.1/PMC6986966.1.xml)
- [ietc1/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=42417444,35090673,36302024,29564037,38273425,38124735,32106218,33579932,27821805,29642940,29214046,31631858,21946539,38422896,40297307,38200234,33536501,38942229,36703031,42246276,42327767,39391251,40559883,40125515,38281542,38030613,38471458,39506107,39644909,40394001,42212696,39548531,37794172,39327582,39340753,38195689,39802896,38726597)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1.

```sh
python -I audit.py ietc1 metaet gifr
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
