# One colorectal study’s odds ratio flips from 0.41 to 2.43 when the groups are restored.

Clinicopathological and prognostic significance of Fusobacterium nucleatum infection in colorectal cancer: a meta-analysis
[PMID 33613745](https://pubmed.ncbi.nlm.nih.gov/33613745/)

## Which patients are in each column?

Look at Supplementary Figure S1A, then [reference 7, Table 1](https://pubmed.ncbi.nlm.nih.gov/26311717/). Here is the complete location comparison after combining low and negative results. Three of 1,069 people lack a location.

| Bacterial group | Colon | Rectosigmoid or rectum | Total |
| --- | ---: | ---: | ---: |
| High | 59 | 7 | 66 |
| Low or negative | 776 | 224 | 1,000 |
| Total | 835 | 231 | 1,066 |

The forest uses 776/835 and 224/231. These give the odds of **low or negative** in colon versus rectum. Transposing a table alone would keep the odds ratio. Choosing the other event reverses it. In the stated high versus other direction, 59 × 224 / (7 × 776) = 2.433. An intentional low-versus-high contrast would need to be reversed before pooling with the other direction.

The printed 11-study summary is 1.26 (0.91–1.75). Restore this contrast and keep the random model to get 1.45 (1.08–1.94). Following the paper’s switch below I² of 50% gives 1.35 (1.12–1.64). Both are diagnostics. Some authors compare colon with rectum, others right with left.

For a separate analysis I used the eight identifiable right or proximal comparisons. References 7 and 11 include the transverse colon with the proximal group. References 12, 13, 14, 17, 19 and 21 supply right or proximal counts. I excluded the colon/rectum comparisons in 16 and 18 and could not check the boundary in 15. The resulting OR is 1.67 (1.14–2.44) in 2,801 entries. The point estimate ranges from 1.52 to 1.84 in eight single omissions. A modified Hartung–Knapp interval using the larger of 1 and the residual scale gives 1.004–2.780. Site definitions, assay cutoffs and clinical settings still vary. Reference 25 draws from the same two US cohorts as 7. Replacing 7 with 25 gives 1.68 (1.14–2.46). I never count both.

## A borderline result with two errors in opposite directions

| KRAS high group denominator | Odds ratio | 95% CI | Two-sided Wald P |
| --- | ---: | ---: | ---: |
| Chen 24 and Oh 207 as printed | 1.2721 | 1.0030–1.6135 | .0472 |
| Only Chen set to 25 | 1.2638 | 0.9966–1.6025 | .0533 |
| Only Oh set to 204 | 1.2834 | 1.0117–1.6282 | .0398 |
| Both source counts | 1.2750 | 1.0052–1.6170 | .0452 |

The source rows give 14 mutant plus 11 wild type and 67 plus 137. The pooled numerator never changes. After both changes, the random model gives 1.29 (0.95–1.75). The subset labeled qPCR in Table 1 drops the Japanese digital-PCR study. That gives 1.19 (0.93–1.52). The Results text includes KRAS in its sensitivity claim. Table 4 contains no such row. Its method labels also differ from those in Table 1. These are sensitivity analyses. I found no basis for choosing just the correction that takes P above .05.

## What the surviving numbers measure

* All 11 main binary effects and all three log hazard pools reproduce at display precision. I used Mantel–Haenszel pooling, its variance for log odds, heterogeneity centered on the fixed estimate and inverse-variance weights with DerSimonian–Laird moments for the random rows. S2A uses risk ratios. No correction applies to the all-event N-stage row because it contributes no contrast. For omissions I reapply the reported 50% rule to binary comparisons and keep fixed inverse variance for survival. Holm and small-series t intervals are additional checks.
* Table 1 adds to 3,544. Results reports 3,690. The abstract gives 3,626. Counting source sizes for five conspicuous discrepancies gives a further diagnostic sum, 3,643. These are study entries with different outcome availability. None establishes unique enrollment. The 2,942 TNM entries differ from 3,758 in Table 2. Oh’s row matches G3/G4. Removing it leaves 1.21 (0.95–1.54). A node-positive substitution is only a proxy.
* The Brazilian MLH1 input counts protein presence. Restricting to the two methylation studies gives 2.23 (0.37–13.64). Reversing the protein row would still combine different measurements. The high BRAF group totals 19 in the source’s cells despite an 18-person heading. S2E matches PIK3CA. S2A’s MSI-high RR is 2.53. The OR is 3.74.
* The six survival, site and stage rows of Table 4 are checked against every subset of the stated size. This gives 421 candidate fits. Its overall survival row matches six qPCR studies, including the heterogeneity P. No five match the ratio and interval. For T stage, using Yan’s source denominator 93 instead of 92 recovers the reported 2,249 and effect. For TNM, both a fixed inverse-variance fit and a random fit match the rounded effect, interval and P. Method identity is unresolved.

## Which survival outcome?

Figure 2B contains the three cancer-specific studies, including Mima. Figure 2C contains the five disease-free studies. The text and Figure 3 put those endpoints in the other order. I projected log hazard ratios and standard errors onto the funnel axes. At a 40-dark-pixel threshold within 3–7.5 pixels of the predicted centers, the text assignment finds 17/17 circles. Swapping the last two sets finds 0/8. Numeric values come from Figure 2. Both figures are checks on labeling, not independent survival cohorts.

Mima alone receives 58% of overall survival weight. For an ordinary unweighted binary Cox model with no ties or Breslow handling, the score gives Σpᵢ = d₁ at the fitted coefficient. Here pᵢ is the model probability of the event in the high group at each failure time. Information is at most Σpᵢ(1−pᵢ) ≤ d₁d₀/(d₁+d₀). Adjusting for other fitted coefficients cannot increase the efficient information above this bound. The 35 and 543 deaths imply SE ≥ 0.1744. Combining all detectable tumors gives SE ≥ 0.1299. Neither reaches the plotted 0.1048. Digitized curves, different coding or different data need separate checks. This diagnostic does not identify the procedure used.

The overall estimate remains above one after replacing four rows with published adjusted effects. Mima compares high with negative, de Carvalho compares positive with negative, and models adjust differently. The replacement exercise measures sensitivity. No single common adjusted effect is established.

## How far the trace goes

I used the main article and its full two-page supplement. For the six KRAS studies I checked original tables for five, plus the Japanese dissertation table corresponding to the Yamaoka series. I compared additional clinical cells, outcomes, abstracts and cited claims. Sun’s separate image tables, the Lee paper beyond its abstract, every original enrollment log and the authors’ RevMan and digitization projects were unavailable to me. There are 34 references and 32 distinct reference PMIDs. Nosho appears twice and Sun has no PMID in the bibliography.

The later Wang and Huang discussions read KRAS differently. Neither interpretation supplies a temporal test. A treatment-response claim requires a response outcome and a defined comparison. The publication’s tumor and survival summaries cannot establish the order of bacterial detection, tissue inflammation, mutation and growth.

For a separate base R calculation run `Rscript --vanilla crosscheck.R` and compare [crosscheck-results.txt](crosscheck-results.txt). It includes the stratified association test as a cross-check. The table above uses the log odds Wald test.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [fnprog/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.pdf)
- [fnprog/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.xml)
- [fnprog/jcav12p1583s1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/jcav12p1583s1.pdf)
- [mima/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4769120.1/PMC4769120.1.xml)
- [sam54/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/PMC6489238.1.xml)
- [fnps12/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6778531.1/PMC6778531.1.xml)
- [fnps14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6344805.1/PMC6344805.1.xml)
- [fnps16/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5216788.1/PMC5216788.1.xml)
- [fnps18/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5652912.1/PMC5652912.1.xml)
- [sam37/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5458249.1/PMC5458249.1.xml)
- [sam48/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6727361.1/PMC6727361.1.xml)
- [fnh25/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5543402.1/PMC5543402.1.xml)
- [fnpdown13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9672069.1/PMC9672069.1.xml)
- [fnpdown9/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11064510.1/PMC11064510.1.xml)
- [fnpdown7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11545387.1/PMC11545387.1.xml)
- [fnpdown2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13413474.1/PMC13413474.1.xml)
- [fnps11/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6775385.1/PMC6775385.1.pdf)
- [mima47/bpgtables.html](https://bpgweb.azurewebsites.net/1007-9327/tables/v22/i2/557.htm)
- [fnprog/sun.html](https://tcr.amegroups.org/article/view/10094/8643)
- [fnprog/yam-thesis.pdf](https://petit.lib.yamaguchi-u.ac.jp/28155/files/159396)
- [fnprog/lee-pub.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=30062471,28823057&retmode=xml)
- [fnprog/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=30140036,30620402,24629338,27976528,22009990,29170280,26311717,31035942,19621072,17555582,31574832,31367996,26811607,30586952,27323816,28823057,29081665,28423670,30062471,31555583,26811607,31915144,32017196,27811909,31903123,22040113,23954158,26031544,23045248,31617076,30228205,28753429,28031175)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, statsmodels 0.15.0, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1, Pillow 12.0.0.

```sh
python -I audit.py fnprog mima sam54 fnps11 fnps12 mima47 fnps14 fnps16 fnps18 sam37 sam48 fnpdown13 fnpdown9 fnpdown7 fnpdown2 fnh25
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
