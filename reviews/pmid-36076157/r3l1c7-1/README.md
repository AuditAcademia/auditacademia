# One responder in Table 2, six in the microbiome plots. Five patients had stable disease.

Gastrointestinal microbiota profile and clinical correlations in advanced EGFR-WT and EGFR-mutant non-small cell lung cancer
[PMID 36076157](https://pubmed.ncbi.nlm.nih.gov/36076157/)

A chemotherapy patient with stable disease belongs to the responder group in the Methods definition and Figures S3–S4. In Table 2 that patient does not count toward objective response. The supplement helpfully defines both outcomes. The clinical regression and the microbial comparisons answer different questions.

## Three ways to count

Read Supplemental Table 1. The two columns have one and ten partial responses, five and four stable cases and seven and one progressions. There are no complete responses. Counting only shrinkage in both groups gives two-sided Fisher P = 0.00208. Counting disease control in both gives P = 0.01077. The mixed rule gives P = 0.445. This exercise compares the groups under different endpoints. It does not supply a new test of whether the microbiome predicts response.

The script reads the three article tables and the Word table, recalculates all 17 categorical comparisons in Table 1 and checks every binary predictor in Table 2. A likelihood-ratio test gives P = 0.000745 for objective response by cohort, consistent with the printed 0.0007. The Wald P is 0.00689. Test choice matters. The supplement-use row has a separate inconsistency. With 3 responders among 4 users, the only non-user count through 24 that gives all four displayed estimates by ordinary crude logistic regression and conventional rounding is 8/23. This is a numerical match only.

## A model identified by the margins

Higher albumin was present in 4/13 wild-type and 12/15 mutant patients. There were 1 and 10 objective responses, 10 among the 16 patients with higher albumin. If the sole wild-type response was in the high group, 9 mutant responses were high. Otherwise 10 were high. These exhaust the compatible tables. The main-effects logistic likelihood for the coefficients depends on the same response totals in both. I fit an intercept, albumin and cohort indicator. This independent sensitivity model is simpler than the authors' other covariates. It does not estimate a causal effect.

Under random allocation of responses within cohorts, the count in the higher albumin group has a distribution given by the sum of two independent hypergeometrics. Of 13 × C(15,10) = 39,039 assignments, 3,498 have at least ten such responses. Probability ordering gives the same P as this upper tail. The doubled smaller tail is 0.1792. The script gives both conventions and inverts the conditional distribution.

Similarly, sex by cohort totals identify the design cross-product for a Shannon regression with sex and cohort. The two reported sex means and SDs supply the total and sum of squares. The mutant mean gives the remaining cross-product. The calculation varies the summaries by half a final printed digit. Its conservative bound applies to this two-predictor fit only.

## What is visible in the figures

The code reads the native images from the article PDF and supplement DOCX. Labels and axis ticks are transcribed in the script. The Shannon checks use 56 points at two visits, 28 points by response and 13 by toxicity. Color thresholds and a two-pixel rank check assess precision. Numeric suffixes on corresponding plots are assumed to identify the same published samples. Different preprocessing or a changed ID key could account for a mismatch.

Supplemental Figure 3 shows 28 stacked bars. I sampled central strips and classified each pixel row by the nearest legend color. These estimates have roughly half a percentage point per pixel. The bar shifts, pooled averages, Figures 1, 2, 4, 6 and S2, and the population and sample sizes are in the output. Thin segments are especially uncertain.

For the three largest phyla I tried every way to put 5 of 13 and 7 of 15 bars in the lower toxicity groups. I measured fit to Figure 4 means alone and then also to the printed spreads treated as population SDs, with one and two percentage point tolerances. For each compatible allocation I recalculated rank tests and a Bray–Curtis comparison on the eight pictured categories. The latter compares within-group sums of squared distances over all allocations. The rank calculation allows ties. A separate bound allows each bar to move by 1.05 points with tie-free ranks. It holds the initially selected set of allocations fixed.

These checks use rounded, grouped data. They cannot reproduce the full distance matrix, the class-level LEfSe tests or the clinical grade assignments. In Figure 5c I measured vertical spread on the second plotted axis only. For two observations separated by a range R the minimum sum of squared deviations is R²/2. For a set contained in an interval of width R the variance with divisor n is at most R²/4. Overlap and two-dimensional projection limit this check.

## Where the claim went

Guardamagna et al. (2024), Table 2 and the paragraph citing Saifon as reference 63, use different strengths of language about Actinobacteria. The last five bars of Figure S3B are the only nonresponders. Four were stable. Only one patient progressed. Even the largest visible fraction in that category is small next to Proteobacteria in every candidate.

Compare Gong et al. reference 22 and Table 2 with Böhm et al. reference 23 and Table 1 for the treatment setting of the adverse-event signal. The former discusses inhibitor safety. The latter preserves the distinction between chemotherapy and inhibitor cohorts.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [lungwt/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9454126.1/PMC9454126.1.pdf)
- [lungwt/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9454126.1/PMC9454126.1.xml)
- [lungwt/12885_2022_10050_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC9454126.1/12885_2022_10050_MOESM1_ESM.docx)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1, Pillow 12.0.0, scipy 1.15.3, numpy 1.26.4.

```sh
python -I audit.py lungwt
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
