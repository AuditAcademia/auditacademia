# The abstract puts all 13 Pseudomonas detections in EGFR-mutant cases. Table 6 puts 12 in wild type.

A real-world evidence of sputum microbiota alterations and their association with oncogenomic changes and response to targeted therapies in patients with lung cancer
[PMID 41618144](https://pubmed.ncbi.nlm.nih.gov/41618144/)

Read page 1 alongside Table 6. A literal claim of exclusive detection among EGFR-mutant cases needs a zero in the wild-type column. There are 12 positives there for Pseudomonas and 41 for Candida. Both columns contain positives even if the headings were swapped. The text in the main Results and the opening Discussion supports the printed headings.

## A check on the direction

There are 13 Pseudomonas positives among 408 patients. Under random placement conditional on the margins, the weight for x positives in wild type is C(217,x) × C(191,13−x). Sum every weight no larger than the weight at x = 12 and divide by C(408,13). The two-sided probability is 0.003699. I checked it using both integer arithmetic and SciPy. Across all 15 comparisons in Table 6, a Benjamini–Hochberg adjustment of two-sided Fisher values gives 0.02774 for this row. Holm gives 0.05178. Candida with high mutation burden passes both adjustments. Candida with EGFR passes neither. Those distinctions concern inference. No adjustment changes which column contains more detections.

The two organisms can occur together. Between 41 and 53 distinct wild-type patients tested positive for at least one. Adding the counts and calling them 53 patients would assume no overlap. Zhao et al. repeat exclusivity on page 14 with a direct citation to Li, reference 52. They also repeat the chromosome 11 emphasis on page 6. The script identifies the pages from the later PDF.

## Which group sizes generated the statistics?

Figure 1 gives 105 patients in the sequencing analysis. Table 3 prints 45 positive and 60 negative. Every percentage in its 25 gene rows agrees with those headings. Only eight printed P values match any of Pearson, continuity-corrected Pearson or two-sided Fisher at those sizes.

Keeping every numerator fixed, I tried all 217,470 integer denominator pairs that fit the counts and total at most 724. I scored each by matches to three decimals under Yates correction. A unique pair, 46 and 60, reproduces all 23 rows below EGFR. An uncorrected Pearson test also reproduces the TP53 row on that pair. The EGFR value remains unresolved. The 106-person total conflicts with the stated 105. This is an inference about the numbers. I cannot identify which records were used.

Four further comparisons help distinguish what changed.

- Table 6 supplies 24 people with high tumor mutation burden out of 105. Only 17/46 and 7/59 reproduce both reported rates at their displayed precision. Pearson P = 0.00238 agrees with the printed 0.002.
- Table 3 gives 57 people with TP53 alterations. Table 6 gives 56. Reclassifying one wild-type record into the altered group moves the Klebsiella Fisher P from 0.04865 to 0.01860 or 0.08155 depending on its test result. That sensitivity is conditional on one common cohort.
- The validation group of 316 has four possible integer tables at the printed EGFR rates of 32.2% and 44.7%. Only 47/146 and 76/170 also give P = 0.023 among the three tests. All four give the same direction as the first comparison.
- Even the largest of the four mutation totals plus the first 50 gives 184. Table 6 has 191. Subsetting the two reported cohorts alone cannot do this under a common definition. Inclusion of different variants or other patients would change the calculation.

## A bound on the adjusted model

Table 4 presents an adjusted odds ratio of 1.600 with 95% limits 1.029 and 2.488. Its implied Wald standard error on the log scale is at most 0.22541 allowing rounding. Suppose this was an ordinary unweighted logistic regression with independent observations, intercept, binary exposure, model-based uncertainty and the complete stage-two data. The score equations force the fitted probabilities to sum to the observed successes in each group. In a group of size n with a successes, the total information weight Σp(1−p) is at most a(n−a)/n by concavity. Allowing additional nuisance coefficients cannot increase the adjusted information at those fitted weights. Thus the standard error is at least the square root of the sum of reciprocals of the four observed cell counts. For the P-matching table that gives 0.23489. Each alternative gives a larger bound.

A pooled population, a different analysis sample or a different uncertainty calculation could resolve this. The paper does not identify Table 4's population clearly enough to claim the adjusted result is wrong. The four Wald P values themselves agree with the reported intervals.

## When four genes occur together

Table 5 lists 12 events on chromosome 11. The Results specify three people. The continuity-corrected comparison of 12/53 versus 0/28 yields 0.01643. The table entries actually sum to 54 and 26, so the event denominators themselves need explanation. For people, under the same null of exchangeability the probability that all three carriers are in the positive group is C(45,3)/C(105,3) or C(46,3)/C(106,3). Both equal the respective two-sided Fisher P values, 0.07570 and 0.07869. Pearson without continuity correction gives 0.0424 or 0.0448 with very small expected counts. Evidence for any amplified gene, 17/46 versus 11/60, survives a separate exact comparison at 0.04487. Each question has its own unit and uncertainty.

## What the figures show

I transcribed Figure 1 totals, Figure 2 labels, the Figure 3 gene names and the Figure 4 risk counts and axes. The script extracts the original pixels from the PDF. In Figure 3 it tests possible column counts by matching every interior vertical edge within three pixels. Only 57 negative and 46 positive columns satisfy this check between 35 and 70. A plotted column may differ from a unique analyzed patient. For 2,575 grid cells, the nearest legend color to a five-by-five pixel median gives the same assignments at four diagonal offsets of four pixels.

Of 39 gene-by-group totals comparable with Table 3, 37 agree. The positive panel has 33 TP53 cells and 19 EGFR cells versus 32 and 16. Dropping the single TP53 amplification yields 32. Dropping all four EGFR amplifications yields 15. A tile can hide a second call. The negative panel also displays an EGFR amplification in a column with a TP53 call despite the exclusivity wording for these amplifications and the empty entry in Table 5. It shows four MYC amplifications where Table 5 lists three. An alteration key and common selection rule are needed.

The bar scales use 165.2 and 145.4 pixels per mutation per Mb, from printed ticks. Blue minus red above 77 identifies the central reading. Moving five pixels left or right and using cutoffs of 50, 77 and 105 gives nine measurements per group. Across all 81 combinations the positive group has higher bars. Their ratio of means ranges from 1.36 to 1.58. The reported clinical means have a ratio of 2.33. The bars and clinical endpoint could use different inputs, definitions and denominators.

The survival check reads colors at 12, 24, 48 and 60 months, allowing 2.8 horizontal pixels. It estimates endpoints at three color thresholds. The longest trace runs to about 176 months, well beyond the 72.5 months from the earliest sputum test to paper acceptance. An earlier diagnosis or treatment start could account for that span. It raises a timing question if patients were grouped by a later test. These readings do not reconstruct events, censoring or adjusted hazards.

## Isolated tool check

I retrieved the [Bioconductor source archive](https://bioconductor.org/packages/3.9/bioc/src/contrib/Archive/GenVisR/GenVisR_1.16.0.tar.gz) for the exact named release. The lowercase waterfall function in R/deprecated.R describes its default burden as a rough estimate and counts input rows before gene filtering. Its default denominator is 44.1 Mb. It assigns all records except Silent to the nonsynonymous bin. In one synthetic sample, adding four records without any specified amino acid substitution moved the bin from one to five. The control remained at one. See [the hypothesis and restricted test](fix.md), [stock output](stock.txt), [filtered output](filtered.txt) and [environment](environment.txt). The test covers this function path only. Neither the historical function call nor a change to a clinical result is established.

For a repeat with approval to run the isolated diagnostic, place the archive next to this folder, use a trusted local image and run from the repository root. The preparation step only reads the pinned archive and writes the test inputs. Run the extracted R expressions only inside the sandbox.

```sh
python -I reviews/pmid-41618144/r3l1c7-1/prepare.py reviews/pmid-41618144/GenVisR_1.16.0.tar.gz lisandbox
node tools/run-sandbox.mjs --dir lisandbox --image rocker/r-base:4.5.2 -- Rscript --vanilla stock.R
node tools/run-sandbox.mjs --dir lisandbox --image rocker/r-base:4.5.2 -- Rscript --vanilla filtered.R
```

The stand-alone statistical analysis below needs only the two articles and the original XML. The [Genome Variation Map page](https://ngdc.cncb.ac.cn/gvm/getProjectDetail?project=GVM001223) lists 105 samples and controlled access. I used the public metadata only.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [lw4/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12934093.1/PMC12934093.1.pdf)
- [lw4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12934093.1/PMC12934093.1.xml)
- [lw4/acr.pdf](https://pdf.elspublishing.com/paper/journal/open/ACR/2026/acr20260009.pdf)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1, Pillow 12.0.0, scipy 1.15.3, numpy 1.26.4.

```sh
python -I audit.py lw4
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
