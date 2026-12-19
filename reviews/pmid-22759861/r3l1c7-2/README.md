# The figure says 173.47. The source table says 1.74.

**A test of the units in MuSiC Figure 2A.** The earlier [Audit Academia review](https://auditacademia.org/reviews/pmid-22759861/r3l1c7-1/) compared a plotted rate with a rough estimate from the size and coverage of the TCGA exome. A closer comparison is available. The [TCGA ovarian study](https://doi.org/10.1038/nature10166) identifies its first method as MuSiC and gives background rates by category in [Supplementary Methods S2, Table S2.2a](https://pmc-oa-opendata.s3.amazonaws.com/PMC3163504.1/NIHMS313090-supplement-2.doc).

## Check the units

TCGA gives the overall rate as 1.74 × 10⁻⁶ per base. A megabase contains one million bases. Multiplication gives **1.74 per Mb**. The overall bar in [Dees et al. (2012), p. 1591](https://doi.org/10.1101/gr.134635.111) reads **173.47 per Mb**. One hundred megabases would give 174. Repeat the check across categories.

| Rate | MuSiC bar as labelled | TCGA per Mb | Ratio | Bar divided by 100 |
|---|---:|---:|---:|---:|
| AT transition | 38.038 | 0.386 | 98.54 | 0.38038 |
| AT transversion | 53.785 | 0.538 | 99.97 | 0.53785 |
| CG transition | 63.238 | 0.629 | 100.54 | 0.63238 |
| CG transversion | 132.524 | 1.330 | 99.64 | 1.32524 |
| CpG transition | 471.657 | 4.720 | 99.93 | 4.71657 |
| CpG transversion | 146.183 | 1.470 | 99.44 | 1.46183 |
| Indels | 8.636 | 0.0892 | 96.82 | 0.08636 |
| **Overall** | **173.472** | **1.740** | **99.70** | **1.73472** |

The ratios span 96.82 to 100.54. Every bar falls within 0.82 printed units of 100 times the TCGA rate, on a 0–500 axis. A line through zero fitted across the eight entries has slope 99.85. The overall entry is related to the categories. This comparison is descriptive, with no claim of eight independent replications.

**Interpretation.** A mismatch of roughly two decimal places in Figure 2A is strongly supported. Per 100 Mb is one plausible intended unit. A plotting multiplier could produce the same pattern. The original inputs, transformation and plot command would distinguish them. A unit label cannot establish that a significance calculation used the same multiplier.

The estimate 19,356 / (316 × 33 × .76) = 2.44 per Mb uses all annotated events and rounded coverage. The source methods describe refining background rates by excluding five genes and computing category-specific rates. The observed factor near 100 follows directly from their table, independent of a proposed 72% fraction. Combining the category rates requires the actual opportunities for each category.

## What did the two tests decide?

[TCGA Table S2.3a](https://pmc-oa-opendata.s3.amazonaws.com/PMC3163504.1/NIHMS313090-supplement-2.doc) lists nine rows. The rule requires a convolution false discovery rate below .15 and either Fisher’s combined test or the likelihood ratio test below .15. Eight rows qualify. TTN has convolution FDR .0236, but the other values are 1 and .2257. The footnote explicitly excludes it.

For seven of the eight selections, Fisher alone fails the secondary condition. BRCA1, CSMD3, NF1, CDK12, FAT3, GABRA6 and BRCA2 therefore need both likelihood ratio and convolution under this rule. TP53 passes all three. These dependencies make calibration worth checking. **Table S2.3b also lists all eight plus RB1 under MutSig.** That provides another analysis of the same cohort. It does not supply independent patients or individual-variant causal labels. The 2011 TCGA analysis predates the 2012 software paper and is a source comparison.

I checked the neighbouring plot for evidence of the same scale problem. Figure 2B shows seven genes also in S2.3a with positive printed P values. All 21 bar heights are within .037 units of the corresponding negative base-ten log P values. The median absolute difference is .00358. TP53 has printed zeroes and capped-looking bars. TTN is absent from the figure. Neither was used in the comparison. The close match supports consistency between the reported statistical outputs, without validating the underlying null model.

## Several claims need narrower wording

- **Pathway and function.** Without TP53, MuSiC Table 2 ranks olfactory transduction third at p = 2.61 × 10⁻³² and FDR = 1.23 × 10⁻³⁰. [The TCGA paper, Mutation Analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3163504/), specifically questions a role for GABRA6 and FAT3 given their expression results. Recurrence and functional importance are different questions. [Lawrence et al.](https://pubmed.ncbi.nlm.nih.gov/23770567/) explain why local background differences deserve investigation. These sources do not classify every change in the five named genes as a passenger.
- **The citation.** [Garraway and Lander, p. 19](https://doi.org/10.1016/j.cell.2013.03.002), cite Dees among studies addressing the expected background. They explicitly warn about spurious driver calls and name variation across the genome, across tumours and in sample composition. Their approximate 100/Mb example is no universal maximum.
- **Calibration.** The blue curve gives estimated ratios of plotted fraction to nominal cutoff near 1.81 at .001, 2.15 at .01, 2.20 at .05, 2.24 at .10 and 1.87 at .40. The graph is a raster. The ratios approximate a plateau over part of the curve. If all early rejections were retained, removing 55% of observations would multiply those fractions by 1/.45. The reverse inference is not unique. The [archived statistical code](https://github.com/genome/genome/blob/b44b6c7d2eaabbf0ce5a47b61341a5b3130e7b92/lib/perl/Genome/Model/Tools/Music/Smg.pm.R#L70-L78) assigns 1 to zero-count genes at that stage. The plot’s input list is unknown. A correctly calculated two-tailed probability already accounts for both tails. Sparse counts may hurt the likelihood approximation, but the relative contributions require underlying simulations. The [archived code checks](https://auditacademia.org/t/dees-2012.reuse.music/) document a separate counterexample.
- **Coordinates and lists.** Figure 5 puts the nearest labelled RB1 changes ten positions apart. UBR4 labels 3604, 3609 and 3611 span seven positions. The [public TCGA event table](https://pmc-oa-opendata.s3.amazonaws.com/PMC3163504.1/NIHMS313090-supplement-13.txt) contains two missense and three silent PIK3CA entries. MuSiC p. 1593 calls PIK3CA significant, yet Figure 2B omits it. That discrepancy requires the run-specific ranked list and selection rule. Two missense entries alone cannot settle significance.
- **Timing and susceptibility.** The two RB1-only marks warrant verification. The [pathology review](https://pubmed.ncbi.nlm.nih.gov/26166714/) has no case-level link to those columns. The authors already qualify the idea as speculative. The reconstructed scan in either direction gives 83,382 / 500,000 = .166764 under uniform fixed margins. This is a simulation, and its probability refers to the search. Separately, age at diagnosis among ovarian cases cannot by itself establish susceptibility in the population.

## How to verify

Use Python 3.10 or later. In a scratch copy, run `python -I rate_check.py` for the rate, selection and Figure 2B comparisons using the transcribed inputs. To verify against the originals add `--pdf music.pdf --methods_docx tcs2.docx --supplement Supplemental_Material.docx --calls entries.tsv`. The PDF and Word supplement are the supplied Dees files. The optional checks use PyMuPDF and Pillow. The public TCGA event table above supplies entries.tsv.

The TCGA Methods S2 .doc has SHA-256 `3908dba58faf70aeb17c6ff60fae75c399b06dedc94d24a5e6ab30744a70aa03`. A LibreOffice Writer conversion to .docx preserves tracked changes. Read inserted values and omit deletions. Both versions print the same overall rate. The plotted bar readings use the vector rectangles and the outer numbered grid lines in each panel. Decimal places describe the reconstruction, not measurement precision.

The curve check reads the embedded 463 × 313 image. For cutoff a it uses the nearest row to 237.7 + 36.35 log₁₀(a), then the median x position of blue pixels inside the axes. The corresponding expected rank fraction is 10 raised to −(x − 65.5)/60. The nearby-row range describes sensitivity to raster reading, not a confidence interval.

The checks use published aggregates, display coordinates and public annotations. No raw patient files, downloaded research code or figure copies are included.


---

## Original checks retained from the first review

### Can a shuffle lose a mark?

First review of [Dees et al. (2012)](https://doi.org/10.1101/gr.134635.111), Genome Research 22, 1589–1598. These are one contributor’s observations, open to independent verification and author response.

The paper describes shuffling a binary table while keeping the gene totals and the distribution of sample totals fixed. **A public implementation accepted tables that had lost marks.** I also found a small example where the convolution calculation returns p = .00489 for an outcome with an exact tail of .565. These are tests of the [August 31, 2012 snapshot](https://github.com/genome/genome/tree/b44b6c7d2eaabbf0ce5a47b61341a5b3130e7b92/lib/perl/Genome/Model/Tools/Music). It postdates the article. No version or seed ties it to the analysis that produced the paper.

## What changed on a second run?

Running the same statistical functions on the same inputs and seed reproduced the same totals. A separate comparison changes the acceptance rule. Imagine three samples needing 2, 2 and 1 marks. The available marks are A, A, A, B and C. A valid shuffle has to put one A in each sample. If the first sample gets B and C, the next one can only get A. It needs two distinct labels. The pool is empty for its second choice, and the last choice persists. Reducing the repeated A to a single presence leaves four marks. This happens with probability 2 × (1/5) × (1/4) = 1/10.

In the test version, an unfinished row signals the existing loop to reject the whole arrangement. The loop then uses new random choices until it fills a table. The estimates below use 10,000 accepted draws each and seed 20120831. See [the original output](out-orig.txt), [diagnostic output](out-test.txt) and [the three edits](probe.diff).

| Quantity | Archived function | Reject unfinished tables |
|---|---:|---:|
| Tiny example, changed totals in 1,000 draws | 85 | 0 |
| Figure 3, changed totals in 10,000 draws | 1,625 | 0 |
| RB1 and TP53, at least 297 with exactly one | 142 | 160 |
| EMR3 and FAT3, at least two with both | 285 | 282 |

The resulting RB1 and TP53 estimates are .0142 and .0160. Monte Carlo standard errors are about .0012 and .0013. The estimates share random choices. The difference of .0018 is too small to carry the argument. The reproducible failure is loss of marks. The article gives .0141 and .0333. Numerical proximity cannot identify which code ran. When margins change, an exclusive-or count of at least 297 and an overlap of at most four need no longer be equivalent.

Even a completed sequential draw need not give every table the same probability. With sample totals 2, 1, 1 and gene totals A = 2, B = 1, C = 1, there are five labelled tables. One starts BC. The sequential probability of starting BC is 2 × (1/4) × (1/3) = 1/6. A uniform draw would give 1/5. The paper specifies fixed totals without explicitly selecting uniform sampling.

## What does 297 count?

Figure 3 has 316 columns. Independent dark and light readings of the PDF agree for all 3,792 positions. Four columns have both RB1 and TP53 marks, 295 have TP53 alone, two have RB1 alone and 15 have neither. Two of the last three nonempty columns without TP53 contain RB1. The remaining one has LRRC7. Positions refer only to the printed column order.

With only the two gene totals fixed, four or fewer overlaps has hypergeometric probability .03602. A different null gives every labelled binary matrix with all displayed margins the same probability. The column sizes 0 through 4 occur 14, 200, 85, 15 and 2 times. Under this null the expected overlap is 5.8264.

| Search | Observed minimum pair tail | Chance of reaching it anywhere in that search |
|---|---:|---:|
| Fewer overlaps, 66 pairs | .008240, RB1 and TP53 | .041694 exact |
| More overlaps, 66 pairs | .026655, EMR3 and FAT3 | .466644 simulated |
| Either direction, 132 comparisons | .008240 | .166764 simulated |

[pairs.py](pairs.py) counts ways to place each gene among columns with equal remaining capacities. Choosing k of h such columns carries weight C(h,k). The two focal genes are placed first for their overlap distribution. Every pair gives the same total count of labelled tables. Only pairs containing TP53 can attain the observed exclusion cutoff. Counting tables where all avoid the cutoff gives the exact complement. See [all 66 pairs](pairs.csv).

[sample.py](sample.py) draws the TP53 placement class with probability proportional to its exact completion count. Within each class it shuffles the remaining gene labels into slots and rejects within-sample duplicates. Each admissible matrix has the same number of slot orders within that class. Filling each class quota separately preserves its weight. Among 500,000 independent draws, 83,382 reached the either-direction cutoff (SE .00053). The exclusion-only estimate .041258 agrees with the exact probability within two simulation standard errors. See [outputs and seed](simulation.json). The search conditions on the selected genes. It gives no posterior probability of a mechanism.

[All sensitivity cases](sensitivity.csv) retain the published columns and add marks hypothetically. One mark can lower the pair tail to .00283 or raise it to .11313. [TCGA](https://doi.org/10.1038/nature10166) reports TP53 mutations in 303 of 316 samples including manual review. MuSiC displays 299 qualifying columns. If the first set were a superset, there would be 2,380 ways to add four marks. With neither RB1-only column affected the tail is .00282 or .00819, with one it is .05801 or .11288, and with both it is 1. The counts do not identify a superset or an incorrect call. [Vang et al.](https://pubmed.ncbi.nlm.nih.gov/26166714/) re-reviewed a selected series. No sample linkage permits dropping either column.

## Can a common outcome receive a very small P value?

[ct.py](ct.py) enumerates the 2,187 possible vectors for seven independent Binomial(2, .3333) counts. For the score on page 1595 the inclusive tail sums all vector probabilities no larger than the observed vector’s probability. In one category, counts 0 and 1 have probabilities .44448889 and .44442222. Their negative natural logs are .810830 and .810980. The code puts them in the same .001-wide bin. It then scores the combined mass .88891111. The observed threshold still uses individual masses. Merging changes which outcomes clear the threshold even though the total probability remains one.

| Ones, rest zero | Number of vectors | True probability of the group | Archived P | Exact inclusive P |
|---|---:|---:|---:|---:|
| 5 | 21 | .071932 | .004892 | .660790 |
| 6 | 7 | .023974 | .004892 | .588859 |
| 7 | 1 | .003424 | .004892 | .564885 |

These 29 outcomes alone occur with probability .09933, a lower bound on rejection at .01 under this constructed null. All have more observed counts than the expected 4.6662. The diagnostic edit skips compression on this tiny support and includes numerical ties. It agrees with exact rational arithmetic in [ct.csv](ct.csv). An uncompressed calculation can be impractical for large inputs. This edit is a test, unsuitable for general use.

For a second arithmetic check, let each category have one million trials, rate .9999 × 10⁻⁶ and one observation. The archived function gives .046799. Write a and b for the binomial masses at 0 and 1. Here a exceeds b slightly and any vector including a 2 or higher is less probable than the all-ones vector. The exact tail is 1 − (a + b)⁷ + b⁷ = .884150. Both examples deliberately stress nearly coincident scores. They give no estimate of how often real data trigger this issue.

The printed likelihood ratio also counts deficits. One observation instead of five expected in each of seven categories with one million trials gives 33.468, or p ≈ .0000217 by the printed seven-degree reference. The tested implementation’s default low-rate rule returns 1 for that example. This addresses the concern for that input.

## What the documents support

- [Supplemental Figure 1](plot.csv) has an expected rank fraction of about 11.9% for likelihood ratio, 2.15% for convolution and .012% for Fisher’s combination at observed p = .01. At .05 the readings are about 55%, 11% and .11%. To check, find the median coloured pixel at y = 165 or 190 and compute 10 raised to −(x − 65.5)/60. The file gives two-pixel horizontal shifts and the envelope of the adjacent rows. At .01 that envelope for convolution is 1.88%–2.46%. These are image sensitivities. Discrete tests can be conservative. The caption uses six categories, the article seven. Filtering and plotting choices remain unknown. Plotted fractions cannot identify false discoveries among the twelve genes.
- [Table 2](pathways.csv) has three discrepancies with the text. Fitting a Benjamini–Hochberg calculation over hypothetical family sizes 25 through 500, with the 25 visible ranks and reverse running minima, favours 141. All 25 adjusted values without TP53 then agree within 1% relative error. This internal check cannot validate upstream tests. Database restrictions might mark a different analysis. The paper discloses the analysis with and without TP53.
- The previous review used a rough comparison, now superseded by the direct table above. The rough TCGA calculation gives 19,356 / (316 × 33 × .76) = 2.44 per callable Mb. Reading Figure 2A gives 173.47. Using the same numerator would imply .353 Mb per sample. A unit, filter or denominator difference could explain the scale. The captions alone cannot diagnose a software multiplier. The main TCGA table lists nine significant genes, Figure 2B adds three and p. 1593 also calls PIK3CA significant despite its absence in the plot.
- Figure 4 labels two groups somatic. The reported mean difference is 9.1 years among cases. Figure 5 labels the closest RB1 pair ten positions apart. See checks 7.8–7.11. The 384 component sums in Supplemental Table 1 hold. A domain’s nonsynonymous fraction and its count per covered base answer different questions. Neither a name like olfactory transduction nor a 75% fraction establishes that a hit is a passenger.
- [Lawrence et al.](https://pubmed.ncbi.nlm.nih.gov/23770567/) give a reason to examine local background heterogeneity. MuSiC accounts for coverage and several mutation categories and allows subgroups. The demonstration gives no individual-variant ground truth, serial tissue observations, infection measurements or inflammatory histories that distinguish initiation from later selection.

## Downstream scope

[citations.csv](citations.csv) is a purposive trace. On 19 December 2026 I queried Europe PMC with CITES:22759861_MED AND IN_EPMC:Y, adding MuSiC and either “convolution test” (28 results) or “mutation relation test”, “mutational relation test” or “mutation relation analysis” (3 results). I chose examples covering different decisions and added the earlier Garraway and Lander review. The six citations establish use or discussion. They do not establish identical code, a propagated error, or the prevalence of either. The highest-priority follow-ups are to check the thresholds and versions in Wagner and the retained matrices in Parry.

## Reproduction

Use a scratch copy with LF line endings and Python 3.10. Tested with PyMuPDF 1.25.1, python-docx 1.1.2, Pillow 12.0.0, NumPy 1.26.4 and SciPy 1.15.3. The files and hashes are in review.json. The sources and patient data are absent from this contribution. The article and supplement are needed for extraction. All figure-derived working matrices stay in the scratch folder.

~~~text
python -I extract.py music.pdf Supplemental_Material.docx
python -I tables.py music.pdf Supplemental_Material.docx
python -I pairs.py
python -I sample.py
python -I ct.py
~~~

The separate R checks load only the specified statistical functions. An initial exploratory check used those functions locally outside the repository sandbox. Both reported versions completed under the repository sandbox. [environment.txt](environment.txt) records hashes, runtime, image and commands. For independent verification, review the pinned sources and use the project’s isolated procedure with permission. From a scratch folder named music beside the repository, prepare.py retrieves and hash-checks both pinned files and stages only the six probe inputs. Keep the original sources out of the repository.

~~~text
python -I prepare.py
node ../open-record/tools/run-sandbox.mjs --dir probe --image rocker/r-base:4.5.2 --record env-orig.txt -- Rscript --vanilla snapshot.R orig 10000
node ../open-record/tools/run-sandbox.mjs --dir probe --image rocker/r-base:4.5.2 --record env-test.txt -- Rscript --vanilla snapshot.R test 10000
~~~

The R harness uses the same positive rows, descending row sizes, binary collapse, acceptance test and inclusive comparison as the archived function. It counts the two highlighted comparisons directly. It does not recreate an author command line or analyse sequencing files. Access to all original null values, plots, retained calls, software version and denominators would permit a stronger conclusion.
