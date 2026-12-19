# Can a shuffle lose a mark?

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
- A rough TCGA calculation gives 19,356 / (316 × 33 × .76) = 2.44 per callable Mb. Reading Figure 2A gives 173.47. Using the same numerator would imply .353 Mb per sample. A unit, filter or denominator difference could explain the scale. The captions alone cannot diagnose a software multiplier. The main TCGA table lists nine significant genes, Figure 2B adds three and p. 1593 also calls PIK3CA significant despite its absence in the plot.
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
