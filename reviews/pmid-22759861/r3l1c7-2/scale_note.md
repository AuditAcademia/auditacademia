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
