# Can a group average tell us which tumor a lymph node came from?

[Fu et al., Cell 185 (2022), 1356–1372.e13](https://doi.org/10.1016/j.cell.2022.02.027) · [Review](review.json) · [Later uses](trace.md)

The mouse interventions support a contribution to metastatic burden in these models. There is also evidence of a bacterial signal in human tissue. The part that needs a different comparison is the proposed route from a particular person's tumor to their lymph node.

## Match the samples before interpreting the heatmap

| Human material | Load, Figure 7A | Profiles, Figure S7L | Public human records |
|---|---:|---:|---:|
| Adjacent breast | 6 | 5 | 5 |
| Breast tumor | 11 | 8 | 8 |
| Involved node | 4 | 3 | 3 |
| Total | 21 | 16 | 16 |

Table S7 lists 11 people. The authors describe a biomass screen on p. e4, followed by a 1,000 usable read threshold for human sequencing on p. e6. Different numbers at these stages are plausible. A sample ledger would explain which observations were retained. Raw read counts in an archive cannot substitute for counts after quality filtering.

The [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA681060/) has 180 runs. The scripts match the run, BioSample and library fields between ENA and NCBI, two views of the same records. The human isolation source and alias groups give 5, 8 and 3. These are specimen counts. There is no verified donor map in that comparison.

Here is a check independent of the archive labels. From S7L, take the heights of 20 colored segments in each of 20 columns including four environmental background controls (EBCs). Normalize each column, average within group, remove Unassigned, then rescale to 100%. Figure 7C splits Alistipes out of the residual category. Compare the other 18 named genera in each of four bars. All 72 comparisons agree within 0.006 percentage points in both PDF readers. See [bars](results/bars.csv) and [stages](results/stages.csv).

**Now reassign the nodes.** Suppose all three came from distinct donors represented by the eight tumors. There are 8 × 7 × 6 = 336 possible assignments before adding any outside information. Page e7 averages each group before calculating the distance D and then the similarity 1/(1 + D). The list of tumors and the list of nodes stay fixed. Every assignment produces the same inputs, even the assignment with the worst match. Figure 7F is separately labeled as supervised. Neither display tests whether a node is closer to its own primary than to somebody else's.

### A check using only the printed proportions

For two profiles, add the absolute differences between their proportions and divide by two. Zero means identical shares and one means no overlap. These are collapsed categories. This audit cannot recover the authors' phylogenetic UniFrac distances from the bars.

| What gets compared with the three nodes | To tumors | To adjacent breast | To EBC |
|---|---:|---:|---:|
| First average within group | 0.437 | 0.511 | 0.297 |
| First calculate each pair, then average | 0.627 | 0.589 | 0.372 |
| First average, omitting Unassigned | 0.418 | 0.476 | 0.295 |
| First compare pairs, omitting Unassigned | 0.611 | 0.549 | 0.368 |

The tumor and adjacent ordering changes. Removing both Unassigned and Other also changes the comparison of means. Differences can cancel in an average profile. Among the [336 hypothetical matches](results/linkage.csv), mean paired distances range from 0.358 to 0.835. These extremes are mathematical possibilities, not estimates of real matches. Two nodes have an environmental profile as their nearest displayed comparator. Proportions discard load. These comparisons cannot identify contamination or a direction of travel. See [all distance checks](results/distances.csv).

The [load checks](results/quantity.csv) support the tissue signal. Enumerating ranks against the nine EBC values gives two-sided p around 0.00040 for normal breast, below 0.0001 for tumor and 0.0028 for nodes. The additional unpaired normal–tumor comparison gives about 0.098–0.122 when shifting one group by ±0.01 PDF point to stress a near tie. The printed comparisons are against background.

## What if no blank contains a particular taxon?

Page e7 describes using the observed occurrence frequency in negative controls as the probability in a binomial test. Taken literally, zero occurrences give probability zero. The chance of at least one hit is then 1 − (1 − 0)¹⁶ = 0. Even one hit passes the stated p < 0.05 filter. This treats an estimate from a finite control sample as known with certainty.

As a check, suppose a background feature has an equal, independent 10% chance of detection in every specimen and blank. With k blanks the probability of **zero in the blanks and at least one in 16 tissues** is 0.9ᵏ × (1 − 0.9¹⁶). This one event alone gives the following probabilities under that example.

| Possible control count | Probability of that event | Tissue hits needed for one-sided Fisher p < 0.05 with zero in controls |
|---|---:|---:|
| 4 displayed EBC profiles | 53.45% | 10 of 16 |
| 11 EBC aliases in the project | 25.57% | 6 of 16 |
| 11 EBC plus 5 no-template aliases | 15.10% | 5 of 16 |

With one hit in 16 and none in four, Fisher gives 16/20 = 0.80. The table illustrates uncertainty in the blank rate. It is **not an estimate of the study's contamination rate**. The project spans multiple experiments. The actual controls, pooling, tail, smoothing and other screens for this step are unknown. Nothing here establishes that either named genus passed because of this issue. The prefilter presence table and exact decisions could settle that. See [all hit counts](results/blank_check.csv).

## Two versions of the same named comparison

Page 1367 cites Figure 7H and Table S5 together. S5's tab refers to Figure 7F. Read the plotted height as −log10(p) and compare it with the unadjusted PValue column.

| Genus | S5 logFC | Plot log2 fold change | S5 p | Plot p | Plot p divided by S5 p |
|---|---:|---:|---:|---:|---:|
| Enterococcus | −8.395 | +8.468 | 0.00004778 | 0.001282 | 26.8 |
| Streptococcus | −5.863 | +5.650 | 0.001362 | 0.01331 | 9.8 |

A different reference group can explain opposite signs. It cannot explain these p-values from the same two-sided test. The first table value needs a height of 4.321 on an axis whose top labeled tick is 3. These differences exceed drawing imprecision. The required evidence is the two fitted contrasts, sample sets, all rows before display filtering and plotting instructions.

* [Table reconstruction](results/fdr.csv) — Tables S1, S2 and S5 list 32, 58 and 9 rows. Treating them as leading p-values and completing families of 132, 122 and 138 with ones reproduces all reported Benjamini–Hochberg values. A truncated list does not uniquely identify the missing rows.
* [Plot reconstruction](results/volcano.csv) — 84 markers excluding three legend examples, with 5 red, 9 green and 70 gray. If those 84 alone are the family, BH at 25% recovers exactly the 14 colored markers. The two [named results](results/named.csv) survive by either display at the paper's threshold. At 5% S5 retains one and the conditional plot reconstruction retains none. Shifting all heights by ±0.2 PDF point preserves those counts.
* [Concentration](results/concentration.csv) — one tumor supplies 82.7% of the summed Streptococcus proportions and three supply 99.5% of the Enterococcus sum. These are contributions to the plotted mean, neither read counts nor patient prevalence.
* [Diversity](results/diversity.csv) — for Figure 7D only the visual rank order is used. From lowest to highest the tumor comparison reads six tumor, three normal, two tumor, two normal. All three nodes are below the five normals. The numbers in the script encode these ranks. Exact unpaired two-sided rank sums give 0.0451 and 0.0357. Holm adjustment across these two gives 0.0714 each. At most five and three fully matched pairs give minimum two-sided sign-flip probabilities 2/32 and 2/8. A partly paired analysis needs the identifiers.

## Which mouse findings hold up?

Figure 3F gives [mean counts](results/lung.csv) near 67.83, 8.23, 20.50 and 21.38 in plot order. The last two ratios to control, expressed as control divided by group, are 3.31 and 3.17. The largest control has about 484 lesions. Leave it out as an influence check and the ratios fall to 2.58 and 2.48. Keep it in the main comparison. All three comparisons remain below 0.027 after Holm adjustment within panel using two-sided asymptotic Mann–Whitney tests with tie and continuity corrections. In 3G the analogous adjusted probabilities are about 0.091. These are separate, exploratory test families.

* [Weights](results/weights.csv) — the broad arm has lighter tumors. Two selective arms have similar means to control, with intervals wide enough to allow changes exceeding two grams in one or both directions. Figure 3D and F have different numbers of unique marker centers. Overlap or endpoint-specific cohorts could explain this.
* [Small groups](results/small_groups.csv) — in 3J the lung contrast has p ≈ 0.018 with a pooled t test, 0.020 with an exact rank test and 0.062 with Welch's test. Enumerated rank tests use the doubled smaller inclusive tail.
* [Correlations](results/correlations.csv) — in 3E the recovered R² values are 0.314 and 0.567. Removing one point at a time gives maximum p of 0.124 and 0.007 respectively. Of 14 [sorted counts](results/margins.csv), 13 coincide. The remaining counts are 68 and 109. The sorted rows do not pair animals. Different sets of mice would resolve the apparent mismatch.
* In Figure 4G the units change. 17/34 clusters versus 3/206 individual cells gives a ratio of 34.33 per scored object. A cluster offers multiple chances of a positive signal. Under a toy model with independent cells at 3/206 each, 1 − (203/206)ⁿ reaches one half near 47 cells. The assumed size and independence are unverified. The contrast cannot give a per-cell effect without cluster sizes and mouse-level counts.
* Table S3 has 100 distinct entries in groups of 4, 30, 55 and 11. All 120 [S4 pathway counts](results/pathway_check.csv) match both listed memberships. Every raw p-value matches the inclusive hypergeometric upper tail. This checks the arithmetic given the reported lists. S6 has 18 complete rows. S7 has 11 distinct entries with median age 52.

## Reproduction

Use the files identified by SHA-256 and source URL in [review.json](review.json). Place the 44-page PDF in an input directory as `article.pdf` and the seven publisher workbooks in number order as `s1.xlsx` through `s7.xlsx`. Use the metadata URLs under materials with filenames `PRJNA681060.tsv`, `PRJNA681060.csv`, `bios0.xml` and `bios90.xml`. Live registry exports may change bytes over time. No sequence reads or patient records need to be distributed with this report.

From an empty output directory run these commands with the respective paths to the scripts and inputs.

```
python -I /path/to/audit.py /path/to/inputs
python -I /path/to/crosscheck.py /path/to/inputs
```

Python 3.10.11, PyMuPDF 1.25.1, NumPy 1.26.4, SciPy 1.15.3, openpyxl 3.1.5 and pdfplumber 0.11.4. The first script writes 18 CSV files and uses the PDF coordinates, including separate scales above and below each break. Reprinting or rasterizing the article may invalidate these coordinates. The second script checks selected figures using a different PDF reader and checks enrichment by integer combinations. This is one review with independent calculation paths. Neither script runs the study software. The audit checks reported measurements and assumptions, without rebuilding the underlying sequencing or reclassifying images.
