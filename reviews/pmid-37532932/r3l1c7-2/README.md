# Four cGAMP readings appear twice. Only one set fits the graph.

cGAS–STING drives ageing-related inflammation and neurodegeneration
[PMID 37532932](https://pubmed.ncbi.nlm.nih.gov/37532932/)

## Where the second cGAMP bar comes from

Extended Data 8c shows a biochemical increase in each of two cell types. The four fibroblast values appear again in the second block of the data file. The graph labels that second series splenocytes, the sheet says lymph node T cells and the genetic labels disagree. The repeated values fit only the fibroblast graph.

| cGAMP (pg/mg protein) | Grey | Pink |
| --- | ---: | ---: |
| Both source blocks in MOESM20 | 419.375 | 2,255.015 |
| Fibroblast graph, approximate | 414 | 2,249 |
| Splenocyte graph, approximate | 616 | 6,106 |

Calibrate the two axes separately on PDF page 21. The highest ticks are 3,000 and 15,000. The second pink bar stays near 6,050–6,163 allowing two extra pixels around its detected edge. The caption reports n = 2. Digitization cannot replace the missing records or establish which labels are correct.

## What repeats in the expression measurements

NoFake + Astra6.3 pointed out the matches in Figure 1a and Extended Data 2a and 2f. I verified them against the serialized decimal cells. Each profile has one 1 fixed by normalization. Three other values per pair agree exactly. Normalized ratios alone cannot establish whether raw samples were duplicated. Rounding, shared inputs and spreadsheet errors are possible. The five pairs are separate from the cGAMP discrepancy.

| Sheet and pair | Positions across conditions | Nominal P in the supplied data | Sensitivity only |
| --- | --- | --- | --- |
| 1a CXCL10 #1 and IFI44 #1 | C/I/O/U in rows 12 and 13 | .04228 and .00845 | Omit #1 in each separately, .06817 and .02692 |
| 1a IFI44 #2 and #3 | D/J/P/V and E/K/Q/W, row 13 | .00845 | Count one, .02342. Also omit #1, .07550 |
| 2a CCL2 across bleomycin and abemaciclib | D/H/L/P row 11 and C/F/I/L row 24 | .000657 and .00297 | Omit matching entry separately, .00859 and .00439 |
| 2a replicative senescence CXCL10 #3 and #4 | E/I/M/Q and F/J/N/R, row 39 | .00612 | Count one, .02277 |
| 2f IL8 #2 and CXCL10 #2 | D/G/J/M in rows 10 and 12 | IL8 .13726 and .08439, CXCL10 .05390 and .00225 | Omit #2 separately. IL8 .32848 and .07980. CXCL10 first test undefined and second .02675 |

The paired ratio tests use a two-sided one-sample t test of the log ratios against zero. The unit comparator comes from the figure definitions. The Figure 1a sheet heading says control DMSO but the irradiated DMSO values are all 1, consistent with the article. In Extended Data 2a the abemaciclib columns I and L have the same treatment label despite different roles in the graph. In 2f the first CXCL10 comparison already excludes a marked outlier. Removing another pair leaves one, too few to estimate variance.

In 1a the CXCL10 geometric ratio falls from .323 to .293 when #1 is omitted. The point estimate moves further below 1 while the test becomes less precise. Four of six one-pair omissions put P above .05. IFI44 remains below .05 on every single omission. These calculations test sensitivity. Retain all entries unless the original records justify a change.

## How far the scan reaches

Run `python -I duplicates.py sources` with the article, all 19 workbooks and review.json next to the script. Add `--all-ties` to show the full figure-cell match index and candidate windows. The complete audit runs this check automatically without the long index.

- Checked all 102 sheets. Scanned the two inventories for repeated rows, the differential-expression tables for repeated five-number results regardless of gene name, and the eight marker lists for repeated names within each list. All 17,422 five-number rows are distinct.
- Two names repeat in the Microglia list. A simple list average would weight each of those names 2/29 instead of 1/27. The [version file](https://github.com/satijalab/seurat/blob/0fe083fec4f39d9201d56d3c8f763435ae0cf3a3/DESCRIPTION) matches the reported version. The [standard scoring path](https://github.com/satijalab/seurat/blob/0fe083fec4f39d9201d56d3c8f763435ae0cf3a3/R/utilities.R#L203-L248) takes a set intersection. This was a static check of a public snapshot. The authors’ exact code was unavailable.
- Across 4,232 numeric cells in the figure files, compared exact values, whole numeric lines and disjoint ordered runs of three or four cells at every constant spacing along either axis. Required three distinct numbers other than zero and one in a run. Overlapping windows from a single block give multiple hits. Whole-number ties in the body-weight and chemistry sheets and shared maze rows do not establish new independent measurements.
- Also compared contiguous blocks of six positive numbers with at least four distinct values after rescaling. The largest ratio between blocks had to be within 0.5% of the smallest. This exploratory screen can miss permutations, irregular gaps, shorter blocks or transformed matches.
- Re-expressing the older kidney Cxcl10, Ccl5 and Tnf rows in 4a relative to each vehicle mean recovers all 48 corresponding 1d entries at six decimal places. The same operation on Isg15, Irf7, Ifi44 and Gbp2 in 4g recovers all 48 corresponding 4h entries. Count these results once. The separate Cxcl9 row in 1d still supports a reduction, treated/vehicle .316, P = .00279. Its sample sizes and young-control ratios preclude a simple rescaling of the disputed 4a row.
- A single matching value need not reflect the same sample. I tested selected ties in 1d/e, 3e, 4k, Extended Data 4b/h and 8i. For 4k and liver Il1b and Gbp2, all individual omissions are supplied. The 4k anti-TNF comparison moves from .03315 to .05572 or .04849 when one or the other 30.6862372 is omitted. The tie involves the aged and anti-IFNAR arms. All four groups contribute to Tukey’s pooled variance. No exclusion of a mouse is warranted on this evidence alone.
- Nominal P values are specific to the stated tests, including Tukey adjustment within individual families. Exploring many deletions is not a new confirmatory analysis. None of the five expression pairs supplies a correction to the maze observations.

## What remains of the maze comparison

The treated mutants averaged 61.28 seconds to find the platform. Untreated mutants averaged 73.66 seconds. The question is how much precision the experiment bought with five treated mice.

## Follow the same mice down the page

In Extended Data 10e the source sheet identifies the columns as mice. Read I9:S12 and T9:X12 in MOESM21. There are four times for each animal, one per day. The paper describes an improvement in learning. An ordinary two-factor analysis with interaction using 64 daily entries has 56 error degrees of freedom. It reproduces P = .0272. It does not model the dependence between observations from one animal. The original Prism file was unavailable.

Average each column first. The pooled two-sample test uses 14 error degrees of freedom and gives P = .1533. The 95% interval for treatment minus control is −29.97 to +5.21 seconds. Welch gives .1127. Of 4,368 possible assignments of five treated labels to sixteen intact mice, 674 give at least as large an absolute gap. This is a sensitivity test under exchangeability. The reporting summary describes random assignment while the Methods say there was none.

The observed daily gaps are +0.31, −28.36, −18.59 and −2.88 seconds. A transient difference merits consideration. The centered trajectory permutation test gives 237/4,368. A day-by-group test assuming sphericity gives P = .0629. The average and change analyses answer distinct questions. No single exploratory test settles the effect.

## Positive controls and limitations

The aged cohort in Figure 1h shows a 17.72-second mean advantage under treatment. Figure 4h shows a 23.64-second disadvantage of the untreated mutants relative to wild types. Both comparisons survive the same change of unit. All 68 values from 4h agree with 10e to its printed precision. The authors disclose this reuse.

The two prior comparisons also help interpret [Izquierdo’s commentary](https://doi.org/10.1186/s13024-023-00666-9). Its paragraph on the genetic model repeats the treatment interpretation. [Passarella et al.](https://doi.org/10.3389/fnagi.2024.1429005) cite a different biochemical finding and report measurements of their own.

## Other checks

- In MOESM16, compare Ext. Fig. 4a C14:N15 with 4g C12:N13. All 23 numeric entries agree for two different genes in different organs. The extra slot contains an outlier label versus a blank. The 26-month values can also be expressed on the 4h scale, as shown above. The source of the kidney numbers remains unresolved.
- In MOESM20, columns G and I in 8j match for all ten endpoints. Counting the profile once is a sensitivity analysis. The two columns might reflect a reporting error, and the displayed numbers alone cannot identify animals.
- The authors report seven donor exclusions. Ratios assigned to missing donors in early.py are hypothetical. No assumption is made that all seven lacked a response.
- Tables 3–6 and the plotted coordinates are checked separately from the GEO matrices. The latter reproduce quality filtering but do not recover the final cell labels. The whole-library IFN-list summary is descriptive and sensitive to the mix of cells. It is neither the reported cluster analysis nor an independent replication.
- The calculations are targeted checks of published data. They cannot verify tissue identity, every image, the original analysis files, or the biological origin of the reported effects. Tests outside the paper’s stated families are exploratory. None of these discrepancies establishes misconduct.

## Files and scope

Use the exact filenames in the source list. The inputs used by audit.py are article.pdf, all 21 numbered supplements and GSE234422_RAW.tar. Keep the archive intact. The other public materials support the manuscript and citation checks. No original images or study data are redistributed.

For the main result alone run `python -I maze.py sources` with source workbooks 9, 12, 16 and 21. For the full check use the command below. The independent scripts use animal-level, day-level and image measurements. The optional second-renderer branch of check_tables.py is outside the default run.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [sources/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/PMC10412454.1.pdf)
- [sources/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/PMC10412454.1.xml)
- [sources/41586_2023_6373_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM1_ESM.pdf)
- [sources/41586_2023_6373_MOESM2_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM2_ESM.pdf)
- [sources/41586_2023_6373_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM3_ESM.xlsx)
- [sources/41586_2023_6373_MOESM4_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM4_ESM.xlsx)
- [sources/41586_2023_6373_MOESM5_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM5_ESM.xlsx)
- [sources/41586_2023_6373_MOESM6_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM6_ESM.xlsx)
- [sources/41586_2023_6373_MOESM7_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM7_ESM.xlsx)
- [sources/41586_2023_6373_MOESM8_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM8_ESM.xlsx)
- [sources/41586_2023_6373_MOESM9_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM9_ESM.xlsx)
- [sources/41586_2023_6373_MOESM10_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM10_ESM.xlsx)
- [sources/41586_2023_6373_MOESM11_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM11_ESM.xlsx)
- [sources/41586_2023_6373_MOESM12_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM12_ESM.xlsx)
- [sources/41586_2023_6373_MOESM13_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM13_ESM.xlsx)
- [sources/41586_2023_6373_MOESM14_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM14_ESM.xlsx)
- [sources/41586_2023_6373_MOESM15_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM15_ESM.xlsx)
- [sources/41586_2023_6373_MOESM16_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM16_ESM.xlsx)
- [sources/41586_2023_6373_MOESM17_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM17_ESM.xlsx)
- [sources/41586_2023_6373_MOESM18_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM18_ESM.xlsx)
- [sources/41586_2023_6373_MOESM19_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM19_ESM.xlsx)
- [sources/41586_2023_6373_MOESM20_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM20_ESM.xlsx)
- [sources/41586_2023_6373_MOESM21_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM21_ESM.xlsx)
- [sources/GSE234422_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234422/suppl/GSE234422_RAW.tar)
- [sources/PMC10594782.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10594782.1/PMC10594782.1.xml)
- [sources/PMC11324507.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11324507.1/PMC11324507.1.xml)
- [sources/seurat-utils.txt](https://raw.githubusercontent.com/satijalab/seurat/0fe083fec4f39d9201d56d3c8f763435ae0cf3a3/R/utilities.R)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1.

```sh
python -I audit.py sources
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
