# Checking the published figures

Zack et al. (2013), [Pan-cancer patterns of somatic copy number alteration](https://doi.org/10.1038/ng.2760). This audit counts marks in the publisher PDFs and compares them with published aggregates. It cannot identify individual samples, reclassify tumors, recover a permutation procedure, or establish biological cause.

## Reproduce

Run with Python 3.10 or later, PyMuPDF and openpyxl. Tested with Python 3.10, PyMuPDF 1.25.1 and openpyxl 3.1.5.

```sh
python audit_figures.py INPUT_DIR --output results
```

Put the 10-page `pan-cancer.pdf` and publisher supplements ending in `41588_2013_BFng2760_MOESM{number}_ESM.{extension}` in one input directory. Use 69 (PDF), 70–71 (XLS) and 72–73 (XLSX). The two XLS files are OOXML streams. The program reads cached cell values without saving any workbooks. An unsupported-extension warning from openpyxl can occur. MOESM68 lists contributors and supplies no study counts.

Coordinates are PDF points from the upper left. The selections depend on this edition's geometry. A scan, reflowed document or alternate manuscript may fail validation. Results are in [the summary](results/figure_summary.json) and three aggregate CSVs.

## Sample counts and timing

**Figure 1a, p. 1135 (PDF 2).** Count filled four-curve symbols with diameters 0.50–0.58 pt in the ploidy panel. Match their fills to the three legend swatches. Assign lineages by the nine vertical dividers. Each center is at least 1.82 pt from a divider. Count paint operations even where symbols overlap. Separately count the larger purity symbols in ten runs separated by horizontal jumps over 1 pt. These are marginal counts, with no pairing of individual symbols between panels.

The [ten lineage counts](results/figure1a_lineages.csv) match Supplementary Table 1, sheet `2013-03-19`, columns H and J, rows 5–15 excluding AML (row 11). The 2,311 near-diploid, 1,332 one-doubling and 204 multiple-doubling symbols yield 1,536/3,847 = **39.93%** for any whole-genome doubling (WGD), matching H16, J16 and K16. All ten printed percentages agree after rounding. The abstract and p. 1135 give 37%. Excluding multiple doublings from both sides gives 1,332/3,643 = 36.56%, which rounds to 37%. This calculation changes the population and the paper does not specify that exclusion here. Using all 4,934 QC-passing samples as denominator gives 31.13 known WGD calls per 100 samples. Missing calls prevent estimating full-cohort prevalence from this ratio alone. The caption expands UCEC as uterine cervix. Its 102/376 matches the endometrial row in Table 1.

**Supplementary Figure 1, MOESM69 pp. 1–2.** Panel c contains 3,735 purity marks, as captioned. Panel d plots WGD percentage against SCNA rate. Each lineage label's vertical position agrees with Figure 1a's printed percentage. Its caption instead describes two group-specific SCNA counts and a red 2-to-1 reference line. No such line appears in panel d.

In panel e, pair adjacent deletion and amplification bars by lineage. Heights share an axis and baseline. Pearson correlation of the ten pairs is **0.8454** (squared, 0.7147), versus R = 0.64 on p. 1135. Spearman correlation is 0.8303. Leaving out one lineage at a time gives 0.7872–0.9095. Weighting by Table 1 called or WGD counts gives 0.8651 or 0.8446, treating COAD as CRC for this sensitivity check.

Even allowing ±1 pt error in each height, the plotted Pearson correlation is at least 0.718. For centered height vectors with norms a and b, each centered error has norm at most h = √10. Cauchy–Schwarz bounds the perturbed numerator below by rab − h(a+b) − h² and the denominator above by (a+h)(b+h). The lower numerator is positive.

For comparison, Figure 1b's right-hand WGD bars give the following correlations across ten lineages. Convert each segment to events per sample using the panel's tick spacing, counting coincident underpainting once.

| Segments included | Before / (before + after) | Before / all timings |
|---|---:|---:|
| Focal | 0.407 | 0.577 |
| Focal plus arm-level | 0.574 | 0.653 |

Panel e specifies focal events with ambiguous timing excluded. Pooling segment heights may differ from averaging sample fractions. The underlying calculation of 0.64 remains unresolved.

## Peak counts

**Figure 3a, p. 1137 (PDF 4).** Group filled rectangles by their upper-left coordinates to 0.01 pt. The main grid contains **1,540 cells in 140 rows × 11 lineages**. The pan-cancer strip uses two same-color rectangles per row. Both rank axes run from 1 to 70. All 20 enlarged lineage rows and their pan-cancer colors match rows 1–10 and 71–80. Their labels match Supplementary Table 2, rows 6–15 and 80–89, treating CDKN2A/CDKN2B as one peak. Table 2 rows 6–75 and 80–149 and p. 1136 support 140 peaks. The caption's 84 equals Table 1 D16 + E16 (34 + 50). The reason for that agreement is unknown.

**Supplementary Figure 3, MOESM69 pp. 5–6.** Match red and blue fills to the legend. Use wider pan-cancer marks to anchor 23 chromosome strips. Read the eleven narrow columns in Figure 3a order. The pan-cancer drawing has 70 amplification and 70 deletion rectangles. Lineage totals are 316 and 438 versus 322 and 448 in Supplementary Table 3. Each of the [16 differing groups](results/figureS3_differences.csv) has one fewer rectangle. In 12 groups at least two wide peak intervals overlap. In four the smallest gap is at most 762,034 bp. Display merging is plausible. A rectangle count alone cannot establish that a peak was omitted.

## Networks

Match Supplementary Table 4 IDs to Table 2 by rank within amplification and deletion blocks, checking cytobands after removing terminal T footnote markers. Small peaks have fewer than 25 genes in Table 2 column F.

**Figure 4d, p. 1138 (PDF 5).** Match each edge endpoint to the nearest circular node and each node to its nearest label. Endpoints lie 3.30–3.36 pt from their node centers. Assign 8q23.3 to ID 65 and 8p11.23 to ID 29, since ID 10 at the same cytoband already appears as WHSC1L1. All **43 nodes and 61 edges** match the largest connected component of rows 2–64 of `Anti_correlations_high_level`. These 63 edges have q ≤ 0.177835. The next q is 0.180475. The other component contains two edges. This boundary was inferred after inspecting the diagram. It cannot establish the original display rule. The full table has 108 edges, including 107 between small peaks. CDKN2A has 5 links in the diagram, 15 in the full table and 14 when both endpoints must be small.

**Figure 4e.** Scaling blue histogram heights by the vertical 0–500 axis gives 9,985 counts across 100 bins, 67 nonempty. The largest distance to the nearest integer is 0.150 count. Anchoring the x axis at zero and the arrow at the reported 100 gives a range near 14–82. A weighted average of left endpoints gives 43.36, consistent with the reported 43.4 after rounding. Midpoints give 43.70 and integers in equal right-closed bins give 43.72. These conditional readings cannot establish the exact mean, number of permutations run or method of calculating P.

**Figure 4f.** Sort red circles by x starting at degree zero. Use the repeated bottom row as zero nodes and the printed y tick spacing to convert heights. The largest rounding residual is 0.011 node. [All 36 bins](results/figure4f_degrees.csv) match when degrees are computed from the 396 distinct pairs in `Anti_correlations_all_SCNAs` and then summarized for 112 small peaks. Their degree sum is 782 = 2 × 386 internal edges + 10 links to larger peaks. Four nodes have degree zero and 28 have degree below three, as defined in the text. Requiring small partners gives 29 below three. Applying q < 0.25 to column D first retains 367 pairs and gives 35 below three. These alternatives test the scope of the display.
