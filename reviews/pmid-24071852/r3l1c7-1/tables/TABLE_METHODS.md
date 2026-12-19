# Recounting the supplementary tables

This is a read-only audit of Zack et al., *Nature Genetics* **45**, 1134–1140 (2013), [doi:10.1038/ng.2760](https://doi.org/10.1038/ng.2760). All checks use the distributed files. They cannot establish which data or software versions produced earlier results.

## Running the checks

```text
python audit_tables.py --input-dir PATH_TO_SUPPLEMENTS --output-dir table_results --details
```

Use Python 3.10 or newer. PyMuPDF, tested at 1.25.1, reads one supplemental figure. With `--skip-figure`, only the standard library and five spreadsheets are needed. The optional `--details` switch writes an extra 547-row file of constructed p and q fractions. Use an empty output directory for a new run.

Supply one match per suffix, from `MOESM68_ESM.xls` through `MOESM73_ESM.xlsx`, with `MOESM69_ESM.pdf` for the figure. Prefixes may vary. MOESM68 is a binary Excel roster. The script checks the three worksheet names without exporting contacts. MOESM70–73 correspond to Supplementary Tables 1–4 (S1–S4). The script reads their saved XML, including superscripts, fonts and formula results. MOESM70 and 71 contain zipped XML despite their .xls extensions. No macros or spreadsheet formulas run.

## The counts

- **Samples and lineages.** S1 sheet `2013-03-19`, rows 5–15, gives 11 lineages. Row 16 is the separate pooled analysis. The script sums B, C, F, H and J and verifies the ratios G = F/B, I = H/F and K = J/H where defined. In ovarian cancer, F14 exceeds C14 by two. The extreme WGD bounds in `table_summary.txt` assume all 3,847 calls belong to the 4,934 QC passes. The table alone cannot establish that sample-level linkage.
- **Peaks.** `peak_counts.csv` compares S1 D and E with the nonempty, unique intervals in S3 row 4 per direction and lineage. The 70 amplification and 70 deletion columns on `amp_genes.All_cancer` and `del_genes.All_cancer` are pooled. The second amplification sheet `amp_genes.annotated.pancan12.tx` has identical boundaries and the same gene labels with the same multiplicities after removing trailing annotation codes. It contributes no extra peaks. A stricter filter on S3 alone could not increase AML amplifications from 3 to 7 or bladder deletions from 29 to 30.
- **Peak mapping.** S2 sheet `amp_peak_info_130818.txt` has amplification rows 6–75 and deletion rows 80–149. S4 IDs 1–70 and 71–140 correspond to those rows, respectively. Rank gives the S3 column within each direction, starting at B. Verify S2 D against S3 row 4, S2 E against S3 residual q in row 3, and S4 `Peak_IDs` C and D against S3 rows 1 and 2. Four names differ across S2 and S4. The join uses direction and rank with independent interval and cytoband checks. S3 contains two amplification intervals labeled 8p11.23.
- **Gene units.** S2 F matches S3 filled slots from row 5 after excluding the one bracketed entry, `[ZNF703]`, at S3 amplification AD5. S3 amplification Y15 and Y25 both read RAB34, so S2 F29 counts 21 slots with 20 distinct stored labels. The extra pooled amplification sheet also repeats RAB34. `gene_dates.csv` lists every numeric gene field with Excel's built-in date number format 16. S3 uses the 1900 calendar. The script makes no guesses about the intended symbols.

## Supplementary Figure 2e

The caption on MOESM69 page 4 describes the 25 most significant peaks and identifies parenthetical counts as gene counts. On page 3 the script extracts the left and right label columns, then checks for a unique exact match within the same direction to a peak label, cytoband or listed gene. `supp_fig2e.csv` includes vertical position in PDF points, S2 count cell and S3 column. FAM190A has no printed count. LINC290 has no literal match, though LINC00290 is a plausible reading. Of 48 direct comparisons, 12 differ. For instance, deletion 15q15.1 has 88 in the figure and four in S2 F102 and S3 X5:X8. Amplification 13q34 has 11 in the figure and 45 in S2 F42 and S3 AL5:AL49.

Within each direction, rank is one plus the number of strictly smaller values. Ten of the 49 matched labels fall outside the first 25 under both S3 q and residual q. A different peak definition, ranking procedure or analysis version could change these comparisons. Shared labels cannot establish identical underlying intervals.

## Target and mutation labels

S2 G contains targets with superscripts. Note A153 defines K, and A157 marks adjacent targets with two asterisks. The script preserves ordered superscripts and checks every in-peak target and H symbol against the corresponding S3 list. `target_counts.csv` distinguishes a region having any H entry, a K-tagged target itself appearing in H, and a K-tagged symbol occurring anywhere among H entries in the selected size range. H entries are taken as listed, without redoing the underlying mutation tests.

Among the 112 peaks below 25 genes, H lists 35 distinct symbols in 32 regions. S2 G39 marks NKX2-1 while H39 lists NFKBIA and RALGAPA1. G120 marks IKZF2 while H120 lists ERBB4. These two comparisons account for the difference between 20 K-bearing regions with H entries and 18 named K targets among the 35 symbols.

S2 gives 40 peaks with at least one K. A different observable feature matches the abstract's implied total of 38. S3 has 39 bold entries in 24 amplification and 14 deletion columns. Relative to S2 K, the bold entries include AKT3 in amplification Q9 and CDKN2B in deletion B6, sharing CDKN2A's column. They omit ATM, NOTCH1 and MYCN in deletion AT9, AX14 and BH13. The files do not establish that the bold formatting defined the abstract's count.

For `epigenetic_sensitivity.csv`, select the 37 amplification peaks below 25 genes with no K. Thirteen carry E. Under an illustrative common eligible fraction f and independent draws with replacement, a peak with n slots has probability 1 − (1 − f)^n of at least one eligible gene. Convolving these Bernoulli distributions gives the probability of 13 or more peaks. The sensitivity analysis repeats the calculation after collapsing exact duplicate labels within each column. Neither model identifies the historical sampling pool.

## Pairs and connectivity

Page 1137 states a focus on different chromosomes and fewer than 25 genes. Its q < 0.25 criterion explicitly accompanies the standard analysis. Applying that criterion to the controlled lists on p. 1138 is conditional. `pair_counts.csv` and `pair_exclusions.csv` show both filters separately and together. S4 A:D contains p, the two IDs and q. E:F give saved names checked against `Peak_IDs`. The data occupy rows 2–397 of `Anti_correlations_all_SCNAs`, 11–50 of `Correlations_all_SCNAs`, 2–109 of `Anti_correlations_high_level` and 2–4 of `Correlations_high_level`. Every pair is unique within its list and spans two chromosomes.

S4 IDs 130 and 137 map to S2 F139 and F146, with 212 and 137 genes. S4 all-negative D369:D397 and all-positive D49:D50 exceed 0.25 while rounding to 0.25 at two decimal places. A strict inequality remains a strict inequality even after rounding. The lower totals in the audit retain the supplied q values. Recalculating an FDR adjustment for a revised family would require the unreported tests.

`peak_checks.csv` and `degree_histogram.csv` first give each node one credit per incident negative pair, then restrict the histogram to 112 small nodes. The plotted counts in Fig. 4f can be compared with the first column. It sums to 782 endpoints, comprising 386 links contributing two ends and 10 contributing one. The other columns remove pairs with either endpoint too large, then also apply the q filter. Degree below three defines an isolated node here, following p. 1138.

`node_tails.csv` tests two classification rules. The first uses the first superscript of the first target. The second uses any tag. The L label serves as a proxy for large genes and has no explicit definition in the S2 notes. Under the first rule G73 contributes E, G83 contributes L and G120 contributes K. For a uniformly chosen subset of 28 of the 112 small nodes, the upper hypergeometric tail for at least 10 of 19 L nodes is 0.0042201. The lower tail for at most five of 35 K nodes is 0.0597602. These values reproduce the reported rounding on p. 1138. This is an exploratory reconstruction. The authors' actual classification procedure and test are unknown.

## Conditional Benjamini–Hochberg bounds

`bh_bounds.csv` checks each S4 list separately under ordinary unweighted Benjamini–Hochberg adjustment in one family of m tests. XML serialization tails smaller than 10^−15 are checked before normalizing to six decimal places. A tolerance ε = 0.0000005 allows for rounding of both p and q. Sort by ascending p and then q. Let i denote the displayed rank and r the actual rank. Tied displayed p values are ordered by q and source row. Only the final rank of a tied block affects the binding bounds.

1. Every adjusted value satisfies q ≤ mp/r. Since r ≥ i, the observed values impose m ≥ i(q − ε)/(p + ε), even with omitted earlier tests. For the all-negative list, 368 smaller displayed p values precede A370 = 0.015312 and D370 = 0.251142. The lower bound is 369 × 0.2511415 / 0.0153125 = 6051.9976163.
2. For the upper bound, assume complete leading ranks. If the next q exceeds the current q by more than 2ε, the true adjusted value must rise. The running minimum in the Benjamini–Hochberg procedure therefore equals mp/i at the current rank. Hence m ≤ i(q + ε)/(p − ε). Unreported later ranks may otherwise affect the running minimum. The all-negative upper bound is 6052.0009846.
3. The two all-SCNA lists independently allow only 6,052, and the high-level negative list allows only 1,094. The three high-level positive rows alone leave several possibilities. The 112 small regions allow 5,906 interchromosomal pairs. Adding IDs 130 and 137 gives 6,122. These counts cannot identify the actual test list or power screen.
4. As an existence check, use the nearest multiple of 1/9,600 for all-SCNA p values or 1/8,300 for high-level p values. When this falls outside the tolerance, use 1/8,200. Extend each list with p values of one to reach its candidate m. Recalculate q by reverse cumulative minima. All 547 pairs fit within ε. The script also moves each candidate one millionth of the way toward its displayed p and verifies strict interior agreement to avoid relying on a choice of rounding at ties. `bh_witness.csv` gives the original constructed fractions and residuals. The fitted grids do not establish the number of permutations used.

The separate 1/5,000 grid check is a diagnostic for direct counts divided by 5,000. Online Methods p. 9 places that number in the standard analysis. The controlled analysis could use a different implementation.
