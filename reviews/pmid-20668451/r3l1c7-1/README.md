# How Kan’s list of 77 changes when zero counts enter the calculation

[Kan et al., Nature (2010)](https://www.nature.com/articles/nature09208) · [Article record](https://pubmed.ncbi.nlm.nih.gov/20668451/) · [Follow-up evidence](trace.md)

The 77-gene list can be recovered from the workbook. The number of tests used to get there matters. Of 17,691 printed comparisons, 3,311 have at least one protein-altering event. Adjust those 3,311 p-values together and every displayed mutation score is reproduced. Adjust all 17,691 together and 21 genes still pass. The 56 that drop out are candidates whose statistical status changes under this check. The workbook cannot establish which are biologically important.

## Reproduce the results

Save the following public files under `raw/` with the names below. The study workbook and figure supplement matched the supplied files byte for byte. The other supplied PDF matched the 2016 registered report. The original article and online Methods were read in [a coauthor’s web copy](https://www.researchgate.net/publication/45406823_Diverse_somatic_mutation_patterns_and_pathway_alterations_in_human_cancers). The paper entry in [review.json](review.json) hashes the saved text extraction, with line endings normalized. Page layout and mathematical symbols can differ in extracted text.

| Local file | Input |
| --- | --- |
| s.xls | [Publisher workbook, Tables S1–S10](https://static-content.springer.com/esm/art%3A10.1038%2Fnature09208/MediaObjects/41586_2010_BFnature09208_MOESM273_ESM.xls) |
| geo.txt.gz | [GSE20393 series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20393/matrix/GSE20393_series_matrix.txt.gz) |
| power.xlsx | [Project planning workbook](https://osf.io/download/4be3y/) |
| counts.xlsx | [Replication colony counts](https://osf.io/download/c9kv8/) |
| meta.csv | [Effect sizes](https://osf.io/download/74wdh/) |
| service.pdf | [Experimental report](https://osf.io/download/gk2we/) used for provenance and a checksum |

In an isolated Python environment, use the commands below. The numerical work ran with Python 3.10. The scripts read ordinary cells and cached values. They execute no workbook formulas or macros and make no network requests.

```sh
python -m pip install xlrd==2.0.2 numpy==1.26.4 scipy==1.15.3 openpyxl==3.1.5
python -I -X utf8 audit.py raw/s.xls rebuilt raw/geo.txt.gz --all
python -I -X utf8 colony.py raw rebuilt
python -I -X utf8 verify.py raw/s.xls rebuilt
```

The first script checks its Benjamini–Hochberg (BH) calculations against SciPy. The last script reads the workbook again, adjusts the scores with decimal arithmetic, sums the binomial tail directly and checks the t probability using a closed form. The two full runs on the supplied and public inputs produced identical bytes in all 16 outputs. The 15 compact outputs are in [results](results/). The switch `--all` adds `all_rows.csv` with 17,691 comparisons. Omit the switch to regenerate the compact set. Final floating-point digits can vary across environments.

## Which comparisons count?

In S5, rows 3–17693, F counts protein-altering events, G counts tumors with at least one, M contains the p-value, Q the displayed mutation score and S the gene flag. Rebuild F and G using S3, counting a tumor in its subtype, parent type where present and pooled total. Each pair of counts agrees. A single event can contribute to several comparisons. These rows are not independent patients.

Order the selected p-values. At rank i, take the smallest value of m × p(j) / j over all j at or above i, capped at 1. Here m is the number of tests included. Convert adjusted values to −log₁₀ scores, cap at 16 and round to two places to compare with Q. Score ≥1 reproduces the 77 symbols marked in S. Other rows have no events, p = 1 and score zero. Row membership in the calculation is inferred from the scores. The authors’ program is unavailable.

| Analysis | Passing rows | Distinct genes |
| --- | ---: | ---: |
| Displayed score at least 1 | 149 | 77 |
| BH on the 3,311 positive rows, q ≤ 0.10 before rounding | 146 | 74 |
| BH on all 17,691 printed p-values | 62 | 21 |
| Pad each of 13 groups to 1,470 tests using p = 1 | 62 | 21 |
| Poisson tails conditional on a hit, BH on 3,311 | 66 | 23 |
| Bonferroni within each gene, then BH on 1,470 genes | — | 18 |

See [the original 77](results/flagged_genes.csv), [group sizes](results/families.csv) and [summary](results/summary.json). EXOC2, MNAT1 and ROS1 each have best q = 0.10060054. Rounding brings each score to 1.00. These three are included in the 56 that leave under the all-row analysis.

**Why the filter matters.** The zero rows have at least eight samples apiece. Including their p-values of 1 multiplies the uncapped adjustment by 17,691/3,311 ≈ 5.343. For IL1A, S5 row 16194, one event in five small-cell tumors gives p = 0.0043564829, at rank 145. Its adjusted value changes from 0.09948 to 0.53152. Once at least one event is required, the probability of at least one event conditional on entry is 1.

For a simple illustration, suppose 1,470 independent null genes each have probability 0.005 of any hit. Record p = 0.005 for a hit and 1 otherwise. If only hits enter BH, every retained gene passes whenever any are observed. The probability is 1 − 0.995^1470 = 99.94%. **This is a counterexample, not an estimate for Kan’s tumors.** [Bourgon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2906865/) explain why filtering and null calibration have to be considered together.

**Limits of the alternatives.** Twelve groups contain 1,470 rows each. Small-cell lung has only 51, all positive. Padding is a scenario, with no claim the other 1,419 tests ran. The targeted 1,507-gene panel and the 1,470 S5 symbols also differ. Some tests could have failed coverage. In [41 rows](results/reduced_denominators.csv) the denominator is smaller than the nominal group. The calculation uses the p-values as printed. S10a provides six classes of background rates by group, without the complete gene-level opportunities needed to reconstruct them.

For each positive count k, invert Pr(X ≥ k) = p under a Poisson model for the implied mean λ. Conditional on at least one hit, the tail is p / (1 − exp(−λ)). Single-hit tails become 1. For a stored zero at k > 1 use the limiting value 0. Replacing all 18 stored zeros with 10⁻⁹ leaves the all-row and conditional decisions unchanged. The gene-level check uses min(1, 13 × the gene’s smallest p) before BH. Overlapping groups, estimated backgrounds and multiple rows per gene matter. None of these counts guarantees a 10% false discovery rate for a gene list.

## Could the background model also matter?

[Rate sensitivity](results/rate_sensitivity.csv) changes one gene at a time. Infer its Poisson means from the printed tails, scale those means in every group and readjust the full set of rows. Skip rate changes for KRAS, PIK3CA and TP53 because stored zero tails prevent reliable inversion. All zero-count tests remain at p = 1.

MUC16 passes with the printed rates (best q = 0.000835) and at 1.25 times the inferred means (0.0415). At 1.5 times, its best q is 0.427. At twice their respective means, GRM8, BAI3, LPHN3 and SPOP each still pass. These are hypothetical rates. S10a and Methods already account for substitution class, cancer group and coding opportunities. [Lawrence et al.](https://www.nature.com/articles/nature12213) motivate checking transcription and replication timing as additional sources of variation. A fitted local model or independent observations could change these conclusions.

## What about the additional 35?

The S5 flags identify 112 genes, including all 77. Combined score ≥1 alone gives 589 symbols. Restrict to rows with numeric combined scores. Require a mutation score ≥0.70 somewhere and a combined score ≥1 somewhere for the same gene. Remove the 77. This [reconstructs all 35](results/additional_35.csv). The two maxima may be in different groups. Only 12 have a single row passing both cutoffs. For nine, every passing combined row has zero events in F. They have events elsewhere. A rule allowing separate groups may be intentional. It cannot show that the alterations coincide in a tumor.

Changing the first cutoff to 0.69 or 0.71 produces 36 or 32 extra genes. Holding combined scores fixed and using −log₁₀ of the all-row mutation adjustment, none of the extra 35 still meets 0.70. This isolates one input to an inferred rule. It does not recalculate the whole joint model.

**Equal inputs give different copy probabilities.** S5 rows 103, 390 and 770 list five gains and two losses among 156 breast tumors. S10b gives a background probability of 0.0484166667. The binomial upper tail for seven or more is 0.6342826. Column P lists 0 for BMP4, 0.70850 for FGF10 and 0.98463 for MYSM1. Even the gain-only probabilities differ. See the [eight equal-count examples](results/matched_copy_inputs.csv). Grouped by cancer, denominator and gain-plus-loss count, 157 of 280 input groups have multiple reported probabilities. In 9,412 of 15,796 evaluable entries, the absolute gap exceeds 0.00000501. Counts assume mutually exclusive per-gene statuses as described in Methods. A different threshold, an unprinted background, masking or a different table version might explain the differences. S4c’s footnotes use 2.5 and 1.5 for copy summaries, while the online analysis uses 3 and 1.25. Those summaries may serve different purposes.

## Tumors, events and predicted variants

* [Pathway counts](results/pathways.csv) use S2 membership and protein-altering S3 events. Every one of the 231 testable numerators in S7a matches the event count. Only 84 also equal the number of affected tumors. KINASE lacks a corresponding S2 membership column. All 242 denominators match S10b. Forty rates exceed one. For GPCR, row 94 lists 58/5. There are 32 affected lung adenocarcinomas out of 57. Row 93 lists 215/319 across cancers while 126 of 441 tumors have any such event. An event count can be useful for a Poisson test. The prevalence label does not establish which values entered later tests.
* [Public array matches](results/geo_overlap.csv) use the GEO header’s source IDs. Of 373 unique entries, 314 match S1 and all 314 have array flags. S1 marks six lung adenocarcinomas. Five match the archive, with eight events in four tumors, consistent with S7b’s 80%. No pancreatic sample matches by this rule. The archive cannot identify the entire historical subset. Methods reports 47 ovarian and eight pancreatic arrays, S1 flags 49 and six, and S10b totals 319 across cancers.
* [Predictions](results/prediction_counts.csv) group S4a by gene, coding change and protein change. All 1,748 annotations have the stated vote total. Duplicate annotations agree on whether at least three methods vote positive. Of 1,743 distinct variants, 331 pass (18.99%). S4c column K sums to 717. Multiplying by the number of comma-separated pathways, with a minimum weight of one, works in 805 of 806 genes. EPHA7 has two variants and three annotations. All 52 multi-pathway genes with positive votes match the multiplication rule. KRAS gives 5 × 8, TP53 gives 67 × 4 and MAP2K4 gives 1 × 5. Forty genes have more calls than variants. The join or export that created this pattern is unknown.
* [Alternative counting units](results/majority_sensitivity.csv) show that the direction of prediction enrichment survives deduplication. Among the 77, 132 of 446 variants pass versus 199 of 1,297 elsewhere. The [S4b comparison](results/S4b.csv) is exploratory and counts annotations against S2 membership. The mismatch column gives one-based column numbers. The authors’ handling of repeated annotations is unclear.
* [Six frequency conflicts](results/frequency_checks.csv) all occur in small-cell lung. S1 rows 15 and 58 each list one fewer event than the corresponding S3 tally. In S8, six of seven sample counts agree on exact gene and coding-change matching. TEK has different nucleotide labels at the same protein stop, so transcript numbering is a plausible explanation. All 339 S9 counts and scores agree with S5. Of the 239 labeled outside TSP, 13 reach score 1 in lung adenocarcinoma, versus 12 stated. Two pass the all-row check in that group.

For the separate 50-tumor follow-up, the later SPOP citation, the registered plan and the measured GNAO1 effect, see [the source trace](trace.md).
