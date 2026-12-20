# Can chromosome 1q date the last exposure to sunlight?

[Pleasance et al. (2010), p. 195](https://www.nature.com/articles/nature08658) saw more heterozygous than homozygous substitutions on one arm of chromosome 1 in COLO-829. They took the excess as a clue that the surviving chromosome had been copied relatively early. A shift in the kinds of substitutions led them to suggest UV exposure had ceased, possibly around metastasis.

**The majority changes sides in the shared records. The main difference in mutation types survives.** The same cell line also carries a small group of low-fraction changes. The evidence for that group is better than the evidence for assigning it a place or date in the patient’s life.

This is a separate reanalysis of the [published call catalogue](https://auditacademia.org/reviews/pmid-20016485/r3l1c7-1/). All preparations trace to a metastatic melanoma line from one man. The skin primary was unidentified. Neither this catalogue nor the later comparison sequences a matched series from the skin primary through metastasis and the first culture.

## The count the timing argument starts with

Use S1 substitutions at chromosome 1 positions 144,101,324–247,165,315 on hg18, the long S6 interval of loss of heterozygosity (LOH). LOH means one parental version is lost. A cell can carry several copies of the remaining version. The words heterozygous and homozygous below are S1 call labels.

| Restriction | Heterozygous | Homozygous | Difference |
|---|---:|---:|---:|
| All published 1q calls | 509 | 435 | +74 |
| Exact matches in Craig et al. | 388 | 410 | −22 |
| Also require consistent genotypes, depth and allele fractions | 342 | 406 | −64 |

Of the original 509, S5 labels 507 as four copies and two as six. Even dropping those two leaves a 72-call majority before matching. All 798 matches have four copies in S5. The later standard retains 76.23% of the heterozygous group and 94.25% of the homozygous group (P = 3.17 × 10⁻¹⁵). Within heterozygous calls it retains 29/60 T→G and 359/449 others (P = 5.08 × 10⁻⁷). A filter that favors high fractions can reverse a count. That does not mean chromosome copying actually happened late. [Retention](results/retention.csv) · [Tests](results/tests.csv)

| Class | Original heterozygous vs homozygous | Matched | Strict |
|---|---|---|---|
| C→T | 274/509 vs 360/435 | 222/388 vs 341/410 | 210/342 vs 339/406 |
| C→A | 95/509 vs 10/435 | 78/388 vs 10/410 | 76/342 vs 8/406 |
| T→G | 60/509 vs 13/435 | 29/388 vs 12/410 | 16/342 vs 12/406 |

C→T and C→A move in opposite directions under all three readings. For T→G the two-sided Fisher P values move from 2.68 × 10⁻⁷ through 0.00378 to 0.248. The strict rule deliberately favors values near one half for heterozygous calls. In a four-copy region, a genuine one-copy change would often fall near one quarter and fail. Of the 13 removed heterozygous T→G matches, one has a SOMATIC validation label in S1. The strict comparison changes the population. [All group counts](results/groups.csv)

## The cluster near one quarter

For each match take the median fraction of reads carrying the alternate base in the three added datasets. Assign the closest of ¼, ½, ¾ and 1 using cutoffs of 0.375, 0.625 and 0.875. Keep the single observation at 0.72. These are descriptive bins. The distance between the fractions cannot measure elapsed time.

| Band | Observations | C→T | C→A | T→G | T→G share | T→G per reference Mb |
|---|---:|---:|---:|---:|---:|---:|
| Near 1 | 406 | 339 | 8 | 12 | 2.96% | 0.117 |
| Near ¾ | 1 | 0 | 0 | 0 | 0% | 0 |
| Near ½ | 343 | 210 | 78 | 16 | 4.66% | 0.156 |
| Near ¼ | 48 | 14 | 2 | 13 | 27.08% | 0.127 |

The T→G share rises **5.81-fold** from the middle to the low band while its numerator falls from 16 to 13. The other classes fall from 327 to 35. Each row uses the same 102.309276 million non-N reference bases in the four-copy portion of the interval. This is a density of observed calls. We lack time at risk, callable masks and the opportunity to detect changes at each fraction. A claim of faster accumulation would need those denominators. [Band totals](results/multiplicity.csv) · [Densities](results/density.csv)

The low-versus-middle T→G comparison gives P = 0.00000464 and Holm P = 0.0000278 across six substitution classes. Requiring the three added datasets to agree on the band gives 13/47 versus 16/335. Restricting each median to within 0.025 of its center gives 6/25 versus 6/197. Leaving out each 10 Mb window in turn keeps P below 0.00088. Other contrasts also change. C→A falls from 78/343 to 2/48. [All six tests](results/six_classes.csv) · [Cutoffs, centers and omissions](results/bands.csv)

**Were the low calls present in the earlier data?** Yes. Craig’s reprocessing of the Pleasance reads puts 46 of the 48 in the low band, including all 13 T→G calls. Their median in that earlier column is 25.32%, compared with 27.05% across the later datasets. This rules against acquisition solely in later passages at the three additional institutions. The original material was already cultured. A subclone, earlier culture, a pre-existing tumor subpopulation or a shared measurement bias could still contribute. The consensus was partly selected using those earlier reads. [Earlier fractions](results/earlier_reads.csv)

[Morse and Moore (1993)](https://pubmed.ncbi.nlm.nih.gov/8402545/) reported related chromosome abnormalities in eight short-term melanoma cultures. The abstract alone does not connect those karyotypes to individual S1 substitutions. Even an early karyotype from the same patient would not date these 13 changes. Calendar years between papers are not a count of passages.

## Were the 13 changes present before culture?

**The earliest state we can verify is already cultured.** Each change has support in seven DNA files from the same passage 4 melanoma culture across two sequencing technologies. The comparison blood line has one matching observation across 3,629. A separate passage 2 preparation was harvested later. Both passage labels refer to banked cells. The evidence weighs against an error confined to a single run. It leaves the patient and a shared period in culture as possible origins.

[Specimen records, filtering and limitations](passages/README.md) · [13 sites](passages/sites.csv) · [All 117 comparisons](passages/support.csv)

## Does the UV-associated context disappear?

Count C→T on the strand with the changed C. Exclude any call with an adjacent S1 substitution on either side. The preceding base is C or T for **311/331** in the high band, **187/203** in the middle and **9/14** in the low band. Restricting the exclusion to neighbors that also match gives 188/204 in the middle. There are three adjacent same-direction CC→TT or complementary GG→AA candidate pairs in the middle band. The table alone does not phase neighboring calls or establish one double event.

The middle group continues to show the context even as its overall C→T share declines. That is compatible with a mixture of earlier and later exposures. A retained context alone cannot tell us that exposure continued. Nor does a falling proportion show when it stopped. [Neighbor masks](results/neighbors.csv)

For the 78 middle C→A calls, 70 have C immediately before the altered C and 47 have the CCA context. For the 13 low T→G calls, 12 have T immediately after the changed T and eight have CTT. The latter is 8/13 versus 7/16 in the middle band (P = 0.462). The data do not establish a different CTT propensity within T→G.

For each class separately, normalize its 16 possible flanking contexts to sum to one. Compare with the same conditional distribution from the pinned [COSMIC v3.4 reference matrix](https://github.com/AlexandrovLab/SigProfilerAssignment/blob/308ea01dce1ba1136aac6f2246f535284b5234d8/SigProfilerAssignment/data/Reference_Signatures/GRCh37/COSMIC_v3.4_SBS_GRCh37.txt). Total variation is half the sum of absolute differences, with zero indicating agreement.

| Observed subset | Closer of the two references | Distance | Distance to SBS18 |
|---|---|---:|---:|
| Middle C→A, 78 calls | [SBS38](https://cancer.sanger.ac.uk/signatures/sbs/sbs38/) | 0.178 | 0.689 |
| Low T→G, 13 calls | [SBS17b](https://cancer.sanger.ac.uk/signatures/sbs/sbs17b/) | 0.176 | 0.650 |

These are selected comparisons with [SBS18](https://cancer.sanger.ac.uk/signatures/sbs/sbs18/), using within-class shapes. They do not fit a full 96-channel mixture, account for local opportunities or distinguish chemistry, inflammation, an organism, laboratory handling or an artifact. A matching shape does not uniquely establish a mechanism. [All contexts](results/contexts.csv) · [Distances and individual omissions](results/context_distance.csv)

## The X chromosome and the missing calls

Across S1, T→G and its complement A→C account for 1,891/33,345. On X they are 30/1,086 homozygous calls and 45/184 heterozygous calls. Restrict X to S5 copy label one and the non-pseudoautosomal interval used here, 2,709,521–154,584,236 inclusive. The ratio becomes 45/177 (25.42%), against 1,846/33,168 (5.57%) elsewhere. All 45 have N/A in the original validation column. [Whole catalogue](results/whole.csv)

| S1 heterozygous group | Exact matches | T→G among matches | T→G under strict filter |
|---|---:|---:|---:|
| Restricted X | 52/177 | 14/52 | 13/44 |
| Other autosomal LOH outside the 1q interval | 296/987 | 56/296 | 46/204 |
| Autosomes outside LOH | 21,391/24,835 | 880/21,391 | 552/15,444 |

The missing shares are 70.62%, 70.01% and 13.87%. Among matched T→G calls the median allele fractions for X and other LOH are 50.0% and 48.3%. Thirteen of the 14 X matches fall between 30% and 70% in each added dataset. A universal low-level sequencing error cannot easily explain these fractions. Restricting autosomes to S5 copy number two leaves 35/171 versus 16/629. Restricting the LOH intervals further to at least 5 Mb gives 35/169. [Length sensitivity](results/lengths.csv)

There are 22 unmatched calls labeled SOMATIC across the three groups, two in other LOH and 20 outside LOH. Failure to enter this consensus is not a false-positive label. The original lineages, coverage, callers and selection rules differ. [Unmatched validation labels](results/unmatched_checked.csv)

## Was X really single copy?

| S5 label at shared sites | Sites | Pleasance median depth | Illumina | TGen | GSC |
|---|---:|---:|---:|---:|---:|
| X, one | 1,128 | 29 | 60 | 54 | 64 |
| Autosomes, two | 3,837 | 29 | 61 | 53 | 65 |
| Autosomes, four | 8,083 | 57 | 120 | 105 | 128 |

The original column ranges from 27 to 30 across 16 X windows. S5’s two long X segments have about 14,119 and 15,479 bp per reported bin. The intervening short segment has 524. Autosomal medians by chromosome range from 1,026 to 1,384. S5 also includes six labels of 2.5 and four of 3.5 despite the description of integer counts. The table needs an explanation of bin definitions and sex-chromosome normalization. [Depth](results/depth.csv) · [Widths](results/widths.csv) · [Autosomal summaries](results/bin_definitions.csv)

A [2020 single-cell study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7316972/) identifies at least four major subclones among 1,475 cells. Its [Supplementary Figure 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC7316972.1/42003_2020_1044_MOESM1_ESM.pdf#page=11) shows two X copies in the later stock. That evidence and the matched-site depths favor a two-copy interpretation over taking the label literally. They cannot identify a specific software bug. Depth at retained mutation sites is selected. Coverage across all callable positions, the male normal comparison, contemporaneous chromosome counts and the original model’s input, normalization and state labels could settle the issue.

## If this audit is correct

**What changes.** The heterozygous majority used to infer relative timing reverses in the harmonized subset. The change in composition survives. A conservative conclusion would be that groups with different allele fractions on 1q have different mutation profiles and that the available samples cannot date the end of UV exposure. The authors offered metastasis as a possibility. This comparison leaves both that possibility and an earlier culture contribution open.

**What still holds.** The cell line has a strong UV-associated pattern. Relative copy order can be informative under a specified copy history and clonality model. Fractions can also reflect mixtures of cells with different copy states. The samples contain no matched patient timeline of microbial exposure or inflammation, and no direct measure that would attribute the changes to either. There is no demonstration that any of these changes initiated the melanoma.

## How to check the calculation

1. Use [inputs.json](inputs.json). Place the eight files marked required in a directory called `inputs` with the listed names. Compare SHA-256 digests. The other records document interpretations. Only published tables, reference assemblies, a coordinate map and reference profiles enter the computation. No new sequencing or downloaded study code is used.
2. In a clean working directory run `python -I populations.py inputs inputs/sigpin.txt` followed by `python -I crosscheck.py inputs`. The second script checks the CSVs written by the first. Tested with Python 3.10.11, xlrd 2.0.2, Biopython 1.85, SciPy 1.15.3, NumPy 1.26.4 and pandas 2.2.3. All 17 CSVs matched on a second run. Compare text with line endings normalized.
3. Use the original S1, S5 and S6 and [Craig et al. (2016), supplementary SNVs](https://pmc.ncbi.nlm.nih.gov/articles/PMC4837349/). The later standard combines the reprocessed original data with three further preparations, passages 6, 11 and 14. Their Results allow three-of-four agreement if the fourth has low coverage. The original passage is unknown. These are related preparations.
4. Match chromosome, one-based position, reference and alternate allele. Craig’s position header says hg18pos. The numerical values match hg19. There are zero direct full-key matches. The hg18-to-hg19 chain gives a single placement for 33,340 original calls, none for five. Check the old reference at every original location, the new reference at shared locations and complement reverse placements. Among 35,543 later SNVs there are 28,703 one-to-one matches. One shared flanking context differs between builds. The context counts here use the original assembly.
5. [The reverse check](crosscheck.py) uses a different parser and alignment direction. It retains every reverse placement until matching both alleles and the earlier positions. No accepted key collides. Dropping even the 118 matches with any additional reverse location leaves 388 versus 409 on 1q, 13/48 versus 16/343 in the low and middle bands, and 13/51 on restricted X.
6. Strict comparisons require at least 20 reads at each added site in each of the three added datasets. Require heterozygous genotype calls and 30–70% alternate reads throughout, or homozygous alternate calls and at least 90% throughout. The fraction-band analysis instead starts with all shared 1q calls. Use two-sided probability-ordered Fisher tests. The cross-check sums log probabilities to verify results including the probability below ordinary floating-point range. The only multiple-testing adjustment is for six low-versus-middle class contrasts. Linked mutations, shared ancestry, region selection and exploratory analyses limit inference beyond this cell line.
