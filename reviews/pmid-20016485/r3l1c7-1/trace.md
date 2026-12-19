# Who repeated the counts, and who measured the cells again?

## A direct numerical reuse

[Hayward (2010), Mutation spectrum](https://onlinelibrary.wiley.com/doi/full/10.1111/j.1755-148X.2010.00686.x), pp. 153–154, repeats **both** the 10.0% doublet figure with p = .014 and the 10,004 versus 13,164 gene counts. The commentary also gives the 82% versus 53% chromosome 1q comparison. It acknowledges that no skin primary was identified. The first two pairs of numbers carry the unresolved problems forward. The 1q contrast reproduces to the printed precision when adjacent calls are excluded.

[Zheng et al. (2014)](https://doi.org/10.1016/j.celrep.2014.10.031), Introduction, cite Pleasance for the link between transcription and lower strand-specific mutation prevalence. They bring new evidence to regional differences in repair. I found no reuse of the disputed pair of counts in that passage.

## A later percentage crosses its own benchmark

[Craig et al. (2016)](https://www.nature.com/articles/srep24607), reference 10, Figure 3A and the accompanying meta-analysis paragraph, incorporate the earlier data into a reference set with additional sequencing. They report 50.6% of **all** substitutions as C→T in dipyrimidine context. They place this below 60% and suggest the signature changed between lineages. They explicitly acknowledge possible lineage and technical differences.

[Their Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4837349.1/srep24607-s2.xls) has 35,543 SNVs and 446 indels. Row 7 calls column C `hg18pos`. At those positions 166 SNVs fall beyond the corresponding hg18 chromosome and only 7,476 of all 35,543 reference alleles match. Using hg19, **35,543 of 35,543 match**. Their alignment methods name GRCh37 and hg19. The label is the likely problem. This check does not show that the authors analyzed the wrong assembly.

For C→T on the reference strand count a C or T immediately **before** the changed base. For G→A count an A or G immediately **after** it. Reading the complementary strand in its own direction gives the equivalent preceding C or T. This is the Pleasance 3′-base definition. Including either adjacent pyrimidine makes the criterion more permissive.

| Public call set | All SNVs | C→T including G→A | With preceding pyrimidine | Of C→T | Of all |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pleasance S1, hg18 | 33,345 | 23,438 | 21,459 | 91.56% | 64.35% |
| Craig S1, hg19 | 35,543 | 25,922 | 23,718 | 91.50% | **66.73%** |
| Craig excluding adjacent bases | 34,252 | 24,858 | 22,783 | 91.65% | **66.52%** |

The 92% in Pleasance uses C→T alone as its denominator. It would be misleading to compare it directly with 50.6%. Using the same denominator, the later table is **2.38 percentage points higher** than the earlier one. On the broader either-neighbor rule, 71.99% of Craig SNVs qualify. The result crosses the 60% comparison in Craig. [Brash (2015)](https://pubmed.ncbi.nlm.nih.gov/25354245/) also specifies a separate CC→TT criterion. This calculation tests only the single-base component. A threshold cannot identify this donor’s initiating exposure.

[comparison.py](comparison.py) reads hg18 and hg19 via Biopython. It also projects single bases from hg18 using the UCSC chain blocks, handles strand flips and requires a unique coordinate and exact reference and alternate alleles. Five earlier sites have no placement. There are 28,703 shared exact calls, of which 21,096 are C→T. Their preceding-pyrimidine percentage within C→T is 91.73% on both references. The call sets overlap and differ in filtering. Changes in the aggregate proportions cannot be assigned to culture evolution alone. [Comparison output](results/comparison.json).

## Can the chart explain 50.6%?

[figure3.py](figure3.py) reads the 96 colored rectangles on page 6 of the [archived vector PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC4837349.1/PMC4837349.1.pdf). It normalizes each bar to the total height. The six group labels run from C→A to T→G. Each group has 16 labels in AA, AC, AG, AT through TT order. The C→T bars account for 72.849% of the chart. The two leading flanks T_A and T_C give 16.10% and 14.52% **within C→T**, matching the text to one decimal. Adding C→T bars with C or T on the left gives **45.32% of the chart** under the same preceding-base rule. I cannot recover 50.6% from that grouping.

The script independently decodes the hg19 two-bit file and tests four ways of handling flanks when a purine-centered mutation is displayed as its pyrimidine counterpart. The gap below is half the sum of absolute differences in percentage points across all 96 bars. Zero would indicate identical distributions.

| Rule for the two neighboring bases | Gap from chart |
| --- | ---: |
| Reverse and complement both flanks, the strand-consistent rule | 30.21 |
| Complement alone | 39.10 |
| Reverse alone | 23.29 |
| Leave flanks in reference orientation while changing the center | **1.80** |

The last rule gives the closest match of the four. It also preserves the ordering of the two leading contexts. **None reproduces the full chart exactly.** The authors may have used a different call-set version, filtering or context definition. I cannot establish an implementation error or the origin of 50.6% without their precise inputs and code. This new discrepancy concerns the later analysis. It does not flow mathematically from the Pleasance gene or doublet counts.

[96 plotted and reconstructed values](results/figure3.csv) • [summary and file hashes](results/figure3.json)

## What was actually sequenced?

- [Pleasance, p. 191](https://pmc.ncbi.nlm.nih.gov/articles/PMC3145108/) and [EGA](https://ega-archive.org/datasets/EGAD00000000055) identify COLO-829, an immortal line from a pretreatment metastasis, and COLO-829BL, a same-donor lymphoblastoid line. The authors found no skin primary. I found no public donor-matched sequence of the uncultured source metastasis or an identified primary in the records checked. The 48 additional metastases concern a separate SPDEF screen.
- [ATCC CRL-1974](https://www.atcc.org/products/crl-1974) describes a pretreatment metastatic biopsy. A repository skin label alone cannot locate a primary. [Sanger’s announcement](https://www.sanger.ac.uk/news_item/2009-12-16-signatures-of-sunlight/) assigns changes to spread in an opening quotation, then qualifies the timing. Neither cultured line supplies a before-and-after biopsy comparison.
- [Morse and Moore (1993)](https://pubmed.ncbi.nlm.nih.gov/8402545/), cited by Pleasance, found a shared derivative involving chromosomes 1 and 3 across eight early cultures of metastases from one patient. [Easty et al. (1996), Table I](https://pmc.ncbi.nlm.nih.gov/articles/PMC2074602/) link COLO 829 to several metastatic sites in that donor. These observations can constrain event order. They do not supply a whole-genome sequence of the primary.
- [Single-cell work in 2020](https://www.nature.com/articles/s42003-020-1044-8) identifies several subclones. [Sohn et al. (2026), Figs. 2 and S5](https://doi.org/10.1016/j.cell.2026.09.033) cite Pleasance as reference 25. They find 44,795 single and 828 double variants using two passages and the paired blood line. Long reads distinguish variants on the intact and translocated copies. Both sides of the inferred chromosome 1–3 translocation event have UV-like spectra. The later group also carries a C→A component attributed to SBS38.
- If the early shared chromosome rearrangement is the one resolved by long reads, a UV-like component likely preceded divergence of the metastatic samples. That weighs against an origin entirely in later culture. I found no base-for-base breakpoint match across all early specimens. Translocation, duplication, spread and exposure cessation are distinct events. The evidence does not date them all.
- [Shain et al. (2015)](https://doi.org/10.1056/NEJMoa1502583) studied independent patient tissue. The broader UV evidence does not stand or fall with the cell line. Neither the spreadsheet nor the timing analysis tests whether microbial or inflammatory injury initiated this case. Those possibilities need independent tissue and exposure evidence.

A decisive reply would include the exact event and gene membership lists, callability and expression inputs, validation adjudication, the later 96-bin source counts and orientation code, and any dated donor material capable of testing the proposed chronology.
