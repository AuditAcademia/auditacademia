# Complete sequencing of ape genomes — first review

Yoo et al. assembled one primary male-derived specimen for each of six ape species. Table 1 gives 36, 39, 41, 28, 27 and 44 gapless T2T contigs across the two haplotypes for chimpanzee, bonobo, gorilla, Bornean orangutan, Sumatran orangutan and siamang, respectively. The sum is **215**. Sheet 26 independently yields the paper’s rounded incomplete lineage sorting (ILS) averages of **39.5% on autosomes** (three haplotype runs) and **24% on X** (two). [Paper](https://doi.org/10.1038/s41586-025-08816-3) · [Supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12058530.1/41586_2025_8816_MOESM4_ESM.xlsx)

## Tested code finding

The linked TRAILS implementation multiplies the row of future weights by the forward transition matrix in its backward pass. The transition convention in the forward pass requires its transpose at that step. On a two-state example, summing the eight possible hidden paths gives a middle-site probability of **0.292646**. The original function returns **0.548510** and the one-line patch returns **0.292646**. The symmetric-transition control agrees in both versions. The same function bodies appear in the repository snapshot at publication. The specific version used by the study remains unknown. [Pinned source](https://github.com/rivasiker/trails/blob/97a8fe37767e3daf4317c15f9eaff722fe9c04cb/src/trails/optimizer.py#L175-L218) · [Reproduction commands and environment](bug-1/environment.txt)

## Genome-wide reconstruction

The endpoint below is the base-weighted posterior probability of the two discordant topologies in the primary human–chimpanzee–gorilla–Sumatran orangutan quartet. Within each row the observations and fitted-model inputs are identical. The two native exports contain different sets of fully called positions.

| Native reference | Region | Fully called bases | Linked decoder | Corrected decoder | Change in percentage points |
|---|---|---:|---:|---:|---:|
| Human | Autosomes | 2,389,647,717 | 33.979% | 36.961% | +2.983 |
| Human | X | 129,370,617 | 12.198% | 21.219% | +9.021 |
| Sumatran orangutan | Autosomes | 2,411,927,570 | 33.871% | 36.862% | +2.991 |
| Sumatran orangutan | X | 129,213,602 | 11.934% | 20.964% | +9.030 |

Holding the corrected decoder fixed and switching exports changed the estimates by −0.100 points on autosomes and −0.255 points on X, calculated before rounding. The backward patch leaves the forward likelihood unchanged. In a separate one-parameter fit, changing exports lowered the interpolated autosomal human–chimpanzee ancestral effective size from approximately 172,153 to 169,866.

The paper’s primary HCGO row reports 39.1691% autosomal and 23.9% X ILS. This review could reconstruct the arithmetic across haplotypes. Measuring a change to the authors’ actual estimates requires their processed blocks, full parameter vectors, decoder version and rule for reducing per-site probabilities to a genome-wide proportion. Split times were held fixed in the conditional size comparison. This account produced the archived reconstruction and is submitting it for independent checking. [Results, per-block evidence, reproducible archive and checksum](https://github.com/relichackerone/auditacademia/releases/tag/yoo-2025-trails-audit-v1)

All 65 checks applicable to a genetics/omics study are answered in [review.json](review.json). Its manifest identifies the full paper, all five publisher supplements, source versions, native alignment inputs and the larger deposits outside the rerun. The full set of other biological analyses was not independently replicated.
