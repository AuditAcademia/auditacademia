# Could CZB154 account for all nine ZDB564 RNA pairs?

**Six of nine come from a library whose identity is in question.** The two second replicates show each other's expected marker states. Exchanging those labels would leave seven pairs assigned to ZDB564. Removing both libraries leaves three. No junction pair carries a distinguishing marker, so the archive cannot assign individual pairs to a stock.

This is a new check of the [2024 RNA deposit](https://www.ncbi.nlm.nih.gov/bioproject/896785) used in the [Blount evidence follow-up](zdb564.md). The 2024 authors did not report the nine-pair calculation. The RNA evidence should carry less weight until the labels are reconciled. This finding does not alter the earlier DNA counts.

## The second replicates point in opposite directions

I used the two single-base substitutions distinguishing the isolates in the [2012 lists](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-3.zip) and the one-base deletion present only in the later member of this pair. The [2018 S3 lists](https://doi.org/10.1371/journal.pgen.1007348.s011) agree. Of the 15 strain names represented in the 2024 deposit, only CZB154 has those three later states in the 2018 lists. The earlier states are widespread. An earlier match alone cannot uniquely identify ZDB564.

| Archive label | Run | Junction pairs | ZDB564-like marker pairs | CZB154-like marker pairs | Surrounding RNA ratio |
|---|---|---:|---:|---:|---:|
| ZDB564 1 | SRR22138189 | 1 | 0 | 0 | 0.284 |
| **ZDB564 2** | **SRR22138166** | **6** | **0** | **2** | **0.812** |
| ZDB564 3 | SRR22138153 | 2 | 5 | 0 | 0.274 |
| CZB154 1 | SRR22138188 | 2 | 0 | 0 | 0.702 |
| **CZB154 2** | **SRR22138165** | **4** | **7** | **0** | **0.258** |
| CZB154 3 | SRR22138152 | 23 | 0 | 4 | 0.627 |

Zeros for both marker states mean no informative pair was found. For replicate 2, ZDB564 has one pair for each of two later states. CZB154 has four and three pairs for the corresponding earlier states. The nine distinguishing pairs and the ten junction pairs in those two libraries are separate observations. All nine marker pairs survive a requirement of Q20 throughout the matched window on at least one end. At Q30 the counts fall to one and five, still in the same direction. The nine are distinct paired records. Counting two ends of the same pair twice would exaggerate the evidence.

**Check against the original DNA.** At substitution ordinals 43 and 359 and deletion D, respectively, the earlier-state DNA counts in SRR098289 are 18, 18 and 20. The later-state counts in SRR098026 are 40, 17 and 44. Each has zero opposite hits under this centered rule. This uses 12 bases on either side, giving a span of 25 for a substitution or intact site and 24 across a deletion. The previous [low-frequency analysis](zdb564.md) used a different rule. The minority observation at ordinal 359 in ZDB564, spot 193554, has only eight bases on its shorter side. It remains in the earlier analysis.

**A second comparison using the same files.** The 2018 lists record a larger 14,861-base amplification in CZB154. I excluded the entire shared 2,933-base interval and compared RNA counts from the remaining region with the two adjacent 14,861-base stretches combined. The table reports the raw count ratio, without interpreting it as DNA dosage. I counted the first 35 bases of each read end if they matched a unique position in the comparison area exactly in either direction and stayed within one interval. This is a descriptive measure of regional transcription. Reads can share a transcript and expression can vary for other reasons.

ZDB564 replicate 2 groups with CZB154 replicates 1 and 3. CZB154 replicate 2 groups with ZDB564 replicates 1 and 3. The same split appears when dividing by total library size and when comparing each side to its own outside region. The marker and expression comparisons are exploratory and use the same libraries.

## Could the nine pairs be misplaced reads?

- **Direct copies.** The nine pairs have distinct paired sequences and distinct junction offset patterns. None matches a complete pair in the 29 CZB154 observations. The 38 quality profiles are also distinct. A read assigned to the wrong file during sorting need not remain in its source file, so this cannot rule out misassignment.
- **Read quality.** Eight of the nine have the junction on both ends in opposite orientations. Seven have at least one exact 24-base span entirely at Q20 or higher, four at Q30. Six match across 50 bases. One pair has two complete 151-base matching ends. A high-quality read can still have the wrong sample label.
- **Labels.** All 38 pairs carry their file’s assigned group in the archive and pass the recorded read filter. The submitted names for the second libraries begin 205 and 206 and carry L007. The archived spot names inspected here are numeric. Group assignments do not reconstruct original index intensities, physical positions or handling before labeling. A shared lane number alone cannot prove a shared flow cell.
- **Amount.** If CZB154 were the sole source, 9 of the 38 observed junction pairs across these six files would have landed in the ZDB564 group. That 23.7% is a share of junction observations. It is not an estimate of the percentage of the library contaminated. A representative mixture with a junction-free recipient and the pooled observed CZB154 rate would instead need about 36% donor material in the recipient to match its observed rate in expectation. Expression varies strongly across replicates, and the labels themselves are under examination.

### A narrow check on diffuse leakage

The other three 31,500-generation isolates in this comparison yielded zero hits in 55,162,007 pairs. As a sensitivity test, condition on the number of hits among the four candidate recipient libraries for each replicate number. Suppose that each hit lands independently in proportion to each file’s number of pairs. The ZDB564 fractions are 4,878,029/22,735,453, 5,848,751/15,508,174 and 6,600,705/34,245,865. Raising those fractions to 1, 6 and 2 respectively and multiplying gives 0.00002294 for all nine landing in ZDB564. Omitting replicate 2 gives 0.00797 for the remaining three.

This calculation tests a specific allocation rule. It does not estimate the probability of contamination or a swap. The recipients were chosen for the audit. Replicate numbers need not indicate separate physical pools. Neighbor-specific carryover, mislabeling before sequencing and correlated fragments could all violate the rule.

## What changes scientifically?

| Treatment of the second files | ZDB564 pairs | CZB154 pairs | ZDB564 per million | CZB154 per million |
|---|---:|---:|---:|---:|
| As deposited | 9 | 29 | 0.519 | 1.444 |
| Exchange both labels | 7 | 31 | 0.331 | 1.909 |
| Exclude both | 3 | 25 | 0.261 | 2.406 |

A reciprocal label exchange fits the pattern better than a small leak in one direction. It is a hypothesis. I kept the archive labels unchanged. A swap by itself cannot explain all nine away. The remaining three are sparse, and selective contamination cannot be excluded. The raw records cannot establish which original vial produced them.

The [2024 paper](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3002418) studies transcription across time. Its [published Figure2.rmd](https://zenodo.org/records/10980486/files/Figure2.rmd?download=1) excludes both labels from the time-series calculations at lines 600, 672, 744, 816 and 1040. Exchanging those labels cannot change which rows those filters retain. No reversal of a published 2024 result is established. The priority is to reconcile the original sample sheet, barcode assignments, library preparation records and file-to-strain mapping for SRR22138166 and SRR22138165. A separate DNA sequence tied to the archived stock would address the older question directly.

See [the follow-up on the 2024 study](study_impact.md) for changes to S1 File, the Figure 8 isolate comparison and the limits of rechecking the statistical screen.

## Evidence files

The [pair ledger](../../src/static/blount-2012-zdb564-pairs.csv) contains the 38 junction observations and 18 distinguishing observations with run and spot IDs. The [region totals](../../src/static/blount-2012-zdb564-region.csv) show each side separately. The [earlier RNA table](../../src/static/blount-2012-zdb564-rna.csv) supplies the denominators, filenames and checksums. I checked the RNA matches again directly by spot in the deposited files. Run `python tools/blount-2012/check_rna_labels.py` from the repository root for the [offline arithmetic checks](check_rna_labels.py). Those checks operate on the published aggregates and do not regenerate sequence data.
