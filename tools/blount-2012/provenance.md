# Can four reads date a duplication?

**No.** The early libraries contain four exact matches. Their instrument records suggest each may have shared a sequencing run with a later positive isolate. We cannot assign those reads to a source or date the duplication to generation 30,000. The first historical isolate with substantial junction and depth support remains ZDB564 at 31,500.

[Published comparison](https://auditacademia.org/t/blount-2012.reuse.replicates/) · [Original counts and file digests](../../src/static/blount-2012-reads.csv) · [Read records](../../src/static/blount-2012-spots.csv) · [Cycle summaries](../../src/static/blount-2012-cycles.csv) · [Marker summaries](../../src/static/blount-2012-marker-check.csv)

Run `python -I -X utf8 check_provenance.py` with Python 3.10 or later. The checker recomputes the comparisons from the summary files. It does not re-extract the archives. The 29 libraries, file identities and original junction counting rule are documented in the [main audit](README.md). The checks below use the same 364,272,106 historical single-end reads. Exclude the two extra paired libraries and the six replay isolates.

## What the archive records

[ZDB16](https://www.ebi.ac.uk/ena/browser/view/SRR098031) and [ZDB357](https://www.ebi.ac.uk/ena/browser/view/SRR098280) are single isolates from clades C1 and C2 in [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-2.pdf#page=6). Neither sample represents a random draw of millions of cells from the original flask. Their reads are repeated observations of DNA from the isolate libraries.

I checked the NCBI run records, ENA submission fields, archive metadata and original spot names. The records point to MSU submission SRA026813. ENA lists no submitted file paths for these 37 runs. Archive loading, release and copy dates cannot date sequencing. In the [older name format](https://www.ncbi.nlm.nih.gov/sra/docs/submitformats/), the string before the lane is ambiguous here. Thirteen libraries carry `HWUSI-EAS1599_1`. Lane 1 occurs in two and lane 3 in three. Even the full instrument names including lane, tile and coordinates recur. Among the first 100,000 spots in each file, ZDB16 and ZDB158 share 3,895 names, with different base calls for 3,872. ZDB357 and REL1166A share 3,611, with different calls for 3,590. These names cannot uniquely identify a sequencing event across files.

I read the archived spot names and quality strings with NCBI SRA Toolkit 3.4.1, then independently checked the six low-count spots against the NAME, SPOT_GROUP and QUALITY columns with vdb-dump. All six spot group fields were empty. The two early isolates each have two distinct tiles and two offsets, with both reads in one orientation per isolate. The weak reads CSV repeats a spot for each comparison. Count distinct run–spot pairs.

| Sample | SRA spots | Bases on either side, oriented to reference | Lowest quality per read | Positions below Q20 |
|---|---|---|---|---|
| ZDB16 | 10181157, 15505594 | 25+10, 20+15 | 23, 27 | 0, 0 |
| ZDB357 | 2090017, 15673479 | 24+11, 27+8 | 6, 9 | 8, 5 |
| ZDB87 | 452171, 5341007 | 12+24, 23+13 | 31, 17 | 0, 1 |

The four 35-base sequences each recur in both [CZB154](https://www.ebi.ac.uk/ena/browser/view/SRR098026) and [ZDB143](https://www.ebi.ac.uk/ena/browser/view/SRR098040). With at least eight bases on either side, only 20 starting positions per orientation qualify. None of those comparisons also matches all 35 quality scores. This weighs against a verbatim copy of a deposited read record. DNA mixed before sequencing could acquire a different set of quality scores. Good base quality alone cannot identify the sample.

## Two possible batch groupings

For each cycle divide the sum of Phred scores by the number of reads. Take the 34 successive differences between the 35 means. For each pair of libraries under the same instrument string, average the absolute difference between corresponding steps. Smaller values indicate more similar changes. The following lists show the three closest libraries and the next one. Lane and study outcome were excluded from the distance calculation.

| Query | First | Second | Third | Fourth |
|---|---|---|---|---|
| ZDB16, lane 3 | ZDB199, 0.0691 | ZDB477, 0.0879 | CZB154, 0.1053 | ZDB143, 0.1580 |
| ZDB357, lane 1 | ZDB200, 0.0662 | ZDB158, 0.0839 | ZDB143, 0.0905 | CZB154, 0.1481 |

The same sets of three recur with odd steps, even steps, each single step omitted and the fraction of scores below Q20 in place of mean quality. These are related comparisons from the same observations. Three neighbors is an exploratory choice. With only the closest one or two, neither list includes a positive. Similar chemistry or processing could produce similar profiles on different runs. A unique flow-cell and lane manifest could settle co-sequencing. Library preparation batches are a separate question.

## Does the rest of each library resemble a positive?

I compared the [published substitution lists](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-3.zip) by reference position and allele across the 29 historical isolates. All nine positives share 32 substitutions outside the duplicated interval. For each comparison isolate I kept only those absent from its published list. Only two of the 32 are absent from all 20 comparison lists. Absence from a list is not proof of absence in every cell.

The marker file reports four rules for each comparison. The window count requires the eight reference bases on both sides of the recorded position. The full count also requires agreement over the rest of the read. The Q30 versions require at least that quality at the variable position. I counted both orientations and excluded ambiguous contexts. Of 451 reported substitution sites, eight failed the uniqueness check. All 32 shared sites passed. The total includes the listed supporting base, reference and both other bases. These are read observations at selected sites, with uneven depths and overlapping lineage histories. They are unsuitable for estimating cell frequencies or assigning formal probabilities of contamination.

| Sample | Sites tested | Window | Full read with Q30 | Sites with strict matches |
|---|---:|---:|---:|---:|
| ZDB16 | 19 | 5/1,055 | 5/707 | 4 |
| ZDB357 | 14 | 2/791 | 0/431 | 0 |
| ZDB87 | 14 | 9/422 | 3/329 | 3 |

ZDB16 has one strict match at the two exclusive sites combined, out of 41 observations. ZDB357 has zero of 28. Ten of the 17 comparison isolates without any exact junction reads have at least one strict match on the broader panel. ZDB477 has six in 776 across the same 19 sites as ZDB16. CZB154 has no substitution unique to itself among the 29 lists. For the three unique to ZDB143, ZDB357 has zero matches in 130 strict observations. The off-junction markers and junction are on different reads. We cannot link them to the same molecule.

## A separate reason to investigate mixing

The [follow-up comparison](mixing.md) checks the original filenames, a separate set of 116 markers, the reverse direction and the effect of removing all five libraries.

Three isolates have more than five substitutions exclusive to their published list. I compared each such panel across the other 28 libraries, grouped by exact machine string. The file also includes the three-site ZDB143 check. The comparison is exploratory and the machine strings vary in specificity.

| Source list | Usable sites | Other libraries with same prefix, full Q30 | Other prefixes, full Q30 |
|---|---:|---:|---:|
| ZDB107 | 47 | 36/4,283 | 15/30,477 |
| ZDB96 | 51 | 1/1,494 | 21/39,516 |
| REL10979 | 129 | 1/2,461 | 58/99,494 |

The ZDB107 pattern stands out. Under `30KR6AAXXLesnki_set_1_2`, ZDB107 is lane 3. ZDB83 in lane 1 contributes 10 matches across nine sites. ZDB87 in lane 2 contributes seven across six sites. ZDB111 in lane 4 contributes 19 across 15 sites. ZDB564 in lane 8 contributes zero. The looser window comparison gives 54/5,657 versus 92/49,486. Shared processing, sample mixing, unreported minority variants and correlated errors merit consideration. The comparison cannot identify a transfer, its direction or its stage. **Neither 30,000-generation isolate carries this prefix.**
