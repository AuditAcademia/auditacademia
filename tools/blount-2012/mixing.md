# Did ZDB107 contribute reads to other libraries?

**The pattern favors some mixing involving material closely related to ZDB107.** In particular, the ZDB87, ZDB83 and ZDB111 files contain a minority of reads matching ZDB107 at sites where none of the other 28 published lists reports that change. ZDB564 has a different pattern. The evidence does not establish a particular stock as the source, a route of transfer, the time of transfer or the origin of the two junction reads in ZDB87.

The consequence is local. Treat isolated reads in these libraries cautiously. The majority calls and the association of the duplication with citrate use hold up. These tests use existing data and do not constitute a second sequencing experiment.

[Study](https://doi.org/10.1038/nature11514) · [NCBI file metadata](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR098034,SRR098035,SRR098038,SRR098039,SRR098289) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-2.pdf) · [Table 2 archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-3.zip) · [Earlier read audit](provenance.md)

## One flow-cell code on five separate lanes

The NCBI original filenames follow the form `30KR6AAXX_3_1_pf_ZDB107.fastq.gz`. The corresponding archived read names begin with the same code and include the matching lane. These two fields come from the same submission. All five are 36-base single-end libraries. The original filenames give much stronger evidence for a shared flow cell here than the ambiguous machine string in the two generation-30,000 files. Neither ZDB16 nor ZDB357 is in this group.

| Sample | Generation | Archive run | Lane | ZDB107 only, 47 sites | Shared late markers, 116 sites | Exact junction reads |
|---|---:|---|---:|---:|---:|---:|
| ZDB83 | 34,000 | SRR098034 | 1 | 10/1,000 | 41/2,748 | 51 |
| ZDB87 | 34,000 | SRR098035 | 2 | 7/1,124 | 19/2,838 | 2 |
| ZDB107 | 38,000 | SRR098038 | 3 | 1,005/1,043 | 2,622/2,731 | 64 |
| ZDB111 | 38,000 | SRR098039 | 4 | 19/1,111 | 48/2,768 | 0 |
| ZDB564 | 31,500 | SRR098289 | 8 | 0/1,048 | 17/2,753 | 19 |

Fractions count matching observations among reads meeting the strict rule at selected sites. They do not measure the fraction of cells in the flask. Sample labels follow genomic Table 2. Supplementary Tables 1 and 4 disagree about the phenotypes of ZDB83 and ZDB87. Reversing those two labels would not explain the signal across the five libraries.

## What makes the pattern unusual?

1. **The first 47 sites.** The four libraries other than ZDB107 contribute 36/4,283 matches versus 15/30,477 elsewhere, a 17.08-fold ratio. Restricting the comparison to the other nine libraries with 36-base reads gives 0/3,439. Zero observed is not a zero background rate.
2. **A separate set of 116 sites.** I used all usable sites listed in exactly ZDB107 and REL10979, or those two and ZDB96. Of the initial 54 + 64 sites, two fall inside a published ZDB107 deletion. Omitting both across every library gives 125/11,107 versus 37/78,417, or 23.85-fold. The outside group excludes all three known carriers. The four same-flow-cell libraries have the four highest fractions among 26 eligible samples under each of the four counting rules. Omitting each of the four in turn leaves a 19.57–27.40-fold strict ratio. These markers share ancestry. They provide a separate site check on the same libraries, without identifying a unique donor.
3. **Alternatives to mixing.** In the four libraries, 161 observations across the two sets match the specified change and only one supports either of the other two nonreference bases. ZDB87 alone has 26 matches at 25 sites on 21 imaging tiles, with 14 in one orientation and 12 in the other. None of the 161 has an identical quality string among the 3,627 strict matching ZDB107 observations. A single faulty spot or verbatim copying from those records is a poor explanation. Correlated errors, processing artifacts and unrecorded variants remain possible. These checks are exploratory. Treating every observation as an independent sample would overstate precision.
4. **Which way did it go?** Of 20 sites listed for both ZDB87 and ZDB111 but absent from the ZDB107 list, 19 are outside the ZDB107 deletion mask. In ZDB107 there are 8/439 matches across six sites compared with 5/10,229 in 19 outside libraries carrying none of those changes. Neither ZDB87 nor ZDB111 owns those markers exclusively. The signal goes both ways at the lineage level. It cannot tell us that a transfer occurred in both directions or distinguish preparation, sequencing and data handling.
5. **The exception.** ZDB564 has no strict match at the 47 ZDB107-only sites. It has 17 at the shared sites and 8/3,054 at sites listed only for REL10979. This weakens a single-source explanation. It does not identify REL10979 as the source.

## Could this explain the junction reads?

For a sensitivity calculation, suppose all matches at the 163 sites in a comparison library came from a representative subsample of ZDB107 reads. Divide the comparison’s match fraction by 3,627/3,774 in ZDB107, multiply by the ratio of total library read counts, then multiply by ZDB107’s 64 junction reads. For ZDB87 this gives 64 × (26/3,962) ÷ (3,627/3,774) × (7,447,770/7,046,631) = 0.46 expected junction reads. The 47-site calculation alone gives 0.44.

| Library | Expected under that assumption | Observed |
|---|---:|---:|
| ZDB83 | 0.97 | 51 |
| ZDB87 | 0.46 | 2 |
| ZDB111 | 1.34 | 0 |
| ZDB564 | 0.33 | 19 |

An expectation is not an upper bound. The two ZDB87 reads could arise under low-level mixing. The markers and junction occur on different reads, so we cannot assign the two to a source. The same scale of uniform mixing falls far short of the strong signals in ZDB83 and ZDB564. Local depth in those two isolates is 3.71× and 1.96×. The model is illustrative. Unequal representation across regions or another source could change the expectations.

## Does the paper change?

- **Majority calls.** Table 2 and the individual lists agree on 451 reported substitution positions across 29 isolates. Eight positions failed the earlier uniqueness rule. Among 443 × 5 = 2,215 sample–site combinations, 11 overlap that sample’s own listed deletions. At the remaining 2,204, the expected base has a strict majority under all four rules. This includes 343 listed substitutions and 1,861 reference calls. Using depth of at least five under the strict rule without a deletion filter gives 2,200/2,200. This comparison does not cover unreported sites, structural changes or every aspect of the original pipeline.
- **Late mutation accumulation.** For the published mutS stop marker the strict counts are 5/5, 22/23 and 7/7 in ZDB96, ZDB107 and REL10979. None of the remaining 26 libraries has a strict supporting read for this marker. Figure 1’s three late totals are 222, 287 and 401 events at 36,000, 38,000 and 40,000. Removing the middle point leaves the fitted slope of 44.75 per thousand generations unchanged by construction. Only two endpoints remain, so there is no residual information for assessing fit.
- **Removing entire libraries.** Excluding ZDB83, ZDB87 and ZDB111 leaves strong junction and depth evidence in eight of eight positives versus none of 18 comparisons. Also removing ZDB107 leaves seven versus none. Removing ZDB564 as well leaves six versus none. Under the strict junction rule the final ranges are 13–115 versus 0–1, with local depth 2.21–8.60× versus 0.88–0.98×. The earliest retained positive genome moves to 32,000. Supplementary Table 4 separately lists ZDB565 and ZDB566 as phenotype and junction positive at 31,500. The [2008 phenotype screen](https://doi.org/10.1073/pnas.0803151105) also reports citrate use then. Whole-population tests in Table 3 remain a different measurement.
- **Figure 1 timing.** Pruning the five tips, collapsing unary branches and refitting the two-rate clock moves the first two major split estimates from 12,182 and 18,415 to 12,102 and 18,355 generations. The fast branch rate changes from 44.37 to 41.54 events per thousand branch generations. This rate and the three-point regression slope are different quantities. The dates assume the remaining tree structure and do not identify when the duplication first arose.

**One lookup discrepancy matters for replication.** Nine of the ten genomic positions in Supplementary Table 10 match Table 2 directly. For the C3 arcB marker, Table 10 gives 3,288,026 and Table 2 gives 3,288,025. The C2 marker agrees across the tables. Its distance to the C3 marker in Table 2 is 28 positions, matching the reported gene-position gap of 236 minus 208. Using the Table 2 row for C3, all 50 comparisons across ten markers and five libraries agree by strict majority with at least eight observations each. The discrepancy affects lookup by position. It does not demonstrate a clade reassignment or establish sample mixing.

The original lane assignments and preparation records, plus an independent library from the same archived material, would help distinguish a stock mixture from a later processing effect. Nothing here establishes intent.

## Audit files

[Site counts](../../src/static/blount-2012-sites.csv) contain one row per sample and usable site. The ordinal is one-based in the sorted set of 451 substitution positions in Table 2. The listed flag follows the Table 2 presence mark. The deletion flag uses that sample’s published deletion intervals. For each rule, the three count columns give the listed alternate, the reference and the other two bases combined. Definitions of the four rules are in the [original methods](provenance.md). A fixed ZDB107 deletion mask keeps the 116-site comparison identical across libraries. Applying an additional mask for each recipient changes the outside denominator by one.

[Matching spot summaries](../../src/static/blount-2012-matches.csv) cover the 161 strict observations in the four comparison libraries. Their run and spot numbers refer to NCBI’s normalized archive. The quality equality column compares all scores in order, with no tolerance. The [checker](check_mixing.py) reproduces the arithmetic from summary data. It does not re-extract reads. The [clock sensitivity script](clock_sensitivity.py) uses the same two study files and dependencies as [clock.py](clock.py).

```text
python -I -X utf8 check_mixing.py
python -I -X utf8 clock_sensitivity.py /path/to/source
```
