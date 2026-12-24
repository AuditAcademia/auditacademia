# One of eight DNA elements was at 18.49%. The paper puts all eight at 2% or below.

**ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium, [Pan-cancer analysis of whole genomes](https://doi.org/10.1038/s41586-020-1969-6), Nature 578, 82–93 (2020).** [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025898/) · [Follow the citations](trace.md) · [Reproduce the results](reproduce.md)

Open Supplementary Table 7. Go to row 24. Three numbers describe the same DNA element at 2q24.1. Each answers a different question.

| Column | Question | Result |
| --- | --- | ---: |
| J | How common was this insertion among the alleles measured in the donors? | 18.49% |
| K | Among tumors with retrotransposition activity, how often was this source active? | 1.72% |
| L | When active, how many transductions did it average? | 6.44 |

A transduction carries nearby DNA to another site. That extra sequence helps identify the source. The authors call one group of sources **Plinian**. After identifying outliers, they use a rate above five and activity in fewer than 2% of the active samples to define this group. Row 24 qualifies. There is no requirement that the insertion itself be rare.

**The tested variable matters.** Page 90 defines MAF as minor allele frequency. Page 91 describes all eight Plinian elements as having MAF no higher than 2%. Seven meet that description. The exception is visible in Extended Data Fig. 12c. Its allele count is 974.

## Which frequency gives the published P value?

An insertion present on every measured copy has an insertion frequency of 100%. The alternative is absent, so its minor allele frequency is zero. Three of the eight Strombolian elements fall in exactly that category. Replacing each frequency *f* with the smaller of *f* and *100 − f* changes their ranks.

| Same eight versus eight loci | Mann–Whitney U | Two-sided P | Exact label permutations |
| --- | ---: | ---: | ---: |
| Insertion frequency, as plotted | 63 | 0.001315 | 4 / 12,870 |
| Minor allele frequency, as named in the text | 39 | 0.493563 | 6,488 / 12,870 |

I reconstructed the activity labels of **all 114 loci** using the stated clustering rule. All matched. The tests use the same group order, tie adjustment and continuity correction. As a second check I enumerated every eight-against-eight assignment and counted rank sums at least as far from their null mean in either direction. This is a sensitivity check assuming exchangeable labels. The loci share a discovery cohort.

**What holds up** is the group difference in how common the insertions were. The printed P value fits the figure. It does not support the same finding for minor allele frequency. A weak test result on that second scale cannot establish equality. Neither comparison dates the insertions or measures historical selection.

There is a separate arithmetic check. The authors report 1,075 of 2,814 donors carried at least one Plinian element, or 38.2%. All eight insertion frequencies are below 50%, so each is also the minor frequency. If all eight were at most 2% in the same fully observed diploid cohort, even giving every copy to a different carrier would cover at most 8 × 2 × 2% = 32%. This illustration assumes common coverage. The direct row check does not require that assumption.

[See all 16 values and both tests](audit.txt) · [Check the calculations](audit.py)

## What happened to tumors with a zero?

An average among people with a finding can be useful. It answers a different question from the average for everyone examined. The caption of Figure 2a explicitly restricts each square to tumors with at least one event. The prose on page 84 gives averages per tumor without making the changing denominators equally clear.

| Inferred drivers | Fraction positive | Mean among positives | Mean including zeros |
| --- | ---: | ---: | ---: |
| All types | 91% | 4.6 | about 4.2 |
| Coding point mutations | 76% | 2.6 | 1.985 |
| Noncoding point mutations | 25% | 1.2 | 0.304 |

Page 85 gives **785 noncoding out of 5,913 driver point calls**. That leaves 5,128 coding. Dividing each count by the caption’s 2,583 patients gives the last two entries. The figure independently gives 25% × 1.2 = 0.30. Using 1.2 per person across the entire cohort would imply about 3,100 events. The open ICGC catalog shows the same distinction, with 483 noncoding records among 397 positive samples. It does not cover the entire cohort.

For all types, 0.91 × 4.6 = 4.186. Rounding of both labels allows roughly 4.118 to 4.255. The abstract’s **four to five** survives this check. Summing the five category averages after weighting each by its positive fraction gives 5.283. Even the lower rounding limit, 5.128, exceeds the all-event upper limit. Overlapping classes, collapsing related hits or different inclusion rules could account for this. A rule for counting combined events would settle it.

### What the drawing adds

I measured the six bars in the PDF and tested every integer denominator from 1 through 2,583. At each denominator I rounded to the nearest possible number of positive tumors and calculated the largest error across the six bar widths.

The best fit is **2,577**. The inferred coding and noncoding positive counts are 1,949 and 647. Multiplication by the separately measured square positions gives 5,128.3 and 785.0 calls. Alternatively, starting with the two published event totals and dividing by the graph’s estimated overall means gives denominators of 2,576.8 and 2,577.2.

Only one denominator fits within 0.002 PDF point. At 0.005 point there are 21 candidates. At 0.01 point the caption’s 2,583 is also possible. Those tolerances are sensitivity choices. Table S1 contains five Bone-Osteoblast entries and one Bone-Benign entry without records in the open catalog. The numerical coincidence does not identify the six or prove any exclusion. Either denominator yields about 0.30 noncoding calls per tumor.

[Inspect the measurements](figures.txt) · [Rebuild them](figures.py)

## How many tumors had no identified driver?

| Stage or display | Number without a call |
| --- | ---: |
| Figure 2a, if 91% positive is rounded and n = 2,583 | 220–245 |
| Text on page 86 | 181 |
| Supplementary Methods 7, after rescue and power checks | 169 |
| Final 5.3% on page 87, if n = 2,583 | 136–138 |

These can be stages of a changing analysis. I could not trace a common set of IDs from start to finish. The paper discusses four high-contamination cases and eight targeted TERT detections. Subtracting twelve from 181 gives 169 only if these are distinct, fully reclassified cases and other adjustments have no net effect. The last step still needs a further net change of 31–33 under the same denominator.

Three specific checks would help.

- **Which cases were excluded?** Figure 3a shows eight marks above 5% and nine exactly at 5%. Removing the three apparent bone positions leaves four, consistent with the bone exclusion in Methods 7. But marks also appear over the apparent AML column despite the stated absence of AML data. Panel b contains 190 point drawing operations for a caption of 181. Some marks overlap. The figure requires an ordering and inclusion key before assigning marks to patients.
- **Which disease definition was used?** Page 86 describes 35 myeloproliferative neoplasms affected by a missed JAK2 call. Table S1 has 23 MPN labels and Extended Data Table 1 lists 26. A broader or earlier grouping is possible. I would not subtract 35 from any of the rows above.
- **Which release supplied the count?** The open catalog linked from S4 is described by its distributor as a preprint table. Among 141 white-listed medulloblastoma samples, 46 lack a row there. Extended Data Fig. 4a shows about 43 in red and Fig. 3d specifies 42 in its analysis. Lack of an open row alone does not identify a driver-negative patient. The renal and pancreatic fractions of 19/43 and 18/81 reproduce in the bar chart.

The residual 5.3% is a reported classification outcome. I could not independently recover its numerator. No identified event and no biological cause are distinct statements.

## Checking the rest of the count table

Four large totals reproduce exactly from S1. Coding and noncoding subtotals also agree on every row for substitutions, multinucleotide changes and short insertions or deletions.

| Type | Numeric rows | Sum | Page 84 |
| --- | ---: | ---: | ---: |
| Single-base substitutions | 2,583 | 43,778,859 | 43,778,859 |
| Multinucleotide variants | 2,583 | 410,123 | 410,123 |
| Small insertions or deletions | 2,583 | 2,418,247 | 2,418,247 |
| Structural events | 2,558 | 288,417 | 288,416 |
| Retrotransposon insertions | 2,568 | 21,076 | 19,166 |
| Mitochondrial mutations | 2,548 | 8,185 | 8,185 |

The **19,166** is real in a different file. It is the number of event rows in the [companion study](https://doi.org/10.1038/s41588-019-0562-0), which analyzed 2,954 samples. Some rows name several samples. Counting one assignment per listed sample gives 19,465. The companion sample summary gives 19,455. The remaining difference is confined to seven prostate samples.

I joined the two sample summaries by exact tumor sample ID. For **2,568 numeric pairs** the totals are **21,076 and 17,573**. The first file is higher in 827 pairs, equal in 1,660 and lower in 81. Excluding prostate tumors leaves 20,154 versus 17,016. Sample mix alone cannot bridge the gap. Differences in filtering or event definitions need a release-specific crosswalk.

A useful positive control is the source-element table. Every one of the 114 counts reconstructed from S7 matches the corresponding source sum in companion Table 5. The 16 hot elements account for 2,440 of those 3,541 assignments. A different total, 3,669, counts the companion event rows labeled Orphan or Partnered after excluding deletions and duplications. The published 2,440/3,669 rounds to 67%. Establishing that the numerator and denominator count exactly the same unit would require linking source assignments to events.

[See the joins](catalogues.txt) · [Repeat the comparison](catalogues.py)

## Age, melanoma and the limits of the design

**Age.** With 2,554 known ages, raw substitution counts rise by 198 per year of age across patients. Allowing each histology its own baseline gives a shared slope of −131 (illustrative P = 0.284). Omitting just the five largest burdens gives +70 within labels. Using log counts also gives a positive slope. Of 26 groups with at least 20 known ages, 22 have positive slopes. These checks support a pooled association and show why the raw slope cannot be treated as a universal rate or as evidence of a reversal. The paper compared different patients at diagnosis.

**Melanoma.** Table S6 names CCND1 in 11 of 21 acral or mucosal tumors and 10 of 86 cutaneous tumors. The amplification flag gives 11 and 8. Rows 44 and 60 explain the difference. These are different endpoints and the printed 19 amplified among 21 involved tumors checks out. I can identify 65 rows explicitly mentioning chromothripsis, or 66 classified rows when including the amplification of unknown cause. The event-level map is needed to recover the stated 89 events unambiguously.

**Timing.** A substitution duplicated by a gain should appear on multiple copies if those copies persist. The acral examples have few such substitutions in the amplified regions. This supports a local relative ordering under the model. It does not date the first abnormal cell or establish the order of every genome-wide change.

**Detection versus cause.** Supplementary Methods 8 assigns likely drivers using known alterations, estimated excess and ranking rules. With the known-mutation step withheld the benchmark recovers 982 of 1,032 known positive observations, representing 468 unique variants in the positive set. It also rejects all 12 known benign observations. Larger benign panels were tested separately for the rule-based component. Recovering known labels measures classification. Whether a particular call initiated a particular patient’s lesion remains untested.

The authors explicitly discuss technical misses and offer chromosome sufficiency as a hypothesis. The comparison does not track prior injury, inflammation or microbial exposure alongside early genomic changes in the same tissue. Those alternatives are also untested here. A dated series with common detection rules and matched unaffected tissue would help distinguish competing histories.

### Smaller checks worth fixing

Table S10 lists 5,436 read lengths. Its 75th percentile is 101 bases under either standard quartile convention. The summary says 112. The median of 101 and the statement that about 93% were 100 or 101 reproduce. Of 48 precision, sensitivity and F1 entries in S18–19, one falls outside nearest-hundredth rounding. The S19 upper panel gives DKFZ sensitivity as 0.77, while 14,627/18,844 = 0.7762. Supplementary Fig. 19 describes four folds and Methods 1.4 describes five after a holdback. A split manifest would distinguish different evaluation stages.

The checklist flags several consequences of the same discrepancy. They are not independent errors. The [2023 correction](https://doi.org/10.1038/s41586-022-05598-w) concerns affiliations. None of these comparisons establishes intent.
