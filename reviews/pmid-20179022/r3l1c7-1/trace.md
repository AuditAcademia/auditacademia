# What the melanoma counts can settle

[Berger et al.](https://genome.cshlp.org/content/20/4/413) measured RNA in cultured material. Their work supports discovery of real molecular differences. The abstract goes further by treating the high estimated number of changes as support for a leading role in progression. A change can be measured accurately after disease has spread without having caused that spread.

## Who supplied the evidence?

The acknowledgments name Novartis research institutes, Starr and Adelson as funders. Novartis groups also supplied cell-line RNA. Those relationships deserve disclosure. They do not explain the observed counts or establish intent.

[GSE17593](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17593) contains 41 assay records. The nine exon arrays omit MeWo. The 18 SNP arrays include three melanoma sources and fifteen HapMap references. The RNA series contains twelve melanoma lanes from ten sources and two K-562 libraries. MeWo has three lanes of one library. The paper separately reports normal DNA from three patients. Two sources supplied paired genotyping for the selected coding changes. The absence of matched normals from the SNP array series says nothing by itself about the separate genotyping assays.

The eight short-term cultures came from stage IV tumors, with 10–18 passages before RNA measurement. Two additional specimens were established lines. The separate 70 primary tumors contribute the deletion comparison. Neither the 90 additional samples nor the 70 primary tumors increase the number of paired sources behind the mutation spectrum.

## Follow the read pairs

For the first K-562 lane, 3,996,241 divided by 15,507,719 is 25.77%. The complement includes duplicates and other alignment filters. It is misleading to describe the whole remainder as unmapped. The printed 8.8 million intermediate count is purity-filtered. S1 gives total, mapped, oriented and duplicate-filtered counts without that intermediate column.

Take MeWo lane 1 once and each other melanoma source once. The total is 142,158,163 pairs, averaging 14.216 million. Both ends map uniquely in 48,999,463 pairs, of which 47,572,166 have the expected orientation. After duplicate removal, 30,578,626 remain for variant work. Different reads enter fusion discovery. The deposited [RNA files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20156) contain the orientation-filtered counts. All fourteen files reconcile with S1 rows 20 and 22. They do not permit an independent census of what failed initial alignment.

## Could MeWo simply have had more chances?

S5 gives MeWo 361 of 721 novel protein-changing calls. One lane alone supports 356 of those sites with two or more observations of a nonreference base. At 345 sites the same alternative is seen at least twice in each lane. Requiring five per lane leaves 241. The common signal is substantial. These are checks at sites selected after discovery. Only a full equal-depth rerun with comparable callable territory could estimate the effect of additional opportunity on discovery. A shared library artifact could repeat, and normal DNA would still be needed to classify origin.

## Where the 95% stops

The Methods give 103 coding designs including 95 nonsynonymous, plus two MeWo checks. The paper reports eight technical failures and 29 somatic coding changes, including 27 missense. S5 covers only the protein-changing calls. Among its 88 labeled rows, 27 are somatic, 50 germline, two uncertain as to origin, eight bad assays and one failed validation. The two genotyped MeWo calls have blank status. The 27 of 77 with an assigned origin are 35.1% of this selected subset. Dividing by 721 would answer a different question. The data do not identify 459 inherited changes or a precise inherited fraction across the list.

For an illustration, take all eight bad assays from the 103 and treat both uncertain calls as present in tumor with origin unresolved. Assume each of 95 paired nonsynonymous designs corresponds to a separate S5 row. That leaves seven missing nonsynonymous outcomes and eight synonymous ones. A possible completion with two synonymous somatic, nine more germline and four more failures gives 90/95 tumor positives and 59/88 classified as germline. These round to 95% and 67%. Moving one missing failure to germline gives 91/95 and 60/89, above 95% and rounding to 67%. The former fits the rounded Methods figure, the latter the strict Results inequality. Neither is a recovered laboratory record. The two extra MeWo checks have no paired normal and are outside this illustration.

Even within the two matched cultures the somatic proportions are 16/60 and 11/17 among classified rows. Their descriptive two-sided Fisher comparison gives 0.00799 if calls are treated as exchangeable. Multiple calls per selected culture undermine that assumption. The observed 27-to-2 mix of missense and synonymous outcomes also comes from a panel already containing 95 nonsynonymous designs out of 103. It cannot identify selective advantage.

## Real sequence evidence, two inconsistent labels

The Supplementary Table S5 positions are uniformly one greater than those in Table 3. A zero-based versus one-based convention fits all 27 position numbers. Interpreting S5 as one-based recovers the stated alternate in at least five nonduplicate RNA observations at each site. Recounting the same RNA does not recheck the independent paired DNA assay.

* **SETX.** At chr9 position 134129889 in M000921, 15 reads support G and seven support A. Table 3 places the change on chromosome 8. Its numeric position 134129888 on chromosome 8 has hg18 base T under one-based indexing or C under zero-based indexing. Neither matches the printed reference G. There are no qualifying reads at either chromosome 8 interpretation. Absence of coverage alone would be inconclusive.
* **TNFRSF14.** A valine codon starts with G. A single C→T or its complement G→A cannot turn a valine into leucine under the [standard genetic code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG1). The local reverse-strand triplet GTC would become ATC, compatible with V20I in S5. A corrected transcript key would resolve the label V20L in print.

## Is a bigger fraction a faster rate?

Among 27 missense calls, 23 are C→T or the reverse complement. Both cultures show the pattern. At 21 of the 23 the affected C has a neighboring C or T. In the 50 germline rows, the most supported alternate gives this type at 26, with a neighboring pyrimidine at 17. In MeWo, 276 of 361 have that direction and 263 of the 276 have the neighboring context. These last two counts use RNA evidence to infer the change at listed sites. The MeWo calls lack matched origin classification.

This supports [UV compatibility](https://pmc.ncbi.nlm.nih.gov/articles/PMC4294947/). The counts are conditioned on expressed, selected coding sites. They do not control sequence opportunities, supply a complete spectrum of double substitutions or date exposure. The paper's 86% of 29 implies 25 of 29, consistent if the two synonymous calls both qualify. With an independent fixed 41% probability and independent sites, the exact two-sided binomial P would be about 0.00000090. The underlying non-skin count table and independence assumptions would be needed to reproduce the stated homogeneity test itself.

Start with 41 changes of interest and 59 others per fixed amount of DNA. If the new total is 100, 86 and 14 give 86%. If the other count stays at 59, the new total must be 59/0.14 = 421.43 and the first count becomes 362.43, about 8.84 times 41. Both descriptions give 86%. The shares alone constrain the relative multiplier, leaving the total free.

There is separate information about rates. Approximately 130 novel calls times a 30% somatic share divided by 4,687,155 callable coding bases gives 8.32 per million. Dividing by the reported 0.75 relative sensitivity gives 11.09 per million. This makes the published scale plausible. It cannot tell us the actual per-sample weighting or reconstruct the nine-sample rate. The Results distinguish 11 overall and eight without MeWo. The Discussion calls eight an average. A complete ledger could settle the calculation.

## A change in evidence strength reaches later reviews

The [2012 review](https://doi.org/10.1111/j.1755-148X.2012.00975.x) describes the ten as short-term cultures and combines RNA and SNP work. The underlying SNP data cover three melanomas. It preserves the negative follow-up in 90 and counts seven CDK2–RAB5B readthrough detections. It uses 294 as the protein length where Berger prints 298. Check the transcript before reusing either number. The [2016 review](https://doi.org/10.1111/pcmr.12459) uses four of ten. Both papers cite Berger directly and share a coauthor. Neither is a new observation.

Berger Table 2 and Figure 5 explicitly distinguish four strong cases and three with one supporting pair. The two highest CDK2 expression values are in the latter group. S4 row 5201 yields means of 483.0 and 88.6 for seven versus three, 426.0 and 323.8 for four versus everyone else, or 426.0 and 88.6 for four versus the three with no evidence. Absolute differences at least this large occur in 5/120, 132/210 and 2/35 allocations respectively. Reclassifying uncertain cases as negative is a sensitivity check. The paper never reports these permutation tests. Finding a junction can itself become easier as RNA abundance rises. An independent measurement of stability would test the proposed mechanism.

## What the supplied Maher article adds

[Maher et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2725402/) is the Nature study cited as Maher 2009a in Berger. The attached 42-page supplement, Table 4 on page 13, has 10 validations in 15 cross-platform nominations. Main manuscript page 3 reports zero confirmations in 16 selected discarded candidates. That small check cannot certify every discarded candidate. The broader Table 7 on page 17 contains five Class V readthroughs. One, WDR55–DND1, is also a validated RWPE candidate from a benign immortalized line in Table 4. Maher reports SLC45A3–ELK4 in seven of twenty metastatic prostate tissues with no corresponding DNA alteration detected by FISH. These observations distinguish joined RNA from a demonstrated chromosome rearrangement or cancer specificity.

There is a naming issue even before comparing studies. Page 3 of the supplied author manuscript reverses the order of both HJURP pairs and the ZNF pair relative to the explicit 5′ and 3′ columns of supplementary Table 4, ranks 1, 3 and 5. Table 7 also lists ZNF649–ZNF577, INPP4A–HJURP and HJURP–EIF4E2. Names in prose should be checked against directed records before matching junctions. This discrepancy does not establish additional reciprocal products or alter the 10 of 15 count.

## What evidence would change the interpretation?

For the eleven Berger fusion transcripts, S3 reports nine products with sequence fields, one unsuccessful GCN1L1–PLA2G1B test and no PARP1–MIXL1 entry. All eleven have reported RNA confirmation. The subsequent screen reports no repeat of an exact junction among 90 additional cultures or lines. Assuming independent comparable samples and perfect detection, solving (1 − p)^90 = 0.05 gives 3.27% for a single prespecified junction. A negative screen cannot exclude other exons, partners or low expression. Figure 4B tests co-deletion in a different series. It never counts the recurrence of the RB1 junction. The Methods describe a deletion as exceeding −0.3. Clarifying the direction of the comparison and supplying the marker values would let readers reconstruct those classifications. A wording issue alone cannot establish what the actual code did.

To compare tissue injury, inflammation, microbial involvement, treatment effects, changes during culture and tumor-intrinsic events, look for time-ordered clinical records, matched uncultured tissue and independent exposure and outcome measurements. None of these models can be credited simply because another is underdetermined. No microbial or inflammatory data linked to these calls were identified. The deposited human-aligned reads cannot diagnose or exclude contamination. The results establish neither a microbial cause nor a dominant role for point changes in progression.
