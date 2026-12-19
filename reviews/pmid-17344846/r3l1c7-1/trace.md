# Where the driver numbers went

## Shared specimens, expanded analysis

[Stephens et al. (2005)](https://www.nature.com/articles/ng1571) screened breast tumors and lines. [Greenman et al. (2006)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569711/) used those data to illustrate a selection model. The [companion review](../../pmid-16783027/r3l1c7-1/README.md) separates 16 tissues and nine lines and tests each omission.

[Greenman et al. (2007)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2712719/) cite the method as reference 13. Supplementary Methods, pp. 2–5, adapt it to 14 substitution types. The [specimen, gene and class comparison](../../pmid-16783027/r3l1c7-1/results/links.csv) finds 85 of 89 earlier substitutions, including 52 from PD0119a and all 18 stop or splice changes. Two coding labels differ on closer comparison, including one of the 18. S3 retains the 16 breast tissues and eight lines. This is documented overlap in observations and method. The additional cancers give the larger study a different evidence base.

The article estimates 158 driver mutations across 119 genes and 66 samples. The discussion rounds **genes** to about 120. The result depends on the pooled estimate of selection. It does not identify which 119 genes carry drivers. The published interval for driver mutations is 63 to 246. Replicating the conversion from the fitted rate leaves the fit itself open to examination.

## A database incorporated the rankings

[Richardson et al. (2009), MoKCa](https://pmc.ncbi.nlm.nih.gov/articles/PMC2686448/), reference 11, repeat 921 substitutions, 763 estimated passengers, 158 estimated drivers and 119 genes. They explicitly assign Greenman’s selection pressures and ranks to genes. Figure 1 shows the sortable list. This is direct use of the estimates in an annotation resource. Its reported rankings do not independently verify the gene assignments.

The [recalculated S5 results](results/rank_checks.csv) support the printed probability calculation. NTRK3 illustrates why users need the intervals as well as the ranks. Its point rank is ninth but its interval reaches the bottom of the list. The only extra nonsilent count compared with the single-base records is in MAP3K14, already at the bottom. I found no evidence that the two rate denominator discrepancies changed the rankings or the database.

## Three different uses in later papers

* [Pleasance et al. (2010)](https://www.nature.com/articles/nature08658), p. 192, cite the 2007 and 2006 papers as references 6 and 18 for a comparison of nonsynonymous and synonymous substitutions. They report a ratio of 1.78 with p = 0.5. COLO-829 already appears in [the 2007 roster](results/sample_counts.csv). Genome-wide sequencing broadens the coverage of the same named line. It supplies no independent donor.
* [Kan et al. (2010)](https://www.nature.com/articles/nature09208) cite the 2007 paper as reference 4 in the history of targeted screening. Their own statistical adjustment for multiple tests raises a [separate question](https://auditacademia.org/t/kan-2010.reuse.screen/). A citation does not establish transfer of the breast denominator or the 2007 rankings.
* [Garraway and Lander (2013)](https://doi.org/10.1016/j.cell.2013.03.002), PDF pp. 2 and 5, discuss the rationale for kinase panels and the relative scarcity of highly recurrent kinase mutations. A rare recurrent hit and a model-based estimate of genes with at least one driver are different quantities. These passages do not establish direct reuse of a disputed rate or show that a single paper determined later research programs.

The key missing records are the callable bases for each specimen, the 14 opportunity tables used for the model, and the fitted code or full output. They would allow a comparison of recalculated rates, a new selection fit without the extreme specimens and a check of whether any rankings in later resources would change.
