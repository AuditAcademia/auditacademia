# Two lung cancer analyses found 11 genes. Only eight names match.

Question: The same 178 participant codes appear in both analyses. Follow the names that changed, a three-point bonus and the difference between 88-fold and 1,000-fold.

Finding: In Lawrence and colleagues’ 2013 study , one test returned 450 genes in lung squamous cancers. A newer test, MutSigCV, returned just 11. The investigators wanted to distinguish genes that stand out because of their role in a tumour from genes that happen to collect more mutations.
The Broad Institute’s April 2015 analysis also returned 11. We compared the codes for the collection site and participant in each set. All 178 matched. Three names went out and three came in.
An earlier 2012 TCGA paper used these same participants and described the method as forthcoming. The later Broad report names version 0.9. Its files contain 48,183 nonsilent calls and ten in flanking regions, compared with 50,881 and 70,201 in the demonstration. The maximum number of neighbouring genes used changes from 50 to 20. These are comparisons on overlapping data with several differences at once.

Sources: https://doi.org/10.1038/nature12213, https://pmc-oa-opendata.s3.amazonaws.com/PMC3919509.1/NIHMS471461-supplement-1.pdf, https://pmc-oa-opendata.s3.amazonaws.com/PMC3919509.1/NIHMS471461-supplement-3.xls, https://software.broadinstitute.org/cancer/cga/sites/default/files/data/tools/mutsig/LUSC.MutSigCV.input.data.v1.0.zip, https://raw.githubusercontent.com/genepattern/MutSigCV/617dca00a780ad5bdabb6d182d85257e4659f0dd/gpunit/example/output/LUSC.mutations.sig_genes.txt

Limits: The public example is close to the article, with some numerical differences. The archived source was read statically. The calculations here are independent and do not confirm a software error in the historical run.; Omission tests and alternative rules show sensitivity. They supply no evidence for removing an observation, choosing a particular mechanism or changing treatment.; The Broad releases differ in their inputs and settings. Their differences cannot be attributed to one line of software..
