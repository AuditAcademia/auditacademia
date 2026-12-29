# The table supports 179 genes. The public code fits an extra predictor.

[Martincorena et al., Cell (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720395/) used 7,664 tumors. Two independent questions matter here. What is printed in Table S2? Which regression generated it?

## Recount

Download [Document S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5720395.1/mmc1.pdf) and run `python recount.py mmc1.pdf` with PyMuPDF 1.25.1. The script groups words by printed row on pages 3–5, requires 34 fields per gene and uses the last column. The input SHA-256 is 4c392ee8fcae1cffbe73cca8fbb2c66bf25584f8d5cb18d0820f49b2a44a9026.

* The 29 study groups sum to 7,664 and 7,126 at the two mutation ceilings.
* 179 of 221 entries clear the Combined cutoff, with 97 census genes. The last passing value is 0.04967684 and the first failing one is 0.05209799. This supports the Results. The Methods give 180. Adding the reported 24 restricted discoveries to 179 gives 203, while the source-list description refers to 204. The supplement does not resolve the discrepancy.
* Counting rows passing in any individual column before Combined yields 193. The Combined column addresses a different family. The 20,090 × 30 matrix of original unadjusted tests is needed to recompute that correction.
* All 179 names are in Table S3's 369 distinct entries. The [2018 correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6005233/) concerns a missing citation.

## Model check

Methods pp. e4–e5 specify the log exposure as an offset, with 20 epigenomic components. In [October 2017](https://github.com/im3sanger/dndscv/blob/de674159d6422c672794b2304d06564806ae1549/R/dndscv.R#L363) and the [tested revision](https://github.com/im3sanger/dndscv/blob/1d2bf0a03d39eadeead405b2b81028823ebe1ef2/R/dndscv.R#L618) the model frame includes the raw expectation too. For a table with columns y, x and PC1, `colnames(model.matrix(y ~ offset(log(x)) + ., data.frame(y=1:4, x=2:5, PC1=3:6)))` gives the intercept, x and PC1 in R 4.1.2. With 20 PCs this is 22 fitted columns instead of 21. A factor of exp(beta times x) enters the fitted mean holding the other coefficients fixed. Refitting can move the other coefficients too.

The same pattern appears for indels at lines 477 and 779 respectively. Warning handling changed over time. The source history establishes an implementation risk in the publication year. A source revision alone cannot show which run generated the 2017 table. Table S2 has no CHOL column, combines colon and rectum and gives MAX 0.08022352 in PANCANCER and 0.31979337 in Combined. The later MC3 sensitivity test must be interpreted separately.

## Downstream

[Rheinbay et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7054214/) list the method among several used together. [Tilk et al.](https://elifesciences.org/articles/67790) also use dNdScv. Their [archived helper](https://github.com/petrov-lab/cancer-HRI/blob/5d67f4a946e2d80efdc71c2ef689266678d8ff75/Analysis/dNdScv.R#L21-L30) reads the global wall estimate computed before the affected regressions. This distinction matters when checking later citations.
