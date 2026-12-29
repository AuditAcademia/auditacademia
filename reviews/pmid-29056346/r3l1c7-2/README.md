# KRT5 appears on the list of hits and the list of genes to exclude

[Martincorena et al., Cell (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720395/) report 179 genes in 7,664 tumors. In the head and neck cancer column of Table S2, KRT5 has q = 0.009711. Its Combined value is 0.017808. Both clear 0.05. Look just below PTEN in the HNSC column of Figure 2A. KRT5 is also in Table S3.

On page e6 the authors describe setting aside 49 genes because they judged more than half their mutations artifactual. **KRT5 is the only overlap between those 49 names and the 179.** Holding the scores fixed and enforcing that exclusion leaves 178. A later reinstatement or an outdated list could explain this. Neither the cause nor the correct disposition of KRT5 is clear. The Methods also give 180 discoveries before the 24 from restricted testing. Dropping KRT5 does not reconcile that count.

## How many survive the regression change?

**The historical number is unknown.** The [paired replay](replay/README.md) tests how much changing the public formula matters when we hold the data fixed.

* Four public archive candidates match both sample totals in Table S1. All 23 published gene-by-tissue hits in those columns appear under both formulas, alongside extra hits. The scores differ. Matching a sample total cannot identify a particular set of tumors or calls.
* With the 2017 code on a later MC3 dataset grouped like the paper, **257 of 258** calls persist. NKX2-2 leaves and ZNF253 enters. The same 158 of the historical 179 appear before and after. The other 21 are missing even before changing the formula. Removing the 49 names after adjustment leaves 256 of 257 shared in this replay.
* These are gene-level tests. The paper estimates overall selection separately. It also omits all five public-call cohorts from its estimates of driver substitutions per tumor and negative selection. These checks give no basis to revise the paper’s estimate of roughly four selected coding substitutions per tumor or to assign cause or timing.

## Rebuild the reported list

Use [the article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5720395.1/PMC5720395.1.pdf), [Document S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5720395.1/mmc1.pdf), [preprint S1](https://www.biorxiv.org/highwire/filestream/38976/field_highwire_adjunct_files/0/132324-1.xlsx), [preprint S2](https://www.biorxiv.org/highwire/filestream/38976/field_highwire_adjunct_files/1/132324-2.xlsx) and [the later supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC9159755.1/elife-74010-supp8.zip). Hashes are in review.json. The Python checks use PyMuPDF 1.25.1 and openpyxl. Optionally pass the path to the 2017 package data directory as the final argument of exclusions.py to check gene membership with rdata.

```sh
python recount.py mmc1.pdf
python compare_preprint.py 132324-1.xlsx 132324-2.xlsx mmc1.pdf
python exclusions.py PMC5720395.1.pdf mmc1.pdf
python family.py PMC5720395.1.pdf mmc1.pdf out
python colors.py PMC5720395.1.pdf 132324-2.xlsx
python rank_checks.py 132324-2.xlsx
python later_flags.py elife-74010-supp8.zip
```

All 58 sample totals, 221 names, 442 indicators and 6,851 adjusted values match the final supplement at printed precision. The 29 tissue columns have 362 ordinary hits across 172 genes. The pooled column has 122 hits. Their union contains 193 names. The paper adjusted 20,090 genes × 30 datasets together. Compared with the union, the published Combined list loses 15 names and gains RREB1. This yields [179 names](combined179.tsv), including 97 census genes (54.19%). FAM104A is last in at 0.04967684. OR11H1 is first out at 0.05209799.

The figure check counts disks in the PDF. All 87 ordinary color-by-tissue counts match. The [112 green labels](green_dots.tsv) were transcribed separately. They are restricted tests and include genes that also qualify elsewhere. A green label alone cannot establish membership in the additional 24.

### How far can the published scores take us?

Benjamini–Hochberg adjustment can assign the same q to different raw probabilities. Missing ranks also matter. In a **diagnostic** we assigned each visible local plateau its endpoint probability, q × end rank / 20,090, and left other tests at one. Joint adjustment then recovers 178 names, missing FAM104A by 0.00000438 above 0.05. This is a different 178 from the exclusion check.

The 2017 source computes a tail by subtraction from one. For small positive probabilities this puts possible raw values on a grid with spacing 2⁻⁵³. At the visible end ranks, 57 of 57 positive q values under 10⁻⁷ fit a denominator of 20,090. No other integer from 19,500 through 20,500 fits more than two. At q below 0.1, seven of 373 positive scores conflict with the visible ranks under these assumptions. Moving the relevant ranks up one in ESCA and PAAD resolves all seven.

As a sensitivity test, insert a tied placeholder at the first inconsistent rank in each of those two columns, keeping the total number of tests fixed. This recovers **all 179 visible names**, but only 144 of their Combined scores agree to 10⁻¹². FAM104A becomes 0.04978554. The two slots describe one possible rank pattern. They do not identify omitted genes or prove why ranks differ. Neither calculation supplies the raw data needed to refit the regression.

## Model check

Methods pp. e4–e5 specify the log exposure as an offset, with 20 epigenomic components. In [October 2017](https://github.com/im3sanger/dndscv/blob/de674159d6422c672794b2304d06564806ae1549/R/dndscv.R#L363) and the [tested revision](https://github.com/im3sanger/dndscv/blob/1d2bf0a03d39eadeead405b2b81028823ebe1ef2/R/dndscv.R#L618) the model frame includes the raw expectation too. For a table with columns y, x and PC1, `colnames(model.matrix(y ~ offset(log(x)) + ., data.frame(y=1:4, x=2:5, PC1=3:6)))` gives the intercept, x and PC1 in R 4.1.2. With 20 PCs this is 22 fitted columns instead of 21. A factor of exp(beta times x) enters the fitted mean holding the other coefficients fixed. Refitting can move the other coefficients too.

The same pattern appears for indels at lines 477 and 779 respectively. Warning handling changed over time. The source history establishes an implementation risk in the publication year. A source revision alone cannot show which run generated the 2017 table. Table S2 has no CHOL column, combines colon and rectum and gives MAX 0.08022352 in PANCANCER and 0.31979337 in Combined. The later MC3 sensitivity test must be interpreted separately.

## Downstream

[Rheinbay et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7054214/) list the method among several used together. [Tilk et al.](https://elifesciences.org/articles/67790) also use dNdScv. Their [archived helper](https://github.com/petrov-lab/cancer-HRI/blob/5d67f4a946e2d80efdc71c2ef689266678d8ff75/Analysis/dNdScv.R#L21-L30) reads the global wall estimate computed before the affected regressions. This distinction matters when checking later citations.

In [eLife 74010](https://pmc.ncbi.nlm.nih.gov/articles/PMC9159755/), Supplementary file 8 flags all 66 KRT5 entries across eight workbooks in the column for the 2017 artifacts. An annotation is evidence of a warning. Establishing any change to the later results requires the analysis that used it.
