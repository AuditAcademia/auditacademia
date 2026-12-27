# How did 20 become an estimate of the number of drivers?

The cancer genome
[PMID 19360079](https://pubmed.ncbi.nlm.nih.gov/19360079/)

## What the 20 measures

Stratton, Campbell and Futreal review a possible high count of drivers. Their reference 24 is Beerenwinkel et al. The data behind that study come from Sjöblom et al. The count of candidates, a simulated threshold and the earlier concept of a rate-limiting step answer different questions.

* **Sjöblom, 2006.** The 11 colorectal discovery samples have 574 recorded events and 98 candidate-gene counts in Table S3. The reported event total includes 19 splice or UTR entries. The five coding categories in Table 1 contain 555. Neither 52.18 nor 50.45 yields the 62 in the introduction of reference 24. The final Science text on p. 271 initially names breast before colorectal where the table gives the numbers in the other order. The following extrapolation is explicit about the order. The colorectal estimate is 14 candidate genes, the breast estimate 20. The former is a mean and cannot rule out a high individual count.
* **Beerenwinkel, 2007.** The chart in Figure 2 has 228 marks, mean 6.51, maximum 20. The Discussion calls k = 20 an assumption. The same paper’s Figure S1 has 47 histogram bars adding to 3,081 pairs. The caption and Methods say 3,003. Their weak coefficient range still holds under either reconstruction.
* **Stratton, 2009.** The review qualifies the estimate. Its stronger claim about the origin of all cancers extends beyond what a catalogue, a scenario or an association in advanced samples measures.

## Versions and matching rules

Read the public Science exhibits as an archived set. The index and the correction at the start of the methods describe a change to the estimated fraction columns. I used names, accessions and counts from the copies listed below. I did not verify the later replacement tables. An apparent difference in these copies need not survive in a revised edition.

Table S2A lists 37 colorectal labels across phases. S4 has 36 labels with a recorded change. Hx005 in the roster corresponds to Hx5. The investigators say the panel of 24 additional samples varied. A blank can mean untested. The discovery material comes from 11 liver metastases represented by three cell lines and eight xenografts.

I joined S4 by gene symbol to the combined S5 and S6 candidates. Of 2,844 possible ways to drop one row and one column, four give the same row and column margins. The multiplicities of repeated columns rule out one of the four. The remaining three drop the same row, Co79, then one of three equal binary columns. Sorting both dimensions by ascending count then name, with rows read bottom up, gives two exact fits. All three fit if ties may move.

Another rule uses the literal October Table 3 names. One changed character, the letter O for the digit zero in KIAA0934, changes the colorectal intersection. With Co79 omitted, all 2,730 displayed cells match. None of this identifies the actual exclusions or establishes a transcription mechanism.

## Two independent figure readings

Python reads the PDF rectangles. The supplementary histogram baseline is at 332.05 points and the 1,000 tick at 74.70. The spacing is 0.25735 points per observation. The 47 bins run from −0.028 to 0.066 by 0.002. The first method rounds path heights. The second renders the figure and measures stroke centres. To repeat the second method from a scratch directory containing these scripts and the inputs, run

```sh
python -I raster.py stratton09 .
Rscript --vanilla crosscheck.R
```

Compare with [the R output](crosscheck-results.txt) and the two CSVs. The R calculation uses the sample variance of each pair’s cross-products. Python uses sums of squares. Neither executes the authors’ code. This is a cross-check by the same reviewer.

The extra-column search covers every one-, two- and three-mark pattern. It also tests all 441 other symbols recorded in S4 for colorectal samples under the specified ordering. Many have an identical pattern. The separate two-sided Fisher test uses marginal co-occurrence of marks. It cannot recover the paper’s adjusted tests of partial correlations or prove biological independence.

## Other calculations

Census captures have different dates from the printed 2004 roster. I leave entries and distinct numeric IDs separate. Dominance in the earlier roster counts only strictly dominant rows among those with a somatic tumour field. The translocation sensitivity excludes all rows carrying that code. The power example uses a family error limit of 0.05 and independent cases at a fixed total occurrence rate of 5%. It illustrates sensitivity to the null background. No historical pipeline or patient risk estimate is implied.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [stratton09/article.pdf](https://cs.brown.edu/courses/csci2950-c/Spring2013/Papers/Stratton_etAl_CancerGenome.pdf)
- [stratton09/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2821689.1/PMC2821689.1.xml)
- [stratton09/abstract-7417931.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=7417931&retmode=xml)
- [stratton09/schinzel.pdf](https://storage.imrpress.com/imr/journal/FBL/article/493297/1752770303817.pdf)
- [stratton09/beeren-p.pdf](https://journals.plos.org/ploscompbiol/article/file?id=10.1371/journal.pcbi.0030225&type=printable)
- [stratton09/beeren-p.xml](https://journals.plos.org/ploscompbiol/article/file?id=10.1371/journal.pcbi.0030225&type=manuscript)
- [stratton09/beeren-sg001.pdf](https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.0030225.sg001)
- [stratton09/beeren-sg002.pdf](https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.0030225.sg002)
- [stratton09/beeren-sd001.pdf](https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.0030225.sd001)
- [stratton09/shrink2005.pdf](https://strimmerlab.github.io/publications/journals/shrinkcov2005.pdf)
- [stratton09/sj-journal.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1087)
- [stratton09/sjoblom06.pdf](https://www.genome.gov/Pages/Newsroom/CurrentNewsReleases/Sjoblom-09-07-06.pdf)
- [stratton09/sj-methods.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1088)
- [stratton09/sj-s2.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1090)
- [stratton09/sj-s3.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1091)
- [stratton09/sj-s4.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1092)
- [stratton09/sj-s5.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1093)
- [stratton09/sj-s6.pdf](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2019-00166%2F1094)
- [stratton09/census.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2665285.1/PMC2665285.1.xml)
- [stratton09/41568_2004_BFnrc1299_MOESM1_ESM.pdf](https://web.archive.org/web/20220308231659/https://static-content.springer.com/esm/art%3A10.1038%2Fnrc1299/MediaObjects/41568_2004_BFnrc1299_MOESM1_ESM.pdf)
- [stratton09/census-2009.html](https://web.archive.org/web/20090408210720/http://www.sanger.ac.uk:80/genetics/CGP/Census/)
- [stratton09/census-symbols.html](https://web.archive.org/web/20090327115441/http://www.sanger.ac.uk:80/genetics/CGP/Census/symbol.shtml)
- [stratton09/census-somatic.html](https://web.archive.org/web/20090327120003/http://www.sanger.ac.uk:80/genetics/CGP/Census/somatic_mutation.shtml)
- [stratton09/census-germline.html](https://web.archive.org/web/20090327120543/http://www.sanger.ac.uk:80/genetics/CGP/Census/germline_mutation.shtml)
- [stratton09/greenman.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2712719.1/PMC2712719.1.xml)
- [stratton09/abstract-17932254.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17932254&retmode=xml)
- [stratton09/icgc.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2902243.1/PMC2902243.1.xml)
- [stratton09/pmid-20016485.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3145108.1/PMC3145108.1.xml)
- [stratton09/pmid-21215367.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3065307.1/PMC3065307.1.xml)
- [stratton09/pmid-32025018.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7054213.1/PMC7054213.1.xml)
- [stratton09/pan2020.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7025898.1/PMC7025898.1.xml)
- [stratton09/gastric.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11981919.1/PMC11981919.1.xml)
- [stratton09/abstract-29562147.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29562147&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, beautifulsoup4 4.14.3, scipy 1.15.3.

```sh
python -I audit.py stratton09
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
