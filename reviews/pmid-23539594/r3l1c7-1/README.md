# Five stable tumours account for 45% of records in the group labelled unstable

Cancer genome landscapes
[PMID 23539594](https://pubmed.ncbi.nlm.nih.gov/23539594/)

The colorectal group labelled MSI in Figure 1B and Table S1C can be reconstructed from a mixture of categories. Five stable tumours supply 24,316 of 54,281 records. Keeping the same 34 tumours and counting a change once per sample lowers the mean to 1,426.4. The median stays at 777. Changing the case definition to the 28 high-instability cases in the source gives a median of 651.

## How the reconstruction works

1. Use the 224 sequenced cases in the summary tab of TCGA Supplementary Table 1. Subtract the 190 identified in S1E. The remaining 34 are all marked hypermutated. One additional hypermutated case appears in S1E. Hypermutation and microsatellite status have separate columns.
2. Read TCGA Supplementary Table 2. Use the eight nonsynonymous or splice categories specified in the script. These recover the source study's 60,313 Valid and 7,863 Unknown records. In the 34 retain those marked novel in the database field. This filter was discovered by testing alternatives. It is a numerical reconstruction, not a recovered log of the authors' decisions.
3. Add the counts by participant. The mean, sample standard deviation, median and both inclusive quartiles match S1C. Requiring Valid also recovers S1A for this group. Forty retained records carry a germline label. The word novel alone does not establish somatic status.
4. Match the same tumour portion and analyte, build, chromosome, positions, reference and changed allele. Check the change annotation too. The reported first allele differs across the cross-platform pairs. Counting each platform or allele configuration is defensible for assay concordance, but answers a different question from counting distinct DNA changes. See the sensitivity rows in results.txt.
5. Apply the two sequence columns of S1E to the 190 separately. The role counts in 18 cases disagree with the S2A join. Search for a single missing suppressor name, a single extra suppressor and two extra oncogenes. Adding TCF7L2 as a suppressor and omitting TRAF7, KLF4 and SETBP1 recovers both fields in every case. This is a fit. The separate processed 11-case colorectal series goes from nine matching pairs to eleven. The edited list still misses 21 pairs in the later cBioPortal breast copy. It is not a universal replacement for S2A.

## What can and cannot be inferred

The 34-case burden and the 190-case driver comparison use different cases and endpoints. Changing one does not reduce the other by the same percentage. The two-to-eight range is common in the recorded Figure 5 counts. A count at tissue sampling cannot identify a necessary series of causal events. The audit does not infer clinical benefit, intent or performance of a particular patient's assay.

To repeat the processed breast comparison, save the JSON response from a POST to the cBioPortal address below with content type application/json and body `{"sampleListId":"brca_sanger_all"}`. It is a live processed subset, with 5,367 rows in this snapshot. The Bioconductor archive is opened only for serialized data. No code from the archive is executed. No subject codes are emitted. The warnings from openpyxl concern unsupported workbook extensions. No workbook is saved.

The main calculation and four narrower programs are supplied. The second parser uses only the Python standard library and reads the underlying worksheet XML. The figure program needs the specific journal PDF linked here because it uses page drawing indices. The two source crosswalks take the same local folder twice. Compare the results as numerical values if library versions change.

```sh
python -I crosscheck.py vogelstein13
python -I figures.py vogelstein13
python -I ovarian.py vogelstein13 vogelstein13
python -I colorectal.py vogelstein13 vogelstein13
```

See [second parser](crosscheck-results.txt), [figure checks](figures-results.txt), [ovarian counts](ovarian-results.txt) and [colorectal source crosswalk](colorectal-results.txt).

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [vogelstein13/article.pdf](https://www.stat.purdue.edu/~minzhang/598_Spring2017/schedule_files/Xin%20He/Cancer%20Genome.pdf)
- [vogelstein13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3749880.1/PMC3749880.1.xml)
- [vogelstein13/1235122TablesS1-4.xlsx](https://web.archive.org/web/20150914072022/http://www.sciencemag.org/content/suppl/2013/03/27/339.6127.1546.DC1/1235122TablesS1-4.xlsx)
- [vogelstein13/1235122TableS5.xlsx](https://web.archive.org/web/20151101063553/http://www.sciencemag.org/content/suppl/2013/03/27/339.6127.1546.DC1/1235122TableS5.xlsx)
- [vogelstein13/NIHMS496129-supplement-Supplementary_Material.xlsx](https://www.ebi.ac.uk/biostudies/files/S-EPMC3749880/NIHMS496129-supplement-Supplementary_Material.xlsx)
- [vogelstein13/pmid-22810696.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3401966.1/PMC3401966.1.xml)
- [vogelstein13/41586_2012_BFnature11252_MOESM69_ESM.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC3401966/41586_2012_BFnature11252_MOESM69_ESM.pdf)
- [vogelstein13/41586_2012_BFnature11252_MOESM70_ESM.zip](https://www.ebi.ac.uk/biostudies/files/S-EPMC3401966/41586_2012_BFnature11252_MOESM70_ESM.zip)
- [vogelstein13/41586_2012_BFnature11252_MOESM71_ESM.zip](https://www.ebi.ac.uk/biostudies/files/S-EPMC3401966/41586_2012_BFnature11252_MOESM71_ESM.zip)
- [vogelstein13/gdc-barcode.html](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)
- [vogelstein13/pmid-22899370.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3926301.1/PMC3926301.1.xml)
- [vogelstein13/pmid-24209623.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3871995.1/PMC3871995.1.xml)
- [vogelstein13/NIHMS537460-supplement-01.xls](https://www.ebi.ac.uk/biostudies/files/S-EPMC3871995/NIHMS537460-supplement-01.xls)
- [vogelstein13/pmid-21720365.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3163504.1/PMC3163504.1.xml)
- [vogelstein13/NIHMS313090-supplement-13.txt](https://www.ebi.ac.uk/biostudies/files/S-EPMC3163504/NIHMS313090-supplement-13.txt)
- [vogelstein13/pmid-18772397.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2848990.1/PMC2848990.1.xml)
- [vogelstein13/NIHMS105559-supplement-b.xlsx](https://www.ebi.ac.uk/biostudies/files/S-EPMC2848990/NIHMS105559-supplement-b.xlsx)
- [vogelstein13/pmid-20981102.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3148940.1/PMC3148940.1.xml)
- [vogelstein13/pmid-23103869.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3530898.1/PMC3530898.1.xml)
- [vogelstein13/pancreas.xls](https://www.ebi.ac.uk/biostudies/files/S-EPMC3530898/NIHMS421409-supplement-Excel_Supplementary_Data.xls)
- [vogelstein13/CDC73.xml](https://rest.genenames.org/fetch/symbol/CDC73)
- [vogelstein13/PBRM1.xml](https://rest.genenames.org/fetch/symbol/PBRM1)
- [vogelstein13/abstract-17932254.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17932254&retmode=xml)
- [vogelstein13/pmid-21163964.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3110744.1/PMC3110744.1.xml)
- [vogelstein13/1198056sTablesS1-10.zip](https://web.archive.org/web/20110207043120/http://www.sciencemag.org/content/suppl/2010/12/15/science.1198056.DC1/1198056sTablesS1-10.zip)
- [vogelstein13/pmid-18772396.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2820389.1/PMC2820389.1.xml)
- [vogelstein13/CancerMutationAnalysis_1.26.0.tar.gz](https://bioconductor.org/packages/3.9/bioc/src/contrib/CancerMutationAnalysis_1.26.0.tar.gz)
- [vogelstein13/pmid-22722201.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3428862.1/PMC3428862.1.xml)
- [vogelstein13/brca-sanger.json](https://www.cbioportal.org/api/molecular-profiles/brca_sanger_mutations/mutations/fetch?projection=DETAILED)
- [vogelstein13/pmid-13172380.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2007940.1/PMC2007940.1.xml)
- [vogelstein13/pmid-32025007.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7025898.1/PMC7025898.1.xml)
- [vogelstein13/abstract-29562147.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29562147&retmode=xml)
- [vogelstein13/pmid-40108450.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11981919.1/PMC11981919.1.xml)
- [vogelstein13/pmid-40267983.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12221974.1/PMC12221974.1.xml)
- [vogelstein13/leiserson-thesis.pdf](https://cs.brown.edu/media/filer_public/a5/40/a54075b3-ab93-4f1b-a183-24013935abd7/leiserson.pdf)
- [vogelstein13/wext-preprint.pdf](https://arxiv.org/pdf/1607.02447)
- [vogelstein13/abstract-27587696.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=27587696&retmode=xml)
- [vogelstein13/pmid-34899838.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8664367.1/PMC8664367.1.xml)
- [vogelstein13/pmid-25653168.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4344511.1/PMC4344511.1.xml)
- [vogelstein13/pmid-26659699.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4785018.1/PMC4785018.1.xml)
- [vogelstein13/pmid-25903787.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4410004.1/PMC4410004.1.xml)
- [vogelstein13/pmid-35885888.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9315931.1/PMC9315931.1.xml)
- [vogelstein13/genes-13-01105-s001.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC9315931.1/genes-13-01105-s001.zip)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, xlrd 2.0.2, rdata 0.11.2, pandas 2.2.3.

```sh
python -I audit.py vogelstein13
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
