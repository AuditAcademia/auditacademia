# Remove one mutation and OR2G6 crosses the significance cutoff

Mutational heterogeneity in cancer and the search for new cancer-associated genes
[PMID 23770567](https://pubmed.ncbi.nlm.nih.gov/23770567/)

## What changes when one event is removed?

The standard method in Table S7b selects 11 genes. All 11 recur in the public example under the single-event bonus rule. A paired event exposes a difference between scoring definitions. OR2G6 has 18 observations in 17 people. With both observations in the one paired sample, the reconstructed adjusted probability is 0.121. Omitting just its missense observation gives 0.072 after updating both event margins and recalculating the full testing family. Omitting the other gives 0.236. Neither removal is recommended. Their start positions are five bases apart. The calls alone do not establish whether these represent separate biological events.

The rule is important because adding a second event removes a three-point premium. For this example the extra evidence is worth less than three points. The observed gene score before division by 1.25 goes from 41.823 to 43.199 when that second event is removed. I also removed each of the 18 calls in turn while holding the background rates fixed. Only that omission crosses the cutoff.

## Steps and limits

1. Recover the 27 medians and 3,054 positive observations from the journal PDF. Map the log axis using its frame and compare sorted rates within each labelled group. Table S2 includes 29 zeros. Supplement S0 lists series that would add to 3,088 if disjoint. Compare the 121 melanoma entries with Hodis Table S1A. The normalisation rule produces 121 unique matches, five marked genome in S2. It supports overlap. This is a match of labels without independent verification of identity.
2. Check S1, S2, S3, S4, S5, S6 and S7 using gp8workbook.py. Inspect the small analytic examples at the end of results.txt. Compare 2012 and 2015 participant sets by site and participant code. These analyses use public aggregate counts and publish no participant keys.
3. Rebuild counts from the Broad v1.0 demonstration and compare them with the separate GenePattern reference table. The GenePattern test description says the expected file comes from its standard paper-input test. This is evidence of a relationship. Only 30 of 40 published q values agree at two significant figures. Do not assume that the 2013 paper ran one of the public source snapshots.
4. Compute mean squared distances over available standardised features using sample standard deviations. Use input order to break ties, placing undefined distances last. Fit up to 50 neighbours, stopping before the first failure of the p. 25 screen. Check each fitted count and denominator for all 18,267 genes before varying the tail. A separate permutation diagnostic changes only the order of candidates for one gene with no features. Its 5,000 draws are a sensitivity test, not a confidence interval or a frequency of real errors.
5. Use stable beta ratios for the chances of zero, one and at least two events per category. Mix mutually exclusive states within one person. Convolve independent patient score distributions. Accumulate the upper tail directly, compare with subtraction, and adjust across the full gene table. Compare 1,000 and 4,000 bins. An independent probability calculation uses SciPy, enumerates 2,187 states per person for eight selected genes, convolves polynomials and separately adjusts each full list. It shares the parsed inputs and fitted backgrounds. All reported variants were selected after inspecting the paper.
6. The published notation uses a rank where the surrounding text describes a category. I compare the single-event interpretation, leading category, leading rank, either retained category and no premium. These change both the observed and reference distributions. None has been shown to be a uniquely valid biological model. GenePattern code was read statically. No downloaded scripts were executed. The study implementation remains unresolved. All calculation code here is independent and no source data or Broad software are included.

Use the linked journal-layout PDF for the coordinate check. In addition to the lawrence13 folder below, save [Hodis Table S1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600117/#SD2) as hodis.xlsx next to that folder. The hash identifies the workbook checked. The calculation uses several GB of memory and at most six Numba threads. The printed precision can vary slightly by numerical library.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [lawrence13/article.pdf](https://math.pku.edu.cn/teachers/xirb/Courses/UndergraduateThesis2014/nature12213.pdf)
- [lawrence13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3919509.1/PMC3919509.1.xml)
- [lawrence13/NIHMS471461-supplement-1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC3919509.1/NIHMS471461-supplement-1.pdf)
- [lawrence13/NIHMS471461-supplement-2.txt](https://pmc-oa-opendata.s3.amazonaws.com/PMC3919509.1/NIHMS471461-supplement-2.txt)
- [lawrence13/NIHMS471461-supplement-3.xls](https://pmc-oa-opendata.s3.amazonaws.com/PMC3919509.1/NIHMS471461-supplement-3.xls)
- [lawrence13/LUSC.MutSigCV.input.data.v1.0.zip](https://software.broadinstitute.org/cancer/cga/sites/default/files/data/tools/mutsig/LUSC.MutSigCV.input.data.v1.0.zip)
- [lawrence13/gp-2019-data.tsv](https://raw.githubusercontent.com/genepattern/MutSigCV/617dca00a780ad5bdabb6d182d85257e4659f0dd/gpunit/example/output/LUSC.mutations.sig_genes.txt)
- [lawrence13/gp-test.yaml](https://raw.githubusercontent.com/genepattern/MutSigCV/617dca00a780ad5bdabb6d182d85257e4659f0dd/gpunit/example/example.yaml)
- [lawrence13/gp-2013.m](https://raw.githubusercontent.com/genepattern/MutSigCV/f1acf5496aab854b34f0368d5aa34eaf332859bc/src/MutSigCV.m)
- [lawrence13/gp-2019.m](https://raw.githubusercontent.com/genepattern/MutSigCV/617dca00a780ad5bdabb6d182d85257e4659f0dd/src/gp_MutSigCV.m)
- [lawrence13/gp-june20.m](https://raw.githubusercontent.com/genepattern/MutSigCV/3a985efd8c356d807350e55cd38ad879a5631f75/src/MutSigCV.m)
- [lawrence13/gp-2013-license.txt](https://raw.githubusercontent.com/genepattern/MutSigCV/f1acf5496aab854b34f0368d5aa34eaf332859bc/license.txt)
- [lawrence13/tcga.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3466113.1/PMC3466113.1.xml)
- [lawrence13/tcga-lusc.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC3466113.1/NIHMS392594-supplement-1.pdf)
- [lawrence13/tcga-lusc.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC3466113.1/NIHMS392594-supplement-2.zip)
- [lawrence13/gdac.html](https://gdac.broadinstitute.org/runs/analyses__2015_04_02/reports/cancer/LUSC-TP/MutSigNozzleReportCV/nozzle.html)
- [lawrence13/gdac-sig_genes.tsv](https://gdac.broadinstitute.org/runs/analyses__2015_04_02/reports/cancer/LUSC-TP/MutSigNozzleReportCV/LUSC-TP.sig_genes.txt)
- [lawrence13/gdac-patients.counts_and_rates.tsv](https://gdac.broadinstitute.org/runs/analyses__2015_04_02/reports/cancer/LUSC-TP/MutSigNozzleReportCV/LUSC-TP.patients.counts_and_rates.txt)
- [lawrence13/computation.pdf](https://www.liulab.science/uploads/5/0/5/7/50574759/djotsa_els_preprint.pdf)
- [lawrence13/Rao.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10704839.1/PMC10704839.1.xml)
- [lawrence13/benchmark.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11132814.1/PMC11132814.1.xml)
- [lawrence13/assessment.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4426832.1/PMC4426832.1.xml)
- [lawrence13/press.html](https://www.broadinstitute.org/news/bringing-out-usual-%E2%80%93-and-unusual-%E2%80%93-cancer-genomics-suspects)
- [lawrence13/abstract-24104755.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=24104755&retmode=xml)
- [lawrence13/bwa.json](https://api.github.com/repos/lh3/bwa)
- [lawrence13/picard.json](https://api.github.com/repos/broadinstitute/picard)
- [lawrence13/mutect.json](https://api.github.com/repos/broadinstitute/mutect)
- [lawrence13/genome.json](https://api.github.com/repos/genome/genome)
- [lawrence13/hodis.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3600117.1/PMC3600117.1.xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3, pandas 2.2.3, numba 0.60.0, xlrd 2.0.2, openpyxl 3.1.5.

```sh
python -I audit.py lawrence13 hodis.xlsx
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
