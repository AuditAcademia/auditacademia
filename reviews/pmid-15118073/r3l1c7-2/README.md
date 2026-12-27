# Lynch tested 9 of 25 gefitinib responders. Eight had an EGFR mutation.

Activating mutations in the epidermal growth factor receptor underlying responsiveness of non-small-cell lung cancer to gefitinib
[PMID 15118073](https://pubmed.ncbi.nlm.nih.gov/15118073/)

## What was conditioned on?

The 2004 comparison estimates how often a marker was detected among two sets of people already classified by response. It cannot estimate how frequently a person with a positive test will respond. The table labels four of nine as having a bronchoalveolar component. Six are women and six never smoked. Only two have all three characteristics. The statement about typical responders on page 2132 requires a different denominator if it refers to a majority with bronchoalveolar disease. The primary source is the full [Stanford copy of the article](https://cmgm-new.stanford.edu/biochem/biochem230/papers2005/week5/2129.pdf). Table 1 gives the individual observations. The archived supplementary appendix lists 14 lung-derived and 94 other cell lines, which sum to 108. It supplies no extra clinical response records. The main text gives the counts, the named test and the time columns used here.

The two-sided exact test counts both equally rare allocations. Nine of 12,870 allocations put eight positives in the responder group. Another nine put seven positives in the nonresponder group. The result is 1/715. A one-sided calculation gives 1/1,430. The reported cutoff alone cannot identify the procedure that produced it.

The 16 missing responder results allow 17 possible totals. The completion range assumes the reported calls are correct and defines positivity by detection. It is neither a confidence interval nor an estimate of how often the variant caused response.

## Time and laboratory evidence

In Table 1 I treated each greater-than sign as a right-censored time. This is an explicit audit assumption. The report does not name a time estimator. The treatment curve is 5/7 immediately before 15.6 months. One of two people at risk stops then, giving 5/14. A later update to the patient records could change the estimate. The patient with the longest recorded treatment had no mutation detected. Others had ongoing follow-up, so the final longest treatment is unknown.

For Figure 3D the Python script reads mean line vertices from the linked edition and compares interpolation on the original and logarithmic scales. The positive labels are tenfold steps. Both approaches preserve the ordering. Three plotted lines cannot recover all raw experimental values.

## What happened later?

The [2004 letters and reply](https://repository.cshl.edu/id/eprint/22429/1/EGFR%20Mutations.pdf) discuss whether sensitivity to other treatment was tested. I read the correspondence online. The separate archive download timed out. The linked PubMed records are included in the manifest.

IPASS cites Lynch for the association on p. 954. Read the percentages on p. 952 and the baseline denominators in Figure 2 on p. 953. In the first Japanese grant volume below these are PDF pages 17, 18 and 19. The second supplies the end of the paper. The script checks both scan lengths. Response percentages and the four denominators are my transcription, checked against the scans. Each displayed percentage allows one integer count at that denominator. The overall numbers come independently from NCT00322452. After reconstructing these counts from the main article I retrieved the archived IPASS appendix. All eight response counts in Supplemental Table 3 match. The script sums complete and partial responses in each column, checks every column total and recovers both overall counts from the three strata. I verified the pages against the rendered tables because this PDF produces a layer warning in MuPDF. The difference of differences is an unadjusted absolute response contrast in the patients with known status. It is separate from the progression hazard ratios, the later survival interaction and any inference about cancer initiation.

## Cross-check

Run `Rscript --vanilla crosscheck.R` with the R survival package on an independent transcription. Compare with [the R output](crosscheck-results.txt). The R check does not need the PDF. It checks the two medians, three exact tests and the response reconstruction for IPASS. The Python run uses the linked inputs. News pages, registry searches and database records can change. Use the listed digests to distinguish a changed input from a changed calculation.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [lynch04/article.pdf](https://cmgm-new.stanford.edu/biochem/biochem230/papers2005/week5/2129.pdf)
- [lynch04/nejmoa040938_appendix.pdf](https://web.archive.org/web/20220121031256/https://www.nejm.org/doi/suppl/10.1056/NEJMoa040938/suppl_file/nejmoa040938_appendix.pdf)
- [lynch04/nejm_mok_947sa1.pdf](https://web.archive.org/web/20150908204453/http://www.nejm.org/doi/suppl/10.1056/NEJMoa0810699/suppl_file/nejm_mok_947sa1.pdf)
- [lynch04/200924023A0006.pdf](https://mhlw-grants.niph.go.jp/system/files/2009/093041/200924023A/200924023A0006.pdf)
- [lynch04/200924023A0007.pdf](https://mhlw-grants.niph.go.jp/system/files/2009/093041/200924023A/200924023A0007.pdf)
- [lynch04/ipass.json](https://clinicaltrials.gov/api/v2/studies/NCT00322452)
- [lynch04/follow-10.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19692680&retmode=xml)
- [lynch04/follow-11.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15118125&retmode=xml)
- [lynch04/follow-12.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20573926&retmode=xml)
- [lynch04/abstract-21670455.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21670455&retmode=xml)
- [lynch04/abstract-33734432.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=33734432&retmode=xml)
- [lynch04/abstract-41239252.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=41239252&retmode=xml)
- [lynch04/pdq.html](https://www.cancer.gov/types/lung/hp/non-small-cell-lung-treatment-pdq)
- [lynch04/news.html](https://www.fredhutch.org/en/news/center-news/2024/08/20-years-since-fred-hutch-president-helped-make-egfr-discovery.html)

Tested with Python 3.10.11, PyMuPDF 1.25.1, beautifulsoup4 4.14.3.

```sh
python -I audit.py lynch04
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
