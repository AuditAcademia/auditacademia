# Fourteen late adenomas, five bars and a percentage that cannot be a simple count

A genetic model for colorectal tumorigenesis
[PMID 2188735](https://pubmed.ncbi.nlm.nih.gov/2188735/)

## What is measured

The 1990 article is a review with a numerical comparison. Page 764 gives 14 late adenomas in the caption and 49% in the text. Test the arithmetic before measuring the scan. Six qualify at 42.86% and seven at 50%. The first integer denominator able to give 49% after ordinary rounding is 35. The original records could reveal a different denominator, weights or a transcription error.

The PDF is a scan. I read the images, including 18q, directly. The script locates horizontal ink across each of 20 bars and the 0 and 80 axis lines on PDF page 6. It finds the closest nonnegative integer counts that sum to each printed group size. It changes resolution and darkness separately and also allows errors of up to five percentage points on every bar. Those are digitization checks. They are not sampling intervals. The bar fit for the carcinoma group is less constrained than the late adenoma fit. A change of two points per bar permits 47, 48 or 49 of 53.

## Where the citation went

The 1988 abstract gives 40, 40 and 92 specimens from groups of 7, 33 and 89 patients. The separate graph in Kane labels its first group by family history. The 1990 Figure 1 defines early lesions by size. I did not equate those groups or assume every one of the 172 specimens was eligible for Figure 4. I had the 1988 abstract and a reproduced graph. For the 1989 allelotype I had its abstract and the description in the 1990 paper.

The later XML files allow verification of references, including two entries for the same paper in Mamlouk et al. (2020). The 2020 calculation uses only the first worksheets in Additional files 2 and 3. Match the subject code, then subtract the adenoma set from the carcinoma set using gene and coding change. Reverse the subtraction as a check. The 31 microsatellite-stable pairs include 13 with no private panel calls, nine with private calls on both sides, seven on the carcinoma side alone and two on the adenoma side alone. A call confined to one specimen is a measurement distinction. Its causal role or acquisition date is not established.

Excision, grade and stage splits were explored after seeing the data. The output gives unadjusted exact probabilities as sensitivity checks. For the stratified calculations it enumerates possible tables conditional on each stratum's margins and sums the probabilities of totals no more probable than the observed total. Size, location, normal tissue availability, sampling and coverage remain concerns. Do not interpret excision method as an assigned exposure or the 2020 panel as identical to the four 1990 markers.

Run `Rscript --vanilla crosscheck.R` for a separate base-R check using rounded visual readings, absolute deviations and the displayed 2020 contingency counts. See [R output](crosscheck-results.txt). The R check does not re-extract the workbooks.

The site trace covers selected uses. The presence of a citation does not establish reliance on a particular number.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [fearon90/article.pdf](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/5/476/files/2019/12/FearonVogelstein1990.pdf)
- [fearon90/vogelstein.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2841597&retmode=xml)
- [fearon90/reprint.pdf](https://www.annclinlabsci.org/content/24/4/287.full.pdf)
- [fearon90/allelotype.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2565047&retmode=xml)
- [fearon90/vog13.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3749880.1/PMC3749880.1.xml)
- [early20/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7487684.1/PMC7487684.1.xml)
- [early20/12915_2020_844_MOESM2_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7487684.1/12915_2020_844_MOESM2_ESM.xlsx)
- [early20/12915_2020_844_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7487684.1/12915_2020_844_MOESM3_ESM.xlsx)
- [cross18/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6152905.1/PMC6152905.1.xml)
- [toma15/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4446723.1/PMC4446723.1.xml)
- [bund19/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/PMC6489238.1.xml)
- [drege24/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11465924.1/PMC11465924.1.xml)
- [diaz25/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12221974.1/PMC12221974.1.xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, openpyxl 3.1.5.

```sh
python -I audit.py fearon90 early20 cross18 toma15 bund19 drege24 diaz25
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
