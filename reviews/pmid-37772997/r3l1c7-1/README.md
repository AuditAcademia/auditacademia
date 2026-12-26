# One P value, two sets of samples

Fusobacterium nucleatum Load Correlates with KRAS Mutation and Sessile Serrated Pathogenesis in Colorectal Adenocarcinoma
[PMID 37772997](https://pubmed.ncbi.nlm.nih.gov/37772997/)

The paper compares two series of surgical and endoscopic tissue. The audit keeps all observations in Tables S1 and S2, and separately repeats the rank comparison among samples labelled present. The published means and the rank test that matches the printed probability answer different questions.

## Exact test and alternatives

The script uses twice the midrank of each observation. Dynamic programming counts all ways to draw the smaller group with the observed number of specimens, preserving ties and their multiplicities. The two-sided tail includes every rank sum at least as far from its null expectation as observed. The positive-only data have no ties, permitting a separate exact check with SciPy. Larger values in the cancer group contribute one to U, ties contribute half. The direct pair count and test statistic must agree. A Welch test of means is shown as a sensitivity analysis. The groups are skewed and differ in how tissue was collected and measured.

## Figures and models

The Figure S2 check calibrates coordinates against the chart grid. It uses the horizontal row of zero measurements to estimate an additive constant on the mass scale. It tests the remaining points and reports intersection divided by union for the measured and reconstructed marker areas under several radii. This tests candidate transformations. It does not recover a unique calculation history. For the independent Figure 1 image, read the centers of the ten mean dots in each panel in published order. The script gives the pixel readings, calibration and a tolerance check for the weighted mean of the two groups making up non-MSI-H.

The logistic regressions use the Firth adjusted score and ordinary information-based Wald intervals. For binary comparisons, adding one half to each cell verifies the estimate. An independent numerical derivative checks a multivariable solution. Four complete-case models and alternatives using indicators, mean imputation and two extreme coding choices illustrate sensitivity to unknown covariates. The last three choices are diagnostic only. The 1,008 omission fits are related sensitivity checks. The rank and survival tests use the published rows. Event and censoring ties use the risk set immediately before the event. No timing or treatment effect is inferred.

## Sources and reuse

The program reads journal XLS tables separately from the supplemental workbooks. The seven independently downloaded publisher mirrors match the seven PMC supplements byte for byte. Reference 10 supplies the earlier total. Table 4 of Dregelies et al. is read from its XML to separate their own results from their paraphrase of reference 33. The cross-study odds-ratio comparison is a descriptive check on heterogeneity using independent groups and large-sample log intervals. Collection differences limit its interpretation.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [kras/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/PMC10530411.1.pdf)
- [kras/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/PMC10530411.1.xml)
- [kras/crc-23-0179-s01.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s01.xlsx)
- [kras/crc-23-0179-s02.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s02.xlsx)
- [kras/crc-23-0179-s03.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s03.xlsx)
- [kras/crc-23-0179-s04.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s04.xlsx)
- [kras/crc-23-0179-s05.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s05.pdf)
- [kras/crc-23-0179-s06.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s06.pdf)
- [kras/crc-23-0179-s07.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10530411.1/crc-23-0179-s07.pdf)
- [kras/aacr-TABLE_1.xls](https://ndownloader.figshare.com/files/42485603)
- [kras/aacr-TABLE_2.xls](https://ndownloader.figshare.com/files/42485600)
- [kras/aacr-TABLE_3.xls](https://ndownloader.figshare.com/files/42485597)
- [kras/aacr-TABLE_4.xls](https://ndownloader.figshare.com/files/42485591)
- [kras/aacr-crc-23-0179_fig1.png](https://ndownloader.figshare.com/files/42485630)
- [kras/aacr-crc-23-0179-s01.xlsx](https://ndownloader.figshare.com/files/42485618)
- [kras/aacr-crc-23-0179-s02.xlsx](https://ndownloader.figshare.com/files/42485615)
- [kras/aacr-crc-23-0179-s03.xlsx](https://ndownloader.figshare.com/files/42485612)
- [kras/aacr-crc-23-0179-s04.xlsx](https://ndownloader.figshare.com/files/42485609)
- [kras/aacr-crc-23-0179-s05.pdf](https://ndownloader.figshare.com/files/42485627)
- [kras/aacr-crc-23-0179-s06.pdf](https://ndownloader.figshare.com/files/42485624)
- [kras/aacr-crc-23-0179-s07.pdf](https://ndownloader.figshare.com/files/42485621)
- [okita/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7526104.1/PMC7526104.1.xml)
- [okita/13099_2020_384_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7526104.1/13099_2020_384_MOESM1_ESM.docx)
- [t7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11465924.1/PMC11465924.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, pandas 2.2.3, openpyxl 3.1.5, xlrd 2.0.2, PyMuPDF 1.25.1, opencv-python-headless 4.12.0.88, Pillow 12.0.0.

```sh
python -I audit.py kras okita t7
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
