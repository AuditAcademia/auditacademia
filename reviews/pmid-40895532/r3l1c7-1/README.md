# What changes when only tumor tissue counts?

Fusobacterium-associated molecular and immunological alterations in colorectal cancer: Insights from a Norwegian cohort
[PMID 40895532](https://pubmed.ncbi.nlm.nih.gov/40895532/)

## Four different comparisons

* Table 2 separates tumors by bacterial load. All five MSI-high tumors are in the high-load group. The site sensitivity uses the stated reuse of the 2024 samples and assumes the identifiers stayed fixed. The aggregate age, sex and broad location counts agree. “Proximal” includes the cecum, ascending colon and transverse colon. Within each of two strata the exact calculation fixes both margins and convolves the two hypergeometric distributions. It addresses one possible confounder.
* Table 3 combines a high versus low comparison with a rank correlation against relative bacterial abundance. The correlation table explicitly uses one tail. Doubling is an alternative symmetric test. A directional hypothesis specified in advance could justify one tail. For each sample size from 4 to 25 the script checks the usual t approximation at both ends of the displayed rounding interval. Finding 19 compatible pairs does not identify the reason six patients are absent from the CCL4 panel.
* Figure 3A shows a cluster of almost indistinguishable points at the bottom. The script splits touching points by distance peaks, enumerates the untied rank-sum distribution by dynamic programming, and varies each center vertically. The P bounds describe those assumptions. Neither the original tie handling nor the correction family is known. Holm results treat the printed P values as inputs for an illustrative family.
* Figure 4B combines tissue sites. The script uses the original raster on PDF page 11. Within each panel it separates seven red centers and ranks expression upwards by increasing horizontal position. With ranks 1 through 7, Spearman rho is the sum of centered rank products divided by 28. The permutation tail counts both signs among 5,040 possible orders, assuming exchangeable observations. A sensitivity check changes the color cutoff, omits each point and enumerates orders consistent with pixel error. Other colors overlap. The exercise cannot recover every pooled observation or test a difference between correlations.

## Which adjustments can be reconstructed?

The 84 reported differential-expression P values do not fit a simple leading block under the tested rounding rules. A constructive example adds three synthetic values and fills the remote tail with ones. In a family of 515 the reported raw values can move within rounding to reproduce every displayed adjusted value. A reporting filter could do this. The identities of additional tests and the actual family size are unknown. The two separate correlation scenarios set any unreported P to one. These choices illustrate sensitivity only.

The 2024 sample sheet is used solely to check broad location. The horizontal sample order comes from the labeled CCL4 plot in Figure 2B. Aggregate outputs omit patient identities. Neither statistical significance nor gene annotation determines what initiated a tumor.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [norway/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12391062.1/PMC12391062.1.pdf)
- [norway/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12391062.1/PMC12391062.1.xml)
- [norway/Table1.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12391062.1/Table1.xlsx)
- [omran24/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11229009.1/PMC11229009.1.xml)
- [omran24/Table_1.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11229009.1/Table_1.xlsx)
- [omran24/Table_3.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11229009.1/Table_3.xlsx)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1, opencv-python-headless 4.12.0.88.

```sh
python -I audit.py norway omran24
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
