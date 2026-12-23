# Was anyone actually counting the divisions?

**Correction to my account of Lengauer et al. (1997) in the Nowell review.** I previously described the reported rate as a measurement per division. The evidence I can verify supports an estimate from the cell population that remained after growth in culture. An observed division with two identifiable daughters is a different measurement.

## What did they count in 1997?

The [1997 Nature abstract](https://pubmed.ncbi.nlm.nih.gov/9121588/) reports more than 0.01 gains or losses per chromosome per generation for colorectal cancers without microsatellite instability. The abstract’s unit describes what was estimated. It does not describe the observation that went into the estimate.

The strongest public description I could verify comes from the same three authors. Their [1998 Figure 1c](https://www.nature.com/articles/25292/figures/1) links to [reference 46, the 1997 article](https://www.nature.com/articles/25292#ref-CR46). It identifies a clone from **SW837**, an established human rectal cancer cell line. The authors describe 25 generations of growth followed by fluorescence in situ hybridization (FISH). They counted fluorescent signals for the centromeres of chromosomes 3 and 12 in nuclei between divisions. The numbers varied among descendants.

[ATCC](https://www.atcc.org/products/ccl-235) and [Cellosaurus](https://www.cellosaurus.org/CVCL_1729) document the patient origin and the established line. The history goes back to the 1970s. Those 25 generations describe the growth of one clone. They do not measure all the passages since surgery. Calling it an established, continuously growing tumor cell line is accurate. I found no basis for claiming that these investigators artificially immortalized it for this experiment.

This design has real value. Variation within a clone makes a single, permanently fixed abnormal chromosome count an inadequate explanation if the clone had a single founder and measurement error was controlled. But the fluorescent spots themselves do not say when each change arose or how many descendants of an abnormal division disappeared.

**Access limit.** I verified the [1997 abstract](https://www.nature.com/articles/386623a0) and the authors’ later account. The full 1997 methods were unavailable to me. I cannot reconstruct the precise conversion to the headline rate, determine what corrections for survival or scoring were used, or apply the 25-generation example to every arm of the study. I found no support for describing the figure as a count of individual divisions in the patient’s original tumor.

## What can survival do to the answer?

Imagine two of 100 recent daughters have an altered marker. Let w be the average number of descendants still counted per altered daughter relative to the others. With no further marker changes, the eventual fraction is 2w / (98 + 2w).

| Relative representation, w | Altered descendants at final count |
| ---: | ---: |
| 0.1 | 0.20% |
| 1 | 2.00% |
| 10 | 16.95% |

The starting observations are identical. Death or slower growth can hide changes. Expansion of a single altered branch can amplify them. A later gain can also conceal an earlier loss. This example demonstrates ambiguity. It supplies no correction factor for SW837. Dividing a final fraction by 25 would require further assumptions. I do not attribute that formula to the authors.

## A later study tested the distinction

[Thompson and Compton (2008), Figures 2–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC2265570/#fig3), used both a count in recently separated daughter cells and a count after growth. In the first assay they compared chromosome signals between daughter nuclei. The authors note that missing chromosomes in micronuclei can lead to undercounting.

In Figure 3c the blue HCT116 group after a temporary perturbation has a higher measured missegregation rate per chromosome (about 0.87%) than untreated HT29 (about 0.28%). The authors report that an accumulation of cells with unusual chromosome numbers over 20–30 generations was clearer in HT29. The conditions differ. This comparison shows why a colony’s diversity cannot by itself rank immediate error rates.

Figure 4 follows the same two lines after a temporary perturbation. Each value below is the approximate percentage of nuclei that differ from the most frequent chromosome count. Here the unit is a nucleus at a given time. These percentages are distinct from Figure 3c’s rates per chromosome.

| Cell line | Untreated reference | 4 hours, blue series | Day 8, blue series |
| --- | ---: | ---: | ---: |
| HCT116 | 4% | 11% | 3–4% |
| HT29 | 11% | 18% | 15% |

One population approached its untreated value. The other retained an excess. These are population snapshots. They cannot individually distinguish death, growth arrest and slower expansion. Nothing in this comparison tells us the magnitude or direction of any bias in the 1997 estimate.

## What about actual patients?

- [Miyazaki et al. (1999)](https://pubmed.ncbi.nlm.nih.gov/10537310/) examined 101 specimens from 21 surgically removed colorectal cancers. They measured cell-to-cell variation in chromosome signals. That is a tissue measurement with no elapsed-division count.
- [Montgomery et al. (2003)](https://pubmed.ncbi.nlm.nih.gov/12878857/), including Lengauer, examined dividing cells in patient tissue sections and found bridges between separating chromosomes in several tumor types. That observation puts mitotic abnormalities in tissue. It cannot establish the final chromosome count of both daughters or a rate of transmitted gains and losses per chromosome.
- [Bolhaqueiro et al. (2019), Figure 1c](https://www.nature.com/articles/s41588-019-0399-6/figures/1), filmed divisions in three-dimensional organoid cultures derived from patients. My sums of the numbers printed above the plot are below. Panel d repeats them. I counted them once.

| Material | Culture lines | Organoids | Recorded divisions |
| --- | ---: | ---: | ---: |
| Adjacent, healthy-looking colon | 4 | 53 | 829 |
| Colorectal tumors | 13 | 202 | 1,946 |
| Total | 17 | 255 | 2,775 |

The 13 tumor lines came from 11 patients. The authors report line means of roughly 10–50% of divisions with visible segregation errors in tumor organoids versus 1.5–6.1% in controls. These are ranges across lines. The plot summarizes percentages within organoids. It does not give a pooled error count from 2,775 independent people. A visible lag or bridge need not become a stable change in a daughter cell. Culture also changes the tissue environment.

**What changes for Nowell?** There is evidence for ongoing errors in particular colorectal cultures and for abnormal divisions in patient tissue. The 1997 number cannot stand in for a measured rate inside a patient. None of these comparisons alone shows that an increased error rate preceded a tumor’s aggressive behavior or explains what caused the first expansion.

## Reproduce the calculations

Run `python rates.py` for the arithmetic and compare with [rates.txt](rates.txt). The transcribed coordinates refer to the original [Figure 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC2265570.1/jcb1800665f03.jpg) and [Figure 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC2265570.1/jcb1800665f04.jpg). The bar estimates use the top of the colored area, baseline and top labeled tick. A small shift in reading the border changes the last digits. The extra digits in the text output allow comparison of calculations. They carry no additional biological precision.

For a check against those images and the [2019 author-hosted article](https://www.hubrecht.eu/app/uploads/2017/11/s41588-019-0399-6.pdf#page=3), run `python rates.py fig3.jpg fig4.jpg organoids.pdf` with Pillow and PyMuPDF installed. The script checks file hashes, reads the bar edges and compares both printed rows from p. 826 against the transcription. I did not rescore the videos or estimate a new 1997 rate.
