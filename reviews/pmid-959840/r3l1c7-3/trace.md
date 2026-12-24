# What happened to the one-founder idea?

**The citation travels. The 1965 arithmetic does not travel with it.** I found direct citations of Nowell’s model in two later papers. Neither relies on the 27 fibroids to calculate its results. The count discrepancies below concern a later study’s own reporting.

## 1976 to 2012

[Greaves and Maley, Nature 2012, reference 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3367003/) attribute the classical account of successive dominant subclones to Nowell. They discuss branching histories as well. Nowell’s [Figure 1](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/5/476/files/2019/12/Nowell1976.pdf#page=2) shows successive dominance along one surviving path and branches that fail. Multiple surviving branches are a further question.

## 1976 to 2025–26

[Van Egeren et al., Nature, reference 10](https://www.nature.com/articles/s41586-025-09930-y#ref-CR10) cite Nowell both when introducing the single-founder hypothesis and when discussing it. Published online in 2025 and in volume 650 in 2026, they test whether several lineages contributed to early colorectal lesions in people with familial adenomatous polyposis. Nowell had already allowed exceptions in strongly hereditary disease (pp. 23–24). The later study is an informative test at that boundary. It cannot settle what happens in most human malignancies.

The logic is that cells descending from a recent common ancestor should share much of their earlier history. A very small number of shared changes suggests a much earlier common ancestor, potentially long before the polyp appeared. The inferred time depends on the clock, sampling, mixtures of cells and the ability to detect shared changes.

### Rebuild the denominators

I matched all 123 unique sample keys in [Supplementary Table 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09930-y/MediaObjects/41586_2025_9930_MOESM4_ESM.csv) to [archived counts](https://zenodo.org/records/17372231). Donor, stage and assay availability match. The inventory is 35 benign polyps, 57 dysplastic polyps, 29 mucosa samples and two adenocarcinomas. The 92 polyps came from **six people**. Three supplied 59 of the 69 polyps with whole genomes. These percentages describe lesions. They are not person-level prevalence estimates.

I compared each assay’s saved classification with two readings of the final estimated counts of clonal single-nucleotide variants (SNVs). The calls here mean the authors’ criterion for evidence of multiple lineages was met.

| Assay and histology | Archived rule | Literal figure caption |
| --- | ---: | ---: |
| Whole genome, benign | 6/15 | 6/15 |
| Whole genome, dysplasia | 15/54 | 14/54 |
| **Whole genome, all polyps** | **21/69 (30.4%)** | **20/69 (29.0%)** |
| Exome, benign | 8/25 | 7/25 |
| Exome, dysplasia | 7/16 | 5/16 |
| **Exome, all polyps** | **15/41 (36.6%)** | **12/41 (29.3%)** |

**Whole genomes.** [Figure 2c and main text](https://www.nature.com/articles/s41586-025-09930-y#Fig2) specify fewer than 63. The archived comparison includes 63. One dysplastic polyp, F046, has exactly 63. The published clock gives 63/36 − 0.75 = 1 year after birth, right on the boundary. The reported 40% benign and 28% dysplastic reproduce from these archived genome counts. The strict reading gives 40% and 26%.

**Exomes.** [Extended Data Fig. 6d](https://www.nature.com/articles/s41586-025-09930-y#Fig10) says fewer than 0.63. [Supplementary Methods, printed p. 9](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09930-y/MediaObjects/41586_2025_9930_MOESM1_ESM.pdf#page=10) scales by 2%, giving 63 × 0.02 = 1.26. With integer counts this admits one variant as well as zero. A002C020 and A002C107 (dysplasia) and F095 (benign) have one. Two mucosa samples also change, taking 9/10 to 7/10. They stay outside the polyp totals.

**Overlap.** Eighteen polyps have both assays. Nine meet both archived thresholds, six meet neither and three meet the exome criterion alone. Adding the two denominators would count those 18 twice. One of the exome boundary cases also meets the genome rule. Four distinct polyps change an assay call. This does not imply four reversals of an overall diagnosis.

### Which version has stronger support?

The [archive](https://doi.org/10.5281/zenodo.17372231) resolves which rules fit the available data. Under `bulk_analyses/analysis/ppVAF_calculations/`, cell index 10 (zero based) of `count_clonal_SNVs.ipynb` supplies 63 and 63 × 0.02. Line 223 of `ppVAF_utils.py` includes equality. An independent comparison of `final_clonal_WGS` and `final_clonal_WES` with those thresholds reproduces every assay-specific flag across 96 genome and 51 exome records, including the non-polyp material. I inspected the text and used the count file directly. This finding does not require a software malfunction.

The most economical explanation is inconsistent descriptions of the thresholds. The authors could resolve it by stating the intended cutoffs, comparison operators and assay denominators. Applying the captions still leaves many qualifying lesions, and this check does not reclassify the additional single-crypt observations reported in the paper. A count below a cutoff alone cannot identify the initiating event. This trace starts with the released counts and does not repeat sequencing or validate the clock.

## Why the unit matters elsewhere

[TRACERx, Fig. 3 and Extended Data Fig. 5](https://www.nature.com/articles/s41586-023-05729-x#Fig3), offers an independent example. Multiple seeding lineages were inferred for 40/126 cases (31.7%). In 11 cases each sampled metastatic site individually looked consistent with a single seeding lineage, yet different sites traced back to different branches. This comparison concerns spread, a different question from how the first lesion arose. It is included for context and is outside the direct citation chain.

[Run the checks](README.md#reproduce-the-checks) · [All changed rows](results.txt) · [Source hashes](review.json)
