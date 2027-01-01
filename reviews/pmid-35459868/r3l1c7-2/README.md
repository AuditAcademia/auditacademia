# Two mouse experiments share 35 of 36 control volumes after scaling

A targetable CoQ-FSP1 axis drives ferroptosis- and radiation-resistance in KEAP1 inactive lung cancers.
[PMID 35459868](https://pubmed.ncbi.nlm.nih.gov/35459868/)

The comparison is between the control group in Figure 4c and the empty-vector group in Supplementary Figure 5d. Both use H1299 cells. They could have shared a source. No processing history was supplied that accounts for the scaling. The search was exploratory. It pairs all 27 main trajectories with all 12 supplementary trajectories using their common days, takes the first ratio to two decimals and checks all six visits. Five pairings fit all six times and one fits five. The other 318 pairings each fit fewer than five visits. The small residuals are descriptive. They are not a probability of fabrication.

The volumes for TC494 are in a different experiment. We treat each column as one trajectory because the workbook is arranged that way. Identifiers are absent. Vector coordinates are in PDF points. We compare line centers and sample SD to the workbook and allow two plotted volume units in either direction. This tolerance covers the readable control and combination pairs. The hypothetical extra value can differ at every visit. An older export, a different exclusion rule or other changes could produce the discrepancies. No original record can be inferred from this fit alone.

The daily comparisons and absolute-scale interaction are diagnostic, without selection of a preferred visit. Intervals are unadjusted and assume independent animals. The weights and volumes may come from the same animals. The separate endpoint is a cross-check, not a second experiment. A different response scale can change the interaction.

The three viability panels use H460 cells. A single normalized curve per group is compatible with the S2c triplicates at their supplied precision. This could arise from applying a common response curve to different baselines. The S2b to S2d comparison is across different compounds and concentration grids.

Only the main PDF, supplementary figures PDF and workbook are required for the calculations. Other files document the reporting and citation checks.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [cba/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9033817.1/PMC9033817.1.pdf)
- [cba/article.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9033817/fullTextXML)
- [cba/41467_2022_29905_MOESM1_ESM.pdf](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29905-1/MediaObjects/41467_2022_29905_MOESM1_ESM.pdf)
- [cba/41467_2022_29905_MOESM2_ESM.pdf](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29905-1/MediaObjects/41467_2022_29905_MOESM2_ESM.pdf)
- [cba/41467_2022_29905_MOESM3_ESM.pdf](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29905-1/MediaObjects/41467_2022_29905_MOESM3_ESM.pdf)
- [cba/41467_2022_29905_MOESM4_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29905-1/MediaObjects/41467_2022_29905_MOESM4_ESM.xlsx)
- [cba/PMC9584440.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9584440/fullTextXML)
- [cba/PMC9830441.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9830441/fullTextXML)
- [cba/PMC10955378.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10955378/fullTextXML)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1.

```sh
python -I audit.py cba
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.

## Second review version

The [follow-up methods](followup/README.md) cover the graph overlays, matched endpoint sensitivity, XML inspection and related-study screen. The original audit above uses a free value at every visit. The new test restricts the last six visits to one of 3,125 sequences of five growth factors for each single-treatment arm.

The [mean-only reconstruction](followup/predict_bars.tsv) predicts all 12 error bars within 1.76 mm³. It used no error bars to estimate the series. A second diagnostic in [grid sensitivity](followup/grid_sensitivity.tsv) allows the error bars to constrain the fit. Neither result establishes a missing mouse. [Day-42 tests](followup/contrasts.tsv) use only the supplied columns.

Six cell-death readings differ from another drug by [exactly 10.78 points each](followup/cell_death.tsv). The block labeled Fig.3j matches the labels and points in published Figure 3l. Separate [survival readings](followup/viability.tsv) in Figure 1f follow two common multipliers. In [S5a](followup/S5a.tsv) one plotted group lacks a matching source triplet. The cause of these patterns is unknown.
