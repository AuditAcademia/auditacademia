# Both T-cell groups divided less. The supplement disagrees about which fell further.

T cell toxicity induced by tigecycline binding to the mitochondrial ribosome
[PMID 40312422](https://pubmed.ncbi.nlm.nih.gov/40312422/)

## Which cells went through four divisions?

Shao and colleagues added the delayed comparison during peer review. The author response on page 7 describes significant inhibition in both groups. In the supplement, the bars and the distribution curves assign the larger response to different cells.

| 72-hour start | S2A late divisions | S2B sum of divisions 4–7 | Decrease vs stimulated control in A | Decrease in B |
| --- | ---: | ---: | ---: | ---: |
| CD4 | 20.61% | 51.80% | 67.66 points | 38.54 points |
| CD8 | 51.93% | 20.49% | 38.83 points | 67.61 points |

On sFig-2A+B, average D6:D8 and J6:J8. Separately sum I19:K22 and I31:K34 down each column before averaging the three columns in each block. Across the ten subgroup means the average absolute difference falls from 8.481 points to 0.090 when labels are exchanged in one panel. This comparison is independent of donor order. It cannot identify which panel has the right key. Even with the correct key, a direct comparison of treatment responses would be needed to establish differential sensitivity.

## A spare-capacity row is already in the workbook

In sFig-1G+H, C21:E21 repeats C18:E18. The first row of spare respiratory capacity for one donor repeats maximal respiration for a different donor. Figure 1E contains a separate way to reconstruct it. Within each group of four columns, preserve the donor order and use the time points that reproduce the other three donors. The match holds to 10⁻⁹ for 45 of 48 values.

| Donor 1 spare capacity | Control | 5 µM | 10 µM |
| --- | ---: | ---: | ---: |
| Worksheet | 4.564559 | −0.748207 | 0.054207 |
| Maximal minus basal | 2.711069 | 0.801894 | 0.331214 |

Control minus 5 µM falls from 3.606 to 2.755 pmol oxygen per minute per microgram. The adjusted P moves from .0494 to .0588. At 10 µM it moves from .0231 to .0154. A pooled repeated-measures alternative gives .0037 and .0039 after reconstruction. These are sensitivity calculations. No source observations were edited.

## When a reproducible probability is too small

The paper names Prism 9. Its exact settings and implementation were unavailable. For the equal-sized matched comparisons in S1G, S2A and Fig. 1H, use q = √2 × |paired t| and n − 1 degrees of freedom. The number of means is three for S1G and five for S2A and Fig. 1H. The supplementary script also states the adjustments for the incomplete S1C series. In contrast, the six Fig. 1F labels are consistent with four stimulated groups and pooled residual variance.

The range of five normal draws always covers the absolute difference of a specified pair. Dividing both by the same positive random scale preserves that inequality. Under this reconstruction, the upper tail for the range cannot be smaller than the unadjusted two-sided tail for the pair.

For Fig. 1H CD8 at 10 µM the pair gives P = 3.047 × 10⁻⁷. The R 4.6.1 routine returns 3.519 × 10⁻⁹ for the range, as printed. Direct integration gives 1.474 × 10⁻⁶. Two quadrature methods and SciPy agree on the respective comparisons. The measured difference remains large. This identifies a numerical problem for a reproducible calculation, without identifying the authors’ code path.

To reproduce the optional software comparison, run the commands below with R on PATH. The first command generates R statements from calculated statistics. Inspect them before running. Compare with r-results.txt. The [R distribution reference](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Tukey.html) defines the target probability.

```sh
python -I supplement.py source/41467_2025_59388_MOESM4_ESM.xlsx --r > comparison.R
Rscript --vanilla comparison.R
Rscript --vanilla tukey.R
```

## What the other checks resolve

- The three five-day midpoints in S1A reproduce. The two main PBMC graphs cross 50% at different concentrations. Their fitted limits and linkage to the reported range are unknown.
- S2E repeats 64 entries of Fig. 1J. These plots cannot be counted as separate replications. The S2E effector memory data add two profiles. Several division profiles total above 100%. Check gate boundaries before treating them as mutually exclusive.
- S3 prints 254,293 particles. The two children sum to 254,493, which equals 266,250 processed minus 11,757 excluded. The nine class-specific archive counts agree with the final classes. The linked composite and structure records retain 266,550. The first number in Table S1’s non-hydrogen/hydrogen pair looks closer to total atoms than non-hydrogen atoms in the current coordinate file. Version differences could explain small residual gaps. The model has three tigecycline ligands. No structural refit was performed.
- Chun et al. cite translation inhibition at reference 33. Charamis et al. cite this paper at reference 157 among several sources in Table 3. The two passages do not repeat the S2 label assignments or the S1G statistic.

The workbook contains 2,453 numeric cells including repeated reference levels, doses, times and identifiers. The supplementary scan reports exact repeats beyond five decimals and separately tests whole profiles. Image-based source sheets for 1C and 1D were inventoried. The analysis cannot authenticate raw samples, reconstruct missing gates or quantify patient outcomes.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [source/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12045974.1/PMC12045974.1.pdf)
- [source/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12045974.1/PMC12045974.1.xml)
- [source/41467_2025_59388_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12045974.1/41467_2025_59388_MOESM1_ESM.pdf)
- [source/41467_2025_59388_MOESM2_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12045974.1/41467_2025_59388_MOESM2_ESM.pdf)
- [source/41467_2025_59388_MOESM3_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12045974.1/41467_2025_59388_MOESM3_ESM.pdf)
- [source/41467_2025_59388_MOESM4_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12045974.1/41467_2025_59388_MOESM4_ESM.xlsx)
- [source/19460.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19460)
- [source/19490.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19490)
- [source/19491.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19491)
- [source/19493.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19493)
- [source/19526.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19526)
- [source/19539.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19539)
- [source/19542.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19542)
- [source/19544.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19544)
- [source/19545.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19545)
- [source/19546.json](https://www.ebi.ac.uk/emdb/api/entry/EMD-19546)
- [source/8rri.json](https://data.rcsb.org/rest/v1/core/entry/8RRI)
- [source/8rri.cif.gz](https://files.rcsb.org/download/8RRI.cif.gz)
- [source/immunity_oa.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12382691.1/PMC12382691.1.xml)
- [source/leukemia_oa.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13337810.1/PMC13337810.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1.

```sh
python -I audit.py source
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
