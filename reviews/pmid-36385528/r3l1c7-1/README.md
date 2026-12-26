# Which protein differences survive the correction in Figure 2?

Effect of the intratumoral microbiota on spatial and cellular heterogeneity in cancer
[PMID 36385528](https://pubmed.ncbi.nlm.nih.gov/36385528/)

Read Figure 2b alongside Supplementary Table 4. The audit recalculates the Benjamini–Hochberg adjustment within each published block. It uses the axis ticks to predict marker positions from each probability column, then pairs nearby points by minimum total Euclidean distance. Color is checked separately. In the colorectal epithelial panel, 70 distinct vector circles match 71 rows. The unmatched row is left unresolved. No result depends on treating an obscured point as absent.

For Extended Data Figure 7, the script pairs the plotted gene means in sample order with the bacterial molecule totals from Table 10. It varies the detection threshold, omits each tumor and tests every combination of shifting the seven centers three pixels up or down. These are graphical sensitivity checks. Patient-level unrounded means and formal intervals are unavailable.

For Tables 8 and 9, a core gene list is in order when its genes occur in the same relative sequence in the descending fold-change list. Missing names are counted separately. Removing rows can never reverse two retained entries. Zero-based file offsets are converted to spreadsheet rows in the examples. Date-valued identifiers are preserved by position. The audit counts distinct positive fractions and searches denominators compatible with ordinary rounding to three decimal places, accepting ties either way. The group-size test assumes the same cells and measurement definition across files.

Place the [pinned study repository](https://github.com/FredHutch/Galeano-Nino-Bullman-Intratumoral-Microbiota_2022/tree/37049d3d8e7f78f09a1f5dc505e5544b9b503434) under `galeano/code`. Only the updated genus count CSV is read by the Python audit. The script checks its digest after normalizing line endings. [Separate instructions](fix.md) reproduce the isolated comparison of the rank construction with a filtered version. Neither exercise refits the original mixed models or computes new pathway scores.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [galeano/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/PMC9684076.1.pdf)
- [galeano/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/PMC9684076.1.xml)
- [galeano/41586_2022_5435_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/41586_2022_5435_MOESM1_ESM.pdf)
- [galeano/41586_2022_5435_MOESM2_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/41586_2022_5435_MOESM2_ESM.pdf)
- [galeano/41586_2022_5435_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/41586_2022_5435_MOESM3_ESM.xlsx)
- [galeano/41586_2022_5435_MOESM4_ESM.mp4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/41586_2022_5435_MOESM4_ESM.mp4)
- [galeano/41586_2022_5435_MOESM5_ESM.mp4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/41586_2022_5435_MOESM5_ESM.mp4)
- [galeano/41586_2022_5435_MOESM6_ESM.mp4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9684076.1/41586_2022_5435_MOESM6_ESM.mp4)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, pandas 2.2.3, openpyxl 3.1.5, PyMuPDF 1.25.1, opencv-python-headless 4.12.0.88.

```sh
python -I audit.py galeano galeano/code
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
