# Which 2024 results depend on the two RNA libraries?

**One published table changes. The three 31,500-generation plots in Figure 8 survive both tests.** The remaining uncertainty is which regions would have passed the initial statistical screen. I could test the plotted data but could not reconstruct that selection step in full.

[uz-Zaman et al. (2024)](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3002418) examined the appearance and persistence of transcription. The [nine junction pairs](rna_labels.md) are a separate Audit Academia check of the deposited data. The paper does not report a direct test of rudimentary versus full citrate use in these two isolates. Its [S1 figure](https://doi.org/10.1371/journal.pbio.3002418.s010) uses those phenotypes to describe the lineages.

## What a switch would mean

I kept the original labels, exchanged ZDB564 and CZB154 replicate 2, then separately omitted both. These are sensitivity tests. The archive names [SRR22138166](https://www.ebi.ac.uk/ena/browser/view/SRR22138166) and [SRR22138165](https://www.ebi.ac.uk/ena/browser/view/SRR22138165) as the second replicates. I assume the same numbering in the processed files. All six libraries rank in the same order by [archived pairs](../../src/static/blount-2012-zdb564-rna.csv) and by the sum of the 400-base window counts. This supports the correspondence but cannot authenticate the tubes. The missing link is a sample sheet connecting the original material, barcodes, runs and analysis labels.

### Can more markers decide it?

The [2012 substitution lists](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-3.zip) and [expanded 2018 lists](https://doi.org/10.1371/journal.pgen.1007348.s011) each give 32 single-base substitutions for ZDB564 and 34 for CZB154. All 32 in the first list are shared. That leaves two distinguishing substitutions across the reported genomes. A third difference used in the [marker check](rna_labels.md) is a one-base deletion. Other structural differences are a separate category. These records cannot exclude later changes in the stocks.

No informative pairs at those three markers means replicate 1 remains untyped by this test. The second replicates have two and seven informative pairs in opposite directions. Even if all pairs were independent random observations, a 15% minority would be missed with probability 0.85² = 72% or 0.85⁷ = 32%, respectively. RNA expression and shared molecules make that calculation illustrative. A clean exchange and a mixture cannot be reliably distinguished from these counts.

### Do expression profiles identify the switch?

For each second replicate I compared log₂(1 + TPM) across all 20,050 retained windows with the per-window mean of replicates 1 and 3 on that scale. These are filtered windows, with neither complete genome coverage nor independent observations.

| Second replicate | Pearson correlation with ZDB564 | With CZB154 |
|---|---:|---:|
| ZDB564 | 0.97485 | 0.97839 |
| CZB154 | 0.98312 | 0.97725 |

Each is a little closer to the other label. Restricting the calculation to 10,728 annotated windows gives the same pattern. Ranking TPM within each library first removes the preference for CZB154 in the ZDB564 comparison. See the [profile comparisons](../../src/static/blount-2012-impact-profiles.csv).

To check whether the proposed exchange uniquely groups similar libraries, I tried all nine ways of trading one library per group. I averaged the within-group sample variance of log₂(1 + TPM) over windows and then equally over the two groups. It goes from 0.20126 to 0.18258 after the proposed exchange, a 9.3% reduction. Two other exchanges reduce it more. Excluding both gives 0.20943. These are [descriptive variance checks](../../src/static/blount-2012-impact-variance.csv). They do not measure power or estimate the dispersion of a differential-expression model.

## Where the numbers change

[Figure2.rmd](https://zenodo.org/records/10980486/files/Figure2.rmd?download=1) filters out both labels in the time-series sections at lines 600, 672, 744, 816 and 1040. Figure 2C uses the mean count of windows above the threshold per library. Its 31,500-generation bar is ZDB25 (381 above 5 TPM), and it has no 33,000-generation bar. Changing these two libraries leaves the displayed inputs unchanged.

The [S1 File](https://doi.org/10.1371/journal.pbio.3002418.s001) worksheet `TS_RNA-seq` uses a different summary. Count a window once if at least one replicate clears the threshold. This reproduces **208 of 208 cells** in C5:R17 from the [2C data](https://zenodo.org/records/10980486/files/2C_data.csv?download=1). CZB154 appears in row 16. ZDB564 has no row, so its figures below are additional comparisons.

| Non-genic windows | As filed | Exchange second replicates | Omit second replicates |
|---|---:|---:|---:|
| CZB154 above 1 TPM | 1,796 | 2,139 | 1,398 |
| CZB154 above 5 TPM | 331 | 323 | 280 |
| ZDB564 above 1 TPM | 2,608 | 2,302 | 2,082 |
| ZDB564 above 5 TPM | 346 | 346 | 312 |

The most sensitive published count rises by 343 windows (19.1%) on exchange. At 5 TPM, all three CZB154 results stay below the ancestor's 399 and ZDB25's 573. Dropping one library gives every window fewer chances to pass. Dropping CZB154 replicate 1 instead gives 288 and dropping replicate 3 gives 325. The [full table](../../src/static/blount-2012-impact-windows.csv) includes the per-library means, all cutoffs and those controls.

## Which isolate is in Figure 8?

Figure 8 shows five selected time points on the left and lineage histories on the right. For each final plot on the left, I extracted the maximum and minimum at each of 199 positions. I compared the 398 endpoints with every available 31,500-generation profile and the 33,000-generation isolate in [S4 File](https://doi.org/10.1371/journal.pbio.3002418.s004). I used Pearson correlation to accommodate different printed axis scales.

| Panel | Region | ZDB25 | ZDB564 | CZB154 |
|---|---:|---:|---:|---:|
| A | 3015771 | >0.99999 | 0.715 | 0.941 |
| B | 4110237 | >0.99999 | 0.852 | 0.868 |
| C | 4415710 | >0.99999 | 0.963 | 0.968 |

Only ZDB25 matches in all three [comparisons](../../src/static/blount-2012-impact-figure8.csv). The displayed curves still provide examples of transcription separated by thousands of generations. The endpoint comparison does not verify every printed TPM or imply uninterrupted expression between sampling dates.

### What about the two late branches?

Both isolates have profiles in eight of nine S4 regions. The ninth (2103915) is marked deleted in both. The [Figure 8 download](https://zenodo.org/records/10980486/files/Fig_8.zip?download=1) has files for 3015771, 4415710 and **1776434**. That last set matches another S4 region. It does not supply the time-series files for panel B, **4110237**. The separate S2 archive for that coordinate concerns other expression conditions.

Where files are available I summed the plotted coverage across positions and replicates. In panel C's region these sums for ZDB564 and CZB154 are 2,734 and 3,033. Exchanging the second replicates yields 4,118 and 1,649. Omitting them gives 2,230 and 1,145. The raw ordering changes. Coverage also depends on library size, and a single fragment can contribute at many positions. These sums cannot establish a biological difference or a reversal of a reported effect.

For every profile with three replicates, S4 gives a minimum, mean and maximum at each position. The middle value is three times the mean minus the two extremes. I calibrated the vertical axis against the major grid lines and rounded to integers. For the three available regions and three named isolates, **5,373 of 5,373** reconstructed values matched the sorted deposited triples (3 × 3 × 199 × 3). Sorting loses the replicate identities.

For the remaining profiles, write S for the sum at a position, m for its minimum and M for its maximum. Removing one replicate leaves between S − M and S − m. For an exchange, add the other isolate's minimum to the low end and maximum to the high end. Summing the bounds across positions is conservative because the same replicate must be removed throughout. For the missing B files, even removing the highest value everywhere leaves at least 966 and 701 units of summed coverage in ZDB564 and CZB154. Both remain above zero in A, B and C under either treatment. Two weaker regions (1101970 and 1462266) could lose all ZDB564 coverage. The [coverage results](../../src/static/blount-2012-impact-coverage.csv) give exact totals where available and bounds elsewhere.

## What remains unresolved

The [time-series script](https://zenodo.org/records/10980486/files/Start_to_coverageplots_TS.sh?download=1) includes both isolates. It refers to separate 100- and 200-base results, selects positive changes with adjusted P below 0.05 and describes a manual review. The release lacks the complete replicate count matrices for that screen, the fitted comparisons and the two referenced results tables. The 400-base windows and the selected coverage curves cannot reproduce the full multiple-testing correction. I cannot certify the nine significant candidates, the five classified as new, or every colored branch in Figure 8 under either change.

The [candidate table](https://doi.org/10.1371/journal.pbio.3002418.s006) identifies 4110237 as the time-series-only contribution to the paper's final list. Its signal is visible already at 10,000 generations in Figure 8B. Whether it would still be selected needs a refit. The separate 50,000-generation comparisons and Figure 9 population DNA measurements do not use these two RNA libraries. Changing the selection could change which trajectories merit inclusion. The frequencies themselves would remain the same.

## Reproduce the checks

Use the [script](study_impact.py) in this repository. Place the [article PDF](https://journals.plos.org/plosbiology/article/file?id=10.1371/journal.pbio.3002418&type=printable), S1 File, S4 File and the two Zenodo downloads above in one directory as `main.pdf`, `s001.xlsx`, `s004.pdf`, `2C_data.csv` and `Fig_8.zip`. The script checks their SHA-256 digests before using the printed layout. It also reads the earlier six library totals from this repository. Tested with Python 3.10, numpy 1.26.4, pandas 2.2.3, openpyxl 3.1.5 and PyMuPDF 1.25.1.

```sh
python tools/blount-2012/study_impact.py INPUT_DIR OUTPUT_DIR
```

The script reads published tables and PDF drawing coordinates offline. It neither executes downloaded study code nor reassigns the original files.
