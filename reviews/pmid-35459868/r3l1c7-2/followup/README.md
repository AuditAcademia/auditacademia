# Koppula et al. 2022 | Local checks for review

The local report generator creates Koppula-checks.html with switchable PDF overlays. The site also has a [figure comparison](https://auditacademia.org/koppula-2022/figures/). All changes to figures are labeled. Hypothetical extra series are mathematical reconstructions and must never be presented as animal records. Do not infer personal responsibility from file properties. This material contains no finding of misconduct.

## Repeat the audit

Use Python 3.10 in a clean virtual environment in this followup folder. The PDF coordinates were read with PyMuPDF 1.25.1. Drawing indices can change between versions. The numerical assertions in the scripts help detect those changes.

    python -m pip install PyMuPDF==1.25.1 numpy==1.26.4 scipy==1.15.3 openpyxl==3.1.5
    # Save the source files under inputs as described below.
    python scan.py inputs
    python report.py inputs

Create an inputs directory and save the [article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC9033817.1/PMC9033817.1.pdf) as article.pdf. Save the supplementary figures PDF (MOESM1) and workbook (MOESM4) under their original names from the parent README. For the comparison studies, use the 16 additional workbook links below. Keep the publisher filenames in inputs. The main paper analysis in scan.py, check.py and trace.py also works with just the three Koppula inputs. Run the full set for the related-paper screen in validation.py and the HTML in report.py. The scripts read local files only. No macros are executed. Inspect downloaded scripts first and use an isolated environment with public inputs. The script directory must be writable. Work in a copy because the steps regenerate the tables. Empty final fields appear as NA. Use the submitted manifest.tsv to check hashes before running scan.py. Metadata, raw XML values and the Yan table extract are generated locally only.

## What the tables contain

- manifest and sheets list all 17 source workbooks with 60 worksheets and the numeric-cell counts. Article and supplement checksums are in check.py and the material list in the parent review. The 2022 paper has 15 sheets, one containing images with no tabular readings. OOXML inspection reads the XML worksheet relationships, stored v strings, formula tags, row and column visibility flags, and workbook properties. The float column is a shortest round trip in Python. Inspect raw_xml.tsv in a text editor to see the full stored strings.
- figures shows all 40 shared 6n means and 32 S7j means, sample SDs, SEMs, and errors in axis units, points and pixels at 300 dpi. An empty PDF bar means no separately recoverable bar. In 6n the control has ten readable bars, the combination has eight and the single-treatment groups have nine each. Graph coordinates are approximate.
- contrasts reports unadjusted independent two-sided Student and Welch calculations by visit, and six-comparison Bonferroni and Sidak alternatives with pooled variance for the four-arm endpoints. The S2c tests are illustrative only. Reusing the same columns across days, dependence across normalized doses or shared instrument data can invalidate independence assumptions. In 6q, S7f and S7h, the nominal tests treat microscope fields as units. There is no mapping from six fields to animals.
- extra_value_check and single_replacement examine what could fit each PDF mean and half-bar within 2 mm³. A blank entry in the compatible columns field means no single replacement fits both. No extra value was inserted in the original group tests.
- grid_sensitivity and possible_curves use the mean and SD together. For every step sequence, each mean constrains the starting value to an interval. Adding x to n readings with mean m and sample variance v gives variance (n−1)v/n + (x−m)²/(n+1). Intersect the permitted intervals for all visits. Overlapping intervals of allowable amplitudes do not count as different sequences.
- predict_bars fits a different model to the means alone. Multiply a starting scalar by the cumulative factors f. Regress six times the plotted mean minus the sum of the five supplied readings on f through the origin. Rank all 3,125 five-step paths by their error in the means. Calculate SDs after selecting the path. The target figure and factor set were already known. This check is exploratory. It is independent of SD in its objective only. Leave-one-visit predictions are blank where the remaining visits give a tie. No estimates are actual measurements.
- conditional_pairings is explicitly conditional on preserved source order. order_sensitivity enumerates every within-group assignment of mass to volume and reports the full range of coefficients of variation. Pairings between groups are never used. Endpoint group totals are invariant to permutation.
- multipliers gives the tolerance for both terms rounded to five decimals. caliper checks positive lengths and widths up to 20 mm, allowing either orientation. No instrument precision is assumed as fact.
- cell_death and cell_contrasts concern the two rescue triplets per drug at the end of the Fig.3j workbook block, mapped by treatment labels to graph 3l. The axis is rasterized and the marker positions are vector paths. viability reports all 12 high-dose relationships using decimal rounding half up. S5a includes all five plotted series. S2c reports three possible conventions including scaling each entire condition or each replicate separately.
- patterns and runs are exploratory candidates, including expected serial dilutions and rounded discrete scores. The scan covers positive ordered neighbor pairs in both directions using six-decimal ratios, seven-decimal differences, binary64 fraction-bit differences, and fractional decimal differences modulo one to six places. Exponents and signs are excluded from the fraction-bit delta. Shared bit patterns are common for powers of two. Entropy is Shannon entropy in bits, computed on the six-decimal ratios. It depends on the number and type of measurements and has no calibrated significance threshold.
- specific_screen tests all positive adjacent pairs for the specified ratios and +10.78. six_windows requires six contiguous pairs with at least four different values on each side and a common nonzero delta or nonunit ratio. Overlapping windows are not independent. The related-study screen is limited to four papers with public source workbooks, overlapping authors and a related topic. It mixes axes, data, summaries and cached outputs, so the counts are descriptive. yan4i is a related lead with repeated values outside the highlighted comparison.

## Primary sources

Koppula et al. https://doi.org/10.1038/s41467-022-29905-1
Zhang et al. https://doi.org/10.1038/s41467-021-21841-w
Mao et al. https://doi.org/10.1038/s41586-021-03539-7
Yan et al. https://doi.org/10.1038/s41467-023-39401-9
Lee et al. https://doi.org/10.1038/s41467-023-44412-7

Figure excerpts from Koppula et al. (2022), CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ . Cropped with a switchable analytic overlay. Data remain attributed to the original authors. The reviewer's interpretations and methods are separate from those of the authors.

## Comparison inputs

- [41467_2021_21841_MOESM8_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7952727.1/41467_2021_21841_MOESM8_ESM.xlsx)
- [41467_2023_39401_MOESM4_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10281978.1/41467_2023_39401_MOESM4_ESM.xlsx)
- [41467_2023_44412_MOESM5_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10761718.1/41467_2023_44412_MOESM5_ESM.xlsx)
- [41586_2021_3539_MOESM10_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM10_ESM.xlsx)
- [41586_2021_3539_MOESM11_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM11_ESM.xlsx)
- [41586_2021_3539_MOESM12_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM12_ESM.xlsx)
- [41586_2021_3539_MOESM13_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM13_ESM.xlsx)
- [41586_2021_3539_MOESM14_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM14_ESM.xlsx)
- [41586_2021_3539_MOESM15_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM15_ESM.xlsx)
- [41586_2021_3539_MOESM16_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM16_ESM.xlsx)
- [41586_2021_3539_MOESM17_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM17_ESM.xlsx)
- [41586_2021_3539_MOESM5_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM5_ESM.xlsx)
- [41586_2021_3539_MOESM6_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM6_ESM.xlsx)
- [41586_2021_3539_MOESM7_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM7_ESM.xlsx)
- [41586_2021_3539_MOESM8_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM8_ESM.xlsx)
- [41586_2021_3539_MOESM9_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03539-7/MediaObjects/41586_2021_3539_MOESM9_ESM.xlsx)
