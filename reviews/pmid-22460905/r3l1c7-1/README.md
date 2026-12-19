# When 8 means two different things

Barretina and colleagues measured responses to 24 compounds and tested whether molecular features could predict which cell lines were sensitive. The [paper](https://doi.org/10.1038/nature11003) defines IC50 as the concentration for 50% inhibition. Supplementary Methods pp. 10–11 explain that curves are fitted and the maximum concentration can serve as a placeholder for inactivity. A reader using the IC50 column alone cannot distinguish that placeholder from a measured crossing.

**The November 2012 workbook keeps every one of the 11,670 IC50 entries.** Both editions give 8 µM to 37 line–compound records with at least 50% inhibition at every listed dose. The [addendum](https://doi.org/10.1038/nature11735) addresses normalization and direction. It does not promise a particular change to out-of-range handling. The comparison below establishes what changed without inferring intent.

## Start with two rows of Table S11

| Paclitaxel | KMS-11 | KMS-12-BM |
|---|---:|---:|
| March row | 7910 | 7911 |
| November row | 5469 | 5470 |
| Inhibition at 0.0025 µM | 72% | 48% |
| Inhibition at 0.008 µM | 92% | 88% |
| Inhibition at 8 µM | 97% | 97% |
| IC50 in µM | 8 | 0.002641938 |
| Raw area | 7.4167 | 7.0860 |
| Normalized area | 7.40 | 7.00 |

Read doses in E and change the sign of F for inhibition. KMS-11 has higher medians at seven doses and ties once. The IC50 entries imply the reverse order if both are treated as measured concentrations. Their ratio of 3,028.08 describes the stored numbers. It cannot quantify a biological difference. The authors did not make a specific efficacy claim for this pair.

A monotone curve consistent with the printed KMS-11 medians would reach 50% by the lowest dose. The actual fitting inputs may differ. No exact crossing below the grid can be reconstructed from these medians. A useful release would separate below-range, in-range, above-range, and unresolved fits. The archived material does not establish which software branch produced any particular 8.

## What changed in the workbook?

I joined the releases on **primary name and compound**. Each key occurs once in each workbook. March K matches November J, and the old M matches November P, now identified as raw area. November L contains normalized area and differs from P for 11,624 rows. The November file corrects TOP2 to TOP1 for 821 irinotecan or topotecan rows. At A128 the CCLE identifier for HEC-251 with 17-AAG changes to a single letter, b. The primary name is intact. This explains 505 distinct identifiers versus 504 primary names in the revision. In six records November N lists eight raw values beside seven doses. I did not align those raw vectors by position.

There are 6,499 IC50 entries of 8. Among 74 records with at least 50% inhibition throughout, 37 have this code. All 37 are labelled sigmoid. The group comprises 35 paclitaxel lines and one each for PD-0325901 and panobinostat. Requiring strictly more than 50% retains 36. Requiring more than 50% after subtracting one listed SD retains 17. Requiring at least 50% in the raw medians as well retains 31. These are descriptive checks using the same data.

Among the 80 paclitaxel entries at 8, **35 always reach the threshold, 22 never do and 23 cross it or touch it at some doses**. The seven-dose record KNS-62 counts in the 35 but does not enter the eight-dose ordering test. SIG-M5 ranks seventh of 503 by raw area and fifteenth by normalized area using one plus the number strictly higher.

## How many rankings change?

Compare two complete curves only on identical grids. Count the pair once when one line has at least as much inhibition at every dose and strictly more somewhere. A reversal means that stronger line has a larger IC50. The denominator includes IC50 ties. Each line contributes to many pairs.

| Comparison | Ordered pairs | IC50 ties | Reversals | Share |
|---|---:|---:|---:|---:|
| Paclitaxel, 499 complete curves | 49,931 | 2,474 | 11,460 | 22.95% |
| Same, require a ten-point lead at every dose | 22,167 | 1,776 | 5,424 | 24.47% |
| Other 23 drugs combined | 250,286 | 65,803 | 2,967 | 1.19% |

Of the 11,460, the stronger line has an IC50 of 8 in 10,584 pairs and is one of the flagged 35 in 8,138. Omitting the flagged lines leaves 3,322 reversals among 40,082 ordered pairs. Fits, noise and unobserved dose ranges can all contribute. The pair count measures the consequence of reading a field literally. It is not a count of independent errors.

## A second run changes the picture

The [second addendum](https://doi.org/10.1038/s41586-018-0722-x) provides author-calculated OUTPUT values alongside instrument readings. I used only the calculated single-agent values for NVP-LEE850-NX-1, grouped by exact primary name, plate group and dose. I matched concentrations to the printed grid within 2.5%, excluding 80 off-grid entries, none for the flagged names. A complete group covers every listed dose for that line. The check does not renormalize raw luminescence.

For 33 of the 35 flagged names, at least one complete group matches all printed medians within half a percentage point. For 34, at least one group reaches 50% throughout. For 18, some groups meet that criterion and others do not. KMS-11 has first-dose medians of 72.138% and 1.641% in different groups. The first matches the printed curve. The source does not identify the exact mapping from runs to reported fits. This is why a blanket substitution would be unsafe.

## Following the numbers into 2015

[Haibe-Kains et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4237165/) specify the November normalized IC50 field. I inspected their import script without running it. [Pozdeyev et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5239501/) previously discussed the general cap. The strongest row-level trace comes from [the CCLE and GDSC consortia](https://doi.org/10.1038/nature15736), Supplementary Data 1. For all 503 paclitaxel lines, column G matches the natural log of the 2012 IC50 and E matches March area within 1e−9. I matched D to the CCLE name, using A for M059J where D is missing. The 35 entries reappear as ln(8). A further flagged entry for PD-0325901 also reappears. Panobinostat is outside the 15 drugs. See carried.csv.

KMS-11 and KMS-12-BM are rows 6094–6095. Neither has a GDSC measurement there. **Eight other flagged paclitaxel lines have both values.** Every one of the eight is below 1 µM in GDSC. A separate experiment can disagree for many reasons. I kept GDSC fixed and changed only the treatment of CCLE entries.

| Paclitaxel comparison | Pairs | Pearson r, log concentrations | Spearman | Same side of 1 µM |
|---|---:|---:|---:|---:|
| Supplied values | 88 | −.054 | .061 | 59 |
| Exclude the eight | 80 | .123 | .215 | 59 |
| First dose for the three meeting the rule in every available complete group | 88 | .014 | .141 | 62 |
| First dose for the six with a matching group | 88 | .087 | .228 | 65 |
| First dose for all eight | 88 | .187 | .312 | 67 |

The calculations use G and I, the latter capped by the authors. Using H instead gives −.061 and .173 for the first and last scenarios. The sign changes around weak correlations. This is an exploratory complete-case calculation. The overlap inventory lists 90 paclitaxel lines, while 88 rows contain both log values. These results should not be substituted for a published figure without its filters. Restricting to the three is a check over observed groups, including lines with only one group.

Supplementary Data 2, Cell line counts, row 79 gives a 421/82 CCLE split at 1 µM. I reproduce it with G below zero versus the rest. Moving all 35 to the first dose gives 456/47. This illustrates a change of classification under a stated convention. On the GDSC side the same row gives 360/0, whereas H and I each give 281/79. That discrepancy already exists before changing any CCLE value. The threshold, transformation and source population need reconciliation. I have not attributed a reversal to an entire later paper.

## What still holds?

- **SLFN11.** In [revised Figure 14b](https://doi.org/10.1038/nature11735) all 16 lineages have a drug with r ≥ .2. Nineteen solid bars span 12 lineages at the figure’s FDR below .25. Colorectal, lymphoma other, multiple myeloma and soft tissue have only hatched bars. Bar signs reverse between versions and the fills stay fixed. This reconstructs a display convention. It does not recalculate the FDR. A conventional two-sided test at exactly .2 requires 97 independent observations for p < .05. Actual coefficients can be much larger. The paper reports an external NCI-60 check and a null knockdown result. The figure of primary tumours shows expression, without response outcomes.
- **Model selection.** S7 has ten thresholds of .80 plus .50, .35 and .40. The S8 caption allows exceptions when fewer than five features would remain. Supplementary Methods p. 14 separates cross-validation from bootstrapping. The exact alternative cutoffs deserve explanation. The thresholds alone cannot demonstrate leakage or overfitting.
- **Identity.** S1 rows 100, 120 and 263 share an identity note. [Cellosaurus CVCL_1992](https://www.cellosaurus.org/CVCL_1992) now classifies COLO 699 as melanoma and flags contamination. The authors describe identity review in Supplementary Methods pp. 6–7. The data establish a tissue-label problem for reuse. They do not establish historical intent or who shared a validation fold. Test related groups together. The study reports screening for mycoplasma. Neither infection, inflammation, culture drift nor a particular mutation can be isolated as the cause of the discrepancies from these tables.
- **Tumour resemblance.** The median diagonal correlations in S3–5 reproduce. The matching tumour ranks first for 10/12, 15/18 and 9/17 cell-line groups respectively. Ranking was an extra check. The mutation comparison excludes TP53, uses varying gene coverage and cannot establish loss of tissue identity.
- **Activity area.** Linking by primary name assumes RKN refers to the same line despite two tissue labels. For S1 profiling flags, higher normalized area favours myeloma over other blood lines in about 87% of AEW541 pairs and blood over solid in about 83% of panobinostat pairs, splitting ties. These subsets differ from the figure populations. March and November raw area are the same. The normalized measure changes some ranks. See area.csv and version.txt.
- **Exploratory blood versus solid contrast.** In 478 S1-flagged lines with paclitaxel measurements, ranking by lower IC50 gives two-sided Mann–Whitney p = .05098, .000142 after omission and .00000133 with first-dose substitution. The first and last pairwise probabilities are .574 and .684. This comparison was created for the audit. The measures are related, lines are not all independent, and the alternatives were selected after seeing the data. No clinical inference follows.

## Reproduce

See review.json for source URLs and SHA-256 hashes. Save the files under the short names below or supply their downloaded names. Scripts read data locally. No original research code was executed. The source files remain with their publishers.

| Input | Source |
|---|---|
| march.xls, original.pdf, methods.pdf | [Article](https://doi.org/10.1038/nature11003), tables and the two supplements |
| november.xls, revised.pdf | [First addendum](https://doi.org/10.1038/nature11735), tables and figures |
| nih.xlsx | [Manuscript supplement 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC3320027.1/NIHMS361223-supplement-4.xlsx) |
| wells.txt | [Second addendum](https://doi.org/10.1038/s41586-018-0722-x), Supplementary Data 1 |
| data1.xlsx, data2.xlsx | [2015 consortium](https://doi.org/10.1038/nature15736), Supplementary Data 1 and 2 |

Keep sheetread.py beside the other scripts. The first two commands use Python’s standard library. Omit batches.csv from the second to skip the two plate-specific scenarios. The last two use xlrd 2.0.2, NumPy 1.26.4, SciPy 1.15.3 and PyMuPDF 1.25.1. I used Python 3.10.11.

```text
python wells.py nih.xlsx wells.txt
python trace.py nih.xlsx data1.xlsx data2.xlsx batches.csv
python compare.py march.xls november.xls
python figure14.py original.pdf revised.pdf
```

The matching text outputs are well_check.txt, reuse.txt, version.txt and bars.txt. Rank tests use average ties and the asymptotic two-sided calculation with continuity correction. Figure estimates come from vector bar outlines calibrated to the numbered ticks. The evidence files contain derived results and row locators. No raw assay archive is redistributed.
