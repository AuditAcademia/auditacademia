# Skin repair and the Scott tumor comparison

## What overlaps

Across 10,004 shared genes, the rank correlations between the tumor comparison and the three day-seven skin comparisons were −0.0487, +0.0860 and +0.1512. The skin studies correlated more closely with one another (+0.2585 to +0.6803). The tumor contrast shows little overall agreement with acute skin repair. Some selected genes do share that response.

Each cell below is a difference of mean expression on the study's analysis scale. Positive means higher in iMet than iHRAS for tumors, or higher on day seven than at baseline for skin. Magnitudes across platforms are not interchangeable.

| Gene | Tumors | GSE23006 | GSE113081 | GSE273056 |
| --- | ---: | ---: | ---: | ---: |
| Acp5 | +1.499 | −0.082 | −0.225 | +0.634 |
| Fscn1 | +1.014 | +0.383 | +2.525 | +1.808 |
| Hoxa1 | +1.297 | +0.103 | +0.224 | +0.482 |
| Hsf1 | +1.004 | +0.060 | −0.189 | −0.553 |
| Ndc80 | +1.862 | +0.376 | +1.527 | +1.154 |
| Vsig4 | +1.866 | −0.220 | +0.630 | +1.763 |
| Hgf | +3.101 | +0.362 | +2.897 | +1.248 |
| Krt16 | −3.402 | +4.500 | +6.475 | +4.108 |
| Krt6a | −2.841 | +0.625 | +4.799 | +2.844 |

Three of the six candidates rose in all three skin comparisons. **Fscn1 and Ndc80 retained that direction after every single-sample omission.** Hoxa1 changed sign in some omissions in GSE23006 (range −0.122 to +0.275). None of the six exceeded +0.5 in every study. Hgf remained positive across the omission checks. The keratins Krt16 and Krt6a rose at all 17 skin time points and were lower in iMet tumors. The proportion of epidermis in bulk samples could affect that contrast.

## Selection and the comparison group

From the higher-expression portion of [Scott et al., Table S2](https://doi.org/10.1016/j.ccr.2011.05.025), 244 of 295 symbols matched the common panel after ignoring case. Each row below requires an increase in all three day-seven contrasts.

| Rule | Higher-expression list | Other common genes | Matched comparisons |
| --- | ---: | ---: | ---: |
| Above zero | 94/244 (38.5%) | 1,927/9,760 (19.7%) | 738/2,440 (30.2%) |
| Above 0.5 | 10/244 (4.1%) | 320/9,760 (3.3%) | 157/2,440 (6.4%) |

The direction-only gap narrows from 18.8 to 8.3 percentage points with matching. At the larger threshold the matched percentage exceeds the selected percentage. Requiring positivity after all single-sample omissions leaves 52/244 selected and 1,214/9,760 other genes. Thresholds and deletion checks describe sensitivity. They carry no claim of statistical significance.

For matching, standardize each gene's mean across the twelve tumor arrays and its iMet minus iHRAS difference by the corresponding standard deviation across all common genes. For each selected gene, take the ten closest genes by Euclidean distance outside both S2 lists. Ties follow sorted symbols. The 2,440 slots represent 938 distinct genes, with up to 18 uses of one gene. Counting each matched gene once gives 249/938 (26.5%) positive. The matched comparison asks how much overlap remains among genes with similar observed tumor differences. Selection, gene dependence and control reuse preclude treating slots as independent observations.

The historical symbol join can miss renamed genes or misrepresent orthology. An alternative join through human Entrez IDs and [MGI homology classes](https://www.informatics.jax.org/downloads/reports/index.html) yielded 267 distinct common mouse symbols for the higher section. Of those, 100 (37.5%) were positive in all three studies, versus 30.9% of matched slots. A homology class can include several genes. These counts refer to mouse symbols.

## Breadth, timing and interpretation

To form a repair score, rank gene differences within each of the three day-seven studies, then average those ranks across studies. For each tumor take its mean expression among the highest-ranked genes minus the mean among the lowest-ranked genes. Ranking uses the skin contrasts alone. With 50, 100 or 250 genes at each end the average score is higher in iHRAS. With 500 or 1,000 it is higher in iMet. The score's direction depends on how broadly repair is defined.

Across 17 time points from six hours to 14 days, the pairwise rank correlations with the tumor contrast span −0.1145 to +0.1739. Several contrasts share the same reference samples. They are statistically dependent. The mean latency for biopsy-associated tumors in the Scott supplement was about 12 weeks. A transient response might subside by tumor sampling. Established tumors can also show inflammation or repair-associated expression without an initiating biopsy. These comparisons cannot recover donor wound history, identify a microbial exposure, separate model from scan date, or attribute subsequent spread to a specific cause.

## Inputs and computations

- [GSE29074](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29074) supplies the six iMet tumor profiles GSM720430–435 and six iHRAS profiles GSM720436–441. Exclude the four melanocyte controls.
- [GSE23006](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23006) contributes skin samples only, three per time point including baseline. The main analysis uses the probe IDs shared with the tumor platform and GEO's GPL8321 annotation. Using all available skin probes with GPL1261 annotation yields a day-seven correlation of −0.0417, with 92/244 selected genes positive in all studies.
- [GSE113081](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113081) contributes the laboratory mouse count file only, with three baseline, four day-seven and four day-14 columns. Remove ERCC rows and strip the gene-number prefix. Including the controls in library totals is a sensitivity analysis.
- [GSE273056](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273056) contributes four columns per time point in the deposited count file. Its metadata disagree about sampling times and replicates. The file headers define the groups used here.
- [GSE76144](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76144) contributes two intact, two day-one and two day-four profiles on GPL6246. It has no day-seven comparison.

Use deposited array values, omit AFFX controls and empty or multi-symbol annotations, and take the within-sample median across probes per symbol. For sequencing data, sum rows with a shared symbol. Divide by the full column total and multiply by one million. Retain genes reaching one count per million in at least three samples across the full series, then take log2(CPM + 0.5). These filters remain fixed during sample omissions. S2 symbols come from column B, rows 78–372 and 6–70. The optional MGI join uses column A. This analysis does not recreate the original SAM screen.

Spearman correlations in the JSON use the fixed intersection of the tumor comparison and three day-seven studies. The time-point CSV uses each study's own intersection with the tumors, so its day-seven estimates differ slightly. The focal CSV gives ascending percentile ranks within the fixed panel. The scores CSV gives group means and differences.

## Reproduction

The `input_files` section of `wound_summary.json` lists download URLs, local names and SHA-256 digests. Place the four wound files and three platform annotations in `inputs` using the indicated names. Supply the GSE29074 series matrix, original Table S2 workbook and optional MGI report separately. The script reads local files only.

```text
python wound_audit.py inputs matrix.gz mmc2.xls --mgi mgi.txt --out results
```

Tested with Python 3.10.11, NumPy 1.26.4, pandas 2.2.3, SciPy 1.15.3 and xlrd 2.0.2. Leave out `--mgi mgi.txt` to skip the homology-class sensitivity analysis.
