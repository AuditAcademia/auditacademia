# What the 12 tumor arrays can tell us

All six iMet tumors share a scan date with four melanocyte controls. All six iHRAS tumors were scanned 254 days later. See the date fields in the CEL headers and [chip_audit.csv](chip_audit.csv). The dates identify scans. They do not date a biopsy, onset, RNA extraction or hybridization. A filename that includes March 17 does not override the March 18 instrument timestamp. The headers show one instrument ID. Among tumors the columns for model and date are identical after binary coding. Adding both to an intercept gives rank two, so separate coefficients cannot be estimated from these observations. The four controls provide no cross-date bridge.

## Reproduction

Download the following into one input directory. Check the hashes in [audit_log.txt](audit_log.txt) before comparing results. Live annotations can change.

| Local name | Public input |
| --- | --- |
| matrix.gz | [GSE29074 series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29074/matrix/GSE29074_series_matrix.txt.gz) |
| raw.tar | [GSE29074 CEL archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29074/suppl/GSE29074_RAW.tar) |
| platform.txt | [GPL8321 full SOFT record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL8321&targ=self&form=text&view=full) |
| mgi.txt | [MGI human and mouse homology classes](https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt) |
| homo.txt | [HomoloGene build 68](https://ftp.ncbi.nlm.nih.gov/pub/HomoloGene/build68/homologene.data) |
| cdf.tar.gz | [mouse430a2cdf 2.18.0](https://bioconductor.org/packages/3.24/data/annotation/src/contrib/mouse430a2cdf_2.18.0.tar.gz) |

Run from this directory, with Python 3.10+ and the standard library. Replace INPUT and OUTPUT with your directories. Keep s2_ids.csv beside the script. The parent verify.py checks these row and gene IDs against Table S2 A78:A372.

```sh
python array_audit.py INPUT OUTPUT --chips
python specificity.py INPUT OUTPUT
```

The first script reads integer probe positions from the pinned array definition without loading an R environment. It checks all 22,690 probe set keys against the matrix. Without --chips the matrix analysis runs alone. The second script needs both matrix and chip outputs.

## Evidence of a measurement difference

The public platform and raw headers identify Mouse430A_2. Supplement p. 8 names Mouse Genome 430 2.0. A naming error is one possibility. Use the actual platform before rerunning any filter.

* Each of six BioB hybridization control probe sets separates the two models in the deposited values. Their per-array mean ranges from 8.581 to 9.089 in iMet and 7.473 to 8.207 in iHRAS. Even replacing each tumor column by the mean across sorted tumor columns at each rank, averaging tied ranks, leaves those ranges apart. BioC means separate too. BioD and Cre overlap. These are technical controls. They cannot diagnose infection.
* In raw intensities, take the median of perfect matches within each set, then the median across sets for the same target. All four control groups separate. To check overall brightness, estimate background from the dimmest 2% of expression cells in each of 16 zones, smoothing by inverse squared distance with 100 added to the denominator. The background-subtracted BioB/Cre ratios are .0351–.0404 and .0170–.0286. BioC/Cre overlaps. This diagnostic has no calibrated mapping to an individual gene’s error.
* As an independent noise measure, average the pixel SD divided by the square root of pixel count for the 669 dimmest expression features per zone. Even taking the most favorable ordering of ties, the July tumor minimum exceeds the March maximum. For 11-pair sets outside AFFX, the mean slope of log2 intensity against probe position also separates. These descriptive checks do not identify a mechanism or a failed array.
* ras4 has the largest processed 3′/5′ ratios for both actin and Gapdh. For the FSCN1 set 1416516_at its median raw perfect match minus mismatch is −1, compared with 64–205 in the other five iHRAS tumors. A low signal could reflect biology, quality or both. Other indicators point elsewhere. For example ras3 has more probe sets over four log units below its peers’ median. I kept all arrays in the main comparison.

## The twofold rule

Take probes with a single numeric mouse Entrez ID. Map the 295 higher-expression or amplified human rows using MGI homology classes. For each gene take the largest mapped probe ratio, calculated as two raised to the difference of group means on the deposited log scale. This gives a gene every chance to pass and can favor genes with more probes. Repeat the maximization after each omission. The threshold is inclusive. The four melanocyte controls never enter the ratios.

| Gene | Full ratio | Lowest single omission | Omission | Below 2 of 12 | Below 2 of 36 balanced pairs |
| --- | ---: | ---: | --- | ---: | ---: |
| ACP5 | 2.827 | 1.981 | cMet4 | 1 | 2 |
| FSCN1 | 3.666 | 1.649 | ras4 | 1 | 6 |
| HOXA1 | 2.458 | 1.789 | ras3 | 1 | 5 |
| HSF1 | 2.006 | 1.893 | cMet5 | 6 | 17 |
| NDC80 | 3.635 | 3.157 | ras1 | 0 | 0 |
| VSIG4 | 3.644 | 2.910 | cMet6 | 0 | 0 |

Of 286 mapped rows, 274 pass and 211 stay above the threshold in every single omission. Omitting ras4 removes 28 passes and adds one. Arithmetic means after back-transformation give 282 passes and 190 stable passes. HomoloGene build 68 maps 280, with 269 passes and 208 stable. It misses the mouse link for human ACP5. Neither mapping is the original 2011 snapshot. We cannot reproduce the authors’ present calls, SAM selection or the two human evidence channels from this filter alone.

The intensity overlap counts in the log use four different definitions. We compare each gene’s average tumor signal with the full BioB-to-BioC range, the union of the four model-specific ranges, and the interval between global means. The last count requires a signal between the two controls in at least six tumors. These counts are descriptive and give no false positive rate.

## Alternative explanations

The median of Ddx3y, Eif2s3y and Kdm5d exceeds Xist in ras5 and ras6. This is a proxy without verified donor sex. Removing both preserves the direction of all 286 contrasts and leaves all six candidates above twofold. The nine-gene myeloid proxy averages Cd68, Csf1r, Aif1, Lyz2, Itgam, Mrc1, Cd163, Tyrobp and C1qa. It excludes the candidates. For these tissue comparisons use the median across probes per sample. Pooled ranks mix within-model and between-model differences. The final column in tissue_scores.csv correlates ranks assigned separately within each model. Six samples per model and marker overlap between cell types limit interpretation.

Figure 1B shows six HGF bars. The printed and reversed orders correlate very differently with the iMet Hgf values, about .013 and .969 respectively using log heights. Five of 720 permutations reach the latter correlation. We examined ordering after seeing the plot. This is a matching exercise without a prespecified order, verified identity key or wound information. It cannot assign a tumor to an animal. See verify.py for bar measurements and specificity.txt for the effect of removing the smallest pair.
