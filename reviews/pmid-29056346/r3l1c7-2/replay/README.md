# Can we rerun the screen on exactly the same data?

The original [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720395/) describes 9,699 paired exomes downloaded in late 2015. The authors retained 7,664 tumors. Of these, 6,642 came from 24 types reprocessed with CaVEMan and cgpPindel. The other 1,022 came from five types where the authors used public TCGA calls.

We found study tables, contemporary calls and [the October 2017 code](https://github.com/im3sanger/dndscv/tree/de674159d6422c672794b2304d06564806ae1549). We could not locate the final author-specific calls, exact script or unadjusted 20,090 × 30 matrix. The tables alone cannot implement these steps.

* Match the pairs, apply the unmatched-normal mask, require at least 10 reads in the matched normal and recover at least half the public coding calls. Exclude tumors with over 3,000 coding mutations.
* Recheck significant genes using ShearwaterML. Adjust over sites × samples, remove mutations above 0.20 and refit. Resolve the 49 stated exclusions. Filtering a final list cannot replace this step.
* Use the actual 558-gene Census v73 exclusion set when fitting the indel background. The public code defaults to v81 with 602 unique names. Among the 221 printed rows alone, 15 additional genes appear in the later set. Obtain the separate 174-gene restricted testing list to check the additional 24 discoveries.

## Public archives from the study period

These are candidate releases. Sample-count matching was exploratory. We tried 26 scenarios, including different file dates, normal controls and leukemia coordinate mappings. See [every scenario](older/samples.tsv), [tissue results](older/tissue.tsv) and [sources and hashes](sources.tsv). Each cell below counts hits after the local adjustment. The last two columns remove the 49 names only after adjustment.

| Archive | Retained / under 500 | Published hits | Public formula | Offset and components |
| --- | ---: | ---: | ---: | ---: |
| KICH Nov 2015 | 66 / 65 | 2 | 3 | 2 |
| PAAD Nov 2015 | 145 / 145 | 7 | 10 | 10 |
| PCPG Aug 2015 | 178 / 178 | 3 | 3 | 3 |
| PRAD Jan 2016 raw | 497 / 494 | 11 | 12 | 13 |
| LAML Nov 2015 WXS remapped | 146 / 146 | 21 | 22 | 22 |

The first four match Table S1 at both ceilings. All 23 published hits appear under both formulas. Zero of their 24 published scores strictly between zero and one agree with the public fit to 10⁻¹². Before applying the 49 exclusions, KICH gives eight calls, including five names on that list. TTN drops from q = 0.00000946 to 0.99999991. Prostate KMT2C goes from 0.05204 to 0.04832. Changing how we treat alternative normal controls also changes this crossing. The leukemia archive retains 146 versus 136 in the paper. Two explicitly post hoc restrictions give 136 cases before coding overlap and 135 after it. None of these scenarios establishes an exact historical input.

## The 2017 formula on later data

We regrouped MC3 into the paper’s 29 cancer types, combining COAD and READ and leaving out CHOL, DLBC and UVM. Across these groups 10,029 patients enter. In the overlapping pool 10,024 have gene overlap and 9,921 remain after 103 high-burden exclusions. The separate 33-project analysis retains 10,074 in its pool.

We used the archived two-sided substitution and upper-tail indel combination. For each fit, we applied Benjamini–Hochberg once across all 602,700 **raw** combined probabilities and took the minimum adjusted value per gene. The corrected fit removes the extra unlogged predictors from lines 363 and 477. Everything else, including the package’s fallback behavior and mutation cap of three per sample per gene, stays in place. This tests sensitivity to the stated model. It does not demonstrate superior calibration.

* **636 to 635 significant gene–dataset pairs.** Five pairs cross 0.05. ATRX in PCPG, AKT1 in the pool and CHD4 in the pool also pass in other groups under both fits.
* **258 to 258 unique genes.** NKX2-2 in LGG goes from 0.049807 to 0.050042. ZNF253 in LAML goes from 0.050002 to 0.047838. Both are outside the historical 179. Exactly the same 158 historical names appear under both formulas. See [joint scores](matched/joint.tsv) and [qualifying pairs](matched/pairs.tsv).
* **257 to 257 after the 49 exclusions.** Only KRT5 is removed. Of those 257, 256 persist. The intersection with the historical 179 falls to 157 in both fits.
* The [per-dataset file](matched/samples.tsv) shows the smaller local testing families and fitted coefficient counts for substitutions and indels. Zero denotes the offset-only fallback. The indel fit changes from fallback to a full fit in MESO and SARC. The old source warns about adjacent variants, recurrence across patients and two ambiguous splice annotations in the pool. R 4.1.2 uses the first element in the latter comparisons. The paired fits share that annotation step. Different R versions can stop there.

## Reproduce the checks

Use Python 3.10+ with PyMuPDF, openpyxl, pandas, NumPy and SciPy 1.11 or later. Use the two PDFs and workbook links in the [review](../README.md). Work in a fresh copy of the scripts, keeping patient records, the large intermediate files and downloaded code outside the repository. Inspect scripts before execution. Download data separately from running R.

```sh
python reference.py 132324-2.xlsx PMC5720395.1.pdf
python prepare_fire.py archives inputs --download
python match_fire.py archives inputs --download
python lift_fire.py archives inputs --download
python laml_onco.py archives inputs --download
python normal_fire.py archives inputs
python laml_sensitivity.py archives inputs
```

The two post hoc leukemia files illustrate a failed attempt to match the denominator. GDC metadata can change. Compare response hashes to sources.tsv and omit the download option for cached sources. The alternative exports include multiple dates and control choices. Raw build 36 leukemia files cannot go directly into the hg19 model. Use the 26 run names in older/samples.tsv. For the distinct MC3 arm, follow the [MC3 preparation and checksums](../../../../tool-audits/pmid-29056346/r3l1c7-1/README.md) and run `python regroup.py mc3inputs bench` with an empty bench directory. This keeps PASS, wga and native_wga_mix calls and one row per case and variant.

We used network-disabled, read-only Docker runs with a separate output volume for each job. For each arm, stage its TSVs at the working directory root alongside historical.R, score.R, the generated table.tsv, excluded.txt and a clean copy of commit de674159d6422c672794b2304d06564806ae1549 named oldpkg. Use R 4.1.2, MASS 7.3-55, Biostrings, GenomicRanges and seqinr. The package data loader reads oldpkg/data. Rlibs can hold the installed dependency library. Do not mix up KICH.tsv or other shared filenames between the two arms.

Within the container, run `Rscript --vanilla historical.R KICH PAAD PCPG_aug PRAD LAML_wxs_hg19` for the example files, or supply all names from the first column of older/samples.tsv except the header. For the separate MC3 arm use the names from matched/samples.tsv. We ran the pool separately. CACHE=yes reuses the expanded reference, WORKERS selects parallelism. The alternatives share steps 1–4, then run the original and revised step 5 in separate scopes. Keep warnings. Place each arm’s resulting RDS files in a separate input folder, arch or matched, before scoring.

* In a fresh sandbox run `Rscript --vanilla score.R arch` and separately `Rscript --vanilla score.R matched`. The latter requires all 30 files to trigger the joint adjustment. Retain the 602,700-row matrix.tsv locally beside the other matched outputs. Each job writes to /out by default.
* With the archive KICH input and arch/KICH.rds, `Rscript --vanilla direct.R` runs the full public function and the explicit PC1 through PC20 version. Against their paired equivalents, both 20,090-value q vectors had maximum absolute difference zero and the global estimates were identical.
* Back in the Python directory with excluded.txt, run `python validate_joint.py matched older` on the two sets of scored TSVs. SciPy independently reproduced R’s two sets of 602,700 joint q values within 10⁻¹². Only the small summary and threshold files are included here. In the tissue files, NA in the published column means the gene is absent from the printed table.
