# The ID14 bars count 704 tumors. The trend tests a group of 396.

Díaz-Gay, dos Santos, Moody and colleagues, [Nature 643, 230–240 (2025)](https://doi.org/10.1038/s41586-025-09025-8), PMID 40267983. This is an independent check of the public release. The age association for the two colibactin-linked patterns survives.

## What moves

| Question | Evidence | Interpretation |
| --- | --- | --- |
| How common is ID18 under 50? | 40/97 versus 113/705 gives 2.57. The reciprocal adjusted odds ratio is 3.97. | Four describes adjusted odds. Standardized prevalence would need the fitted model. |
| What does the ID14 P value test? | Any signal in 704. Above the median in 396. | The code uses the second group for the test. Plot both definitions separately. |
| Is the SBS89 ratio 5.8? | 3/97 versus 6/705 gives 3.63. The inverse adjusted odds ratio is 3.86. | I could not match 5.8. P = 0.047 concerns a five-band trend. |
| What happens to a site with ten carriers? | All seven released filters drop the binary column. | Three additional tests at P = 1 would take the Table 54 BRAF q from 0.04187 to 0.05084. One at P = 0.001 takes it to 0.02243. These are hypothetical bounds for particular inputs. |
| Which ancestry adjustment was used? | The formulas for panels 7c–e and 8c–e contradict their filenames. ID14 trend P is 0.046 in one panel and 0.096 in the other. | A filename swap alone suffices. Both panels support the two principal age associations. |
| What about ID2? | In Table 12 all 802 MSS tumors have activity. The regression endpoint has 401 positives. In a separate comparison the script gives 230.99 by means, the printed result 273.68 by medians. | The median result holds. The release needs a different arithmetic operation to reproduce it. |

## What holds

A sample-key join recovers 169 tumors with either SBS88 or ID18, including 93 with both. The under-40 versus 70+ ratio is 3.34, compared with 3.15 for strictly over 70. The abstract uses the strict wording. Ages read from all 802 dots in Fig. 3d reconcile separately with all three sites in Fig. 3e. The 800 points in Fig. 4c also account for every signature-positive age. Ages at exactly 50 and 70 are checked in ages.txt. Each reported interval is an approximate 95% log-scale interval on unadjusted proportions. Small groups warrant caution.

The 3,912 adjusted values checked in tables.txt agree with the supplied P values. This verifies multiplicity arithmetic only. Table 20 reports nominal trends as specified. Pooled and within-type adjustments are sensitivity checks. The 11-country ecological regressions use points from Fig. 2. Individual regressions cannot be reconstructed from those means. The Fig. 4a sign tests check direction within the selected plotted tumors. They cannot establish calendar age at exposure.

The bacterial read definition in Methods uses eight of nineteen genes. The captions refer to half the island. Neither the amount of sequence covered nor the number changing labels can be inferred from a binary input. The hypothetical reclassifications in ages.txt only remove positives, one group at a time. They are sensitivity tests for a stricter gene-count rule. The figure and Methods need not even be nested if the figure refers to base coverage.

## Repeat independently

Read review.json for the checklist, manifest, exact source hashes, claim ratings and proposed wording. Obtain the typeset paper and publisher workbook listed there. Use the original PDFs, because print-to-PDF copies change vector coordinates. Public code comes from [Mutographs_CRC](https://github.com/AlexandrovLabPublications/Mutographs_CRC/tree/2d9ba2253652de8c117ed12fad0c63b2c46362a3). The Nature article and the reporting summary identify this repository. Its public README does not identify a historical execution environment. The 2025 release refers to local analysis files, including a version 16 workbook, recurrent variant columns and precomputed bacterial status. Data under EGAS00001003774 require authorized access.

The independent Python code needs the packages in environment.txt. Run from this review folder, replacing paths for the two inputs. These scripts produce only aggregate comparisons. The five sets of individual bar numerators and the Fig. 5 assignments are transcribed from the publication. The scripts check totals and derive comparisons. Read those labels independently when repeating the check.

```sh
python -I -X utf8 tables.py geo.xlsx
python -I -X utf8 ages.py geo.pdf
python -I -X utf8 countries.py geo.pdf geo.xlsx
python -I -X utf8 timing.py geo.pdf
git clone https://github.com/AlexandrovLabPublications/Mutographs_CRC.git
git -C Mutographs_CRC checkout --detach 2d9ba2253652de8c117ed12fad0c63b2c46362a3
python -I -X utf8 source_check.py Mutographs_CRC published
python -I -X utf8 source_check.py Mutographs_CRC aligned
python -I -X utf8 prepare.py Mutographs_CRC geo.xlsx sandbox
```

Compare each output with the corresponding text file. source_check.py inventories all 54 scripts as text and checks selected lines. It does not evaluate third-party code. prepare.py checks the source digests in published.txt, extracts only the relevant operations, and creates a fresh directory with two local R files. It uses sorted univariate counts without identifiers and synthetic controls. Keep this directory local. The separate Python checks do not rely on any R result.

Only run downloaded expressions after agreement and inspection, with an isolated runtime. For the two commands below, run from the Audit Academia repository root and replace SANDBOX_PATH with the generated directory. Use the pinned local image in environment.txt.

```sh
node tools/run-sandbox.mjs --dir SANDBOX_PATH --image rocker/r-base:4.5.2 -- Rscript --vanilla published.R
node tools/run-sandbox.mjs --dir SANDBOX_PATH --image rocker/r-base:4.5.2 -- Rscript --vanilla aligned.R
```

See r-published.txt, r-aligned.txt and fix.md. The tested expressions include the age recode, original hotspot filters, chart and median predicates, mean-ratio calculation and ancestry terms. The tests isolate these operations from data import and plotting wrappers. They do not re-fit the authors’ full adjusted models. No personal records, manuscript copies or third-party scripts are included. The upstream repository is unchanged.
