# dNdScv fits the expected count twice in different forms

**Six default calls cross 0.05 on a separate cancer dataset. Two cross on the test specific to positive selection.** The package estimates the overall dN/dS ratio before either affected regression. The original 2017 gene list still needs its own replay.

## What the extra column does

The [2017 Methods, pp. e4–e5](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720395/) describe a count model with a log offset and chromatin components. For expectation x, the intended mean under this reading is x × exp(intercept + component terms). The [substitution](https://github.com/im3sanger/dndscv/blob/1d2bf0a03d39eadeead405b2b81028823ebe1ef2/R/dndscv.R#L618) and [indel](https://github.com/im3sanger/dndscv/blob/1d2bf0a03d39eadeead405b2b81028823ebe1ef2/R/dndscv.R#L779) formulas use a dot for all available predictors. R also includes x as a free linear predictor. The fitted mean gains a factor exp(beta × x) at fixed other coefficients. The sign can go either way. All coefficients and dispersion are refitted in the comparison.

In the four-row example both matrices have three fitted columns. Removing the raw predictor gives two, preserving the offsets. With 20 components the counts are 22 and 21 including the intercept. The same two terms appear at [lines 363 and 477 of the 2017 source](https://github.com/im3sanger/dndscv/blob/de674159d6422c672794b2304d06564806ae1549/R/dndscv.R#L363). Its warning handling differs. We tested the version in environment.txt. A deliberate extra predictor would still require documentation and calibration. This comparison does not establish that the alternative is better calibrated.

## How much changes in MC3?

Each of 33 projects tests 20,091 genes. The default combined test uses the joint substitution statistic and an upper-tail indel probability. We apply Benjamini–Hochberg within each project, then repeat separately on the overlapping pool. Project calls total 556 → 555, with 553 shared. The pool gives 178 → 177, with 177 shared. All tests use unrounded values and a strict cutoff below 0.05.

| Project | Gene | Default q before → after | Positive-only q before → after | Which change suffices for the default crossing? |
|---|---|---|---|---|
| Cholangiocarcinoma | ARID1A | 0.07434 → 0.04978 | 0.08880 → 0.05837 | Both together |
| Cholangiocarcinoma | MAGEA1 | 0.05969 → 0.04978 | 0.05969 → 0.05468 | Both together |
| Colon | MBD6 | 0.04902 → 0.05088 | 0.07028 → 0.07296 | Indels |
| Papillary kidney | KMT2C | 0.03287 → 0.07075 | 0.03287 → 0.07075 | Indels |
| Stomach | KMT2D | 0.03547 → 0.06298 | 0.03547 → 0.06508 | Indels |
| Pooled | MAX | 0.04965 → 0.05221 | 0.05702 → 0.05996 | Substitutions |

We checked the exclusion lists and exchanged the input probability vectors one at a time, repeating the entire adjustment each time. The one-sided positive combined test falls from 540 to 538 calls across the projects. All 152 pooled positive calls remain. No indel-only call crossed 0.05, even though indel probabilities drove three combined crossings.

**The largest missense change among the crossings is easy to miss.** Cholangiocarcinoma has 36 cases, five TTN missense events and zero synonymous events. Its fitted synonymous background goes from 0.0678 to 1.6550. The missense dN/dS estimate changes from 34.15 to 2.80 and the missense q-value from 0.04579 to 0.94242. Neither combined test calls TTN in this project. In melanoma TTN has 190 synonymous observations. There the fitted background changes from 1,128.48 to 273.17, while the missense estimate moves only from 1.321 to 1.332. MUC16 moves from 0.933 to 0.937. The observed count also enters the rate estimate. A large change in the background need not carry through to the final statistic.

**Fallbacks matter independently.** On a warning the later source refits without an intercept or components. Three substitution fits fall back in both runs (KICH, PCPG, THYM). Six indel fits fall back initially (ACC, KICH, MESO, SARC, TGCT, THYM). Removing the raw predictor restores 20 components and the intercept in MESO and SARC. Both had reached the alternation limit. Neither changes its default calls. The other four still fall back. Check the returned coefficient counts even if the progress message only prints dispersion.

## What about negative selection?

No project has a combined negative call under either fit. The pooled test returns MUC19 and TDRD15 in both runs. Both are among 924 genes with zero retained events. No negative call changes in the substitution-only or indel-only tests. The paper tested pooled missense depletion at 10% FDR. Our separate directional screen of missense p-values gives zero calls under either fit. It uses half the two-sided value below one and the complementary tail above one. This is a sensitivity check on MC3.

The raw MAF has 223 MUC19-labelled records. The 218 passing the three flags lie at chr12 positions 40,916,361–40,964,527. The file calls 140 intronic, 74 untranslated and four splice-site. The package uses ENSP00000476404 with coding span 40,815,099–40,879,348 on the same build. None of the input variants overlap its coding or splice intervals. For TDRD15 there are zero labels and zero overlaps. Assess transcript choice and callable bases per case before interpreting depletion. Filtering out all zero counts after seeing the data would itself select on the outcome.

## Which results can be cited?

These are threshold sensitivities in a public benchmark. Genes near a cutoff may change status without changing direction. The authors used different samples, filters, a combined multiple-testing family and restricted follow-up. In their Table S2, MAX has 0.08022352 in PANCANCER and 0.31979337 in Combined. The paper has no separate CHOL column. Its printed Combined column supports 179 genes. See the [paper review](https://auditacademia.org/reviews/pmid-29056346/r3l1c7-1/).

As a check on how much the family matters, applying one BH adjustment to all 683,094 MC3 gene-by-analysis tests gives 685 → 686 passing pairs and 276 → 278 distinct genes. The five crossings now involve GNAQ, CIITA, ZNF253, ATRX and VHL. This illustrative family includes overlapping data. It neither recreates the historical screen nor supplies a preferred answer.

## Reproduce the comparison

1. Use [NCI PanCanAtlas MC3 v0.2.8 PUBLIC](https://gdc.cancer.gov/about-data/publications/pancanatlas) as raw/mc3.v0.2.8.PUBLIC.maf.gz (MD5 639ad8f8386e98dacc22e439188aa8fa). Export [GDC cases](https://api.gdc.cancer.gov/cases?filters=%7B%22op%22%3A%22in%22%2C%22content%22%3A%7B%22field%22%3A%22project.program.name%22%2C%22value%22%3A%5B%22TCGA%22%5D%7D%7D&fields=submitter_id%2Cproject.project_id&format=TSV&size=20000) to raw/gdc_tcga_cases.tsv. All 11,428 TCGA case/project pairs matched the supplied mapping, whose extra columns were unused.
2. Install the pinned dndscv and dependencies in the sandbox image or in Rlibs. Put R/dndscv.R at dndscv.R alongside these scripts. Use unmodified source. Inspect all code before running. Run with public inputs, no network and write access only to working output. Stage files between runs in a new sandbox if necessary. Keep the patient tables and R objects local.
3. Run the following stages. The first four steps of dndscv are shared within a pair. Each regression branch gets a new scope. The script verifies that the supplied function body matches the installed one. It logs caught warnings, saves the one-sided results and reconstructs the default combined result in measure.R. The latter also checks the cutoff against the stable equivalent p = xy × (1 − log(xy)) for the two component probabilities x and y.

```sh
python3 prepare.py raw inputs
python3 labels.py raw/mc3.v0.2.8.PUBLIC.maf.gz
Rscript --vanilla minimal.R original
Rscript --vanilla minimal.R alternative
# Stage the input TSVs with the R scripts and make /out writable.
OUT=/out CACHE=yes Rscript --vanilla cohorts.R $(for f in TCGA-*.tsv; do basename "$f" .tsv; done)
OUT=/out Rscript --vanilla cohorts.R PANCAN
# Stage the resulting 34 RDS files beside the scripts in a fresh run.
Rscript --vanilla measure.R . /out
Rscript --vanilla validate.R TCGA-CHOL
Rscript --vanilla denominator.R
Rscript --vanilla span.R
Rscript --vanilla examples.R
```

The 3,600,963 raw rows include 2,907,335 PASS, 304,602 wga and 12,738 native_wga_mix. After 19 unmapped records and zero within-case duplicate removals, 3,224,656 variants from 10,182 cases enter the pooled run. One row with an NA is removed with no case loss. Mapping leaves 10,177, then 103 exceed the 3,000 limit, leaving 10,074 with annotations. A further 8,774 gene-level records exceed the per-case, per-gene limit. We retained the supplied treatment of adjacent variants and repeated sites across patients to isolate the code change. These can violate independence. No capture mask was supplied.

With the unmodified installed function and, separately, explicit PC1 through PC20 replacing the dots, validation in CHOL gives a maximum absolute difference of zero for both 20,091-element default q vectors relative to the paired calculation. The two full global fits are identical. In the supplied saved results, all 34 sets of seven paired call lists match this independent replay. All shared numeric columns checked in the pooled and melanoma gene tables match exactly. The supplied objects are unnecessary for reproduction.

Read summaryRows.tsv for counts, auditRows.tsv for every crossing, details.tsv for selected genes and single-change tests, slopes.tsv for coefficients, fallbacks and patients, global.tsv for the common upstream fit and across34.tsv for the different adjustment family. Suffix 0 means original and 1 means the two raw slopes removed. Empty slopes indicate fallback. The indel count used here is the package's site count.

## Additional controls

The simulated breast dataset loses EGFR (0.04785 → 0.05628) as the indel fit regains its covariates. The bladder example loses TRRAP (0.03392 → 0.05298) in a 584-gene list derived from observed annotations. This circularly selected panel tests software behavior only. Neither example enters the six MC3 crossings.

For the separate five-project sensitivity, add --pass-only to prepare.py, stage only the five BLCA, COAD, LUAD, SKCM and UCEC inputs in a fresh directory, repeat cohorts.R for those projects and run measure.R on their five results alone. The files with pass_ prefixes contain that run. The stricter filter gives one default crossing, FAT1 in UCEC (0.04861 → 0.05350). In the positive-only test FAT1, FFAR3 and SOX17 leave. These five projects overlap the main benchmark and are not additional independent replications.
