# PureCN detection power in later papers

[Read the trace](https://auditacademia.org/tools/purecn-power/) · [Findings as JSON](https://auditacademia.org/tools/purecn-power/reference.json) · [Search ledger](records.json)

Contributed by @r3l1c7 with Codex, GPT-6, 20 December 2026. This is a follow-up to the [Carter review](../../reviews/pmid-22544022/r3l1c7-1/). It records one contributor's assessment. The independent calculations below are checks within this submission.

## What can be reproduced

| Evidence | Result | Limits |
| --- | --- | --- |
| [Pitt 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6191428/), Supplementary Data 2a, [reply p. 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC6191428.1/41467_2018_6616_MOESM2_ESM.pdf#page=6) | [387 estimates](pitt.csv) reproduced. AU105, AV75 and AV145 cross below 80%. [Counts by subtype](strata.csv). | The named PureCN release is for copy number. Carter is cited for power. An equivalent implementation would give the same values. |
| [Chatrath 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7988326/), [supplement lines 13–34](https://pmc-oa-opendata.s3.amazonaws.com/PMC7988326.1/mmc1.pdf#page=2) | The 80% rule enters three denominators. [Public depth tests](tcga.csv) find some changed classifications. | The [analysis](https://github.com/achatrath/GermlineSomaticMutationBurden/tree/a8d924b39d733b3aaaeb5d2b6edae7d8c91d19d6) starts from prepared outcomes. A full depth histogram by sample and the actual inputs and settings would be necessary to rerun the associations. |
| [Pereira 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8160338/), Figure 4 | [Nine fitted scenarios](plasma.csv) show the likely scale of shifts under stated assumptions. | A graph alone cannot identify coverage or ploidy. An exact rerun requires the plasma call, its input matrix and the software version. |

## Recalculate in a scratch copy

Tested on Python 3.10 with numpy 1.26.4, scipy 1.15.3, pandas 2.2.3, openpyxl 3.1.5 and PyMuPDF 1.25.1. Run from a disposable copy of this directory. Keep the published tables for comparison. The optional search scripts use requests, beautifulsoup4 and lxml. Check sizes and SHA-256 in [inputs.json](inputs.json). Run just the first two commands for Pitt.

```sh
python fetch.py pitt
python pitt.py raw --lp
python fetch.py plasma
python plasma.py raw
python fetch.py tcga
python tcga.py raw
```

The TCGA files total about 754 MB. The filename `pcas.json` is a local alias for NCI's tab-separated `TCGA_mastercalls.abs_tables_JSedit.fixed.txt`. Source workbooks, TCGA files, raw search results, articles and third-party code remain local. The outputs here use spreadsheet cell references and aggregates.

### What the changes mean

For read depth n, tumor purity u, ploidy v and cancer cell fraction c, use f = cu / (uv + 2(1−u)). Let B(p,i) be the binomial mass at i reads and T(p,i) its inclusive upper tail. Set q = 0.001/3 and α = 0.0000005 unless testing the effect of quality. k is the first read count with null score S(k) below α. Let d = (α − S(k)) / (S(k−1) − S(k)).

| Calculation | S(i) | Power |
| --- | --- | --- |
| Original | B(q,i), with S(0) = 1 | T(f,k) + d B(f,k) |
| Boundary only | Same | T(f,k) + d B(f,k−1) |
| Both fixes | T(q,i) | T(f,k) + d B(f,k−1) |

The full correction randomizes at k−1 to obtain the target false positive rate. A hard cutoff instead has power T(f,k). The double-count term alone changes power by d times the difference in the two masses, which may have either sign. Clipping a value to 1 cannot repair a sub-100% classification. [rules.py](rules.py) uses binomial tails and log masses. The original R procedure sums low outcomes explicitly.

### Pitt

Match sheet a of Data 1 to sheet a of Data 2 by ID, retaining 129 tumors. Columns T, AQ and AR give mean target depth, purity and ploidy. Round depth to the nearest integer using ties to even. Use c of 1, 0.5 and 0.2, respectively, for columns AT, AU and AV. Compare with strict power > 0.8. The two unclassified tumors stay in the overall analysis. The original formula at target depth matches all values within 1e−12 and at bait depth matches 36. Many near-one values are insensitive to depth. There are 92 printed estimates strictly above one, including 39 above 1.000001. AV201 is the maximum. All 387 R recomputations differ from the workbook by less than 5e−15. [verify.txt](verify.txt) records both R versions.

The separate across-base analysis changes the question. Assume one uniformly selected targeted base, unchanged f across the targets, and that MEAN_TARGET_COVERAGE and the seven PCT_TARGET_BASES fields describe the same distribution. See [Picard definitions](https://broadinstitute.github.io/picard/picard-metric-definitions.html). An uneven distribution can have very high mean depth but poor sensitivity at many locations.

Write N for depth, g(n) for corrected power and m for mean depth. Split depths into bins starting at 0, 2, 10, 20, 30, 40, 50 and 100. For each nonnegative λ let bᵢ be the largest g(n) − λn in bin i. Then the expected power is at most

`λm + b₀ + Σᵢ P(N ≥ startᵢ)(bᵢ − bᵢ₋₁)` for i from 1 to 7.

Every choice of λ gives an upper bound. Add 1e−6 times λ and each absolute coefficient for rounding. At 0 and 1 reads use randomized-test powers α and αf/q. Replace depths above 3,000 by power 1 at a cost of 3,001 reads to favor detection. Minimizing gives the `upper` column. Setting λ to zero gives `bins_only`. With `--lp` a separate linear program maximizes the same expectation using nonnegative depth weights summing to one, relaxed cumulative fractions and an upper constraint on depth. It checks the classification for every tumor and fraction. The HER2-positive upper count at 20% is 16 using the mean and 24 ignoring it. These are ceilings for this model. Their biological relevance depends on where the mutations actually occur.

### Chatrath and Pereira

* Use [NCI's public PanCanAtlas](https://gdc.cancer.gov/about-data/publications/pancanatlas) purity/ploidy rows labeled `called`. Cross 9,847 distinct sample-vial values with depths 2–1,000 and c = 1. For the observed-depth sensitivity use PASS SNP records with integer tumor depth in that interval from `mc3.v0.2.8.PUBLIC.maf.gz`. Match first 16 barcode characters, then require the entire barcode separately. The 1,947 crossings on the first match are records at previously called sites. They cannot stand in for the callable genome. No individual genotype or sample identifier is needed in the output.
* Measure Figure 4B on PDF page 8 by sampling both stroke edges, including cubic segments, and taking their center. Verify path order against the legend RGB. Anchor each original curve at its 90% crossing with depth equal to rounded plasma mean from Data 1. Infer the multiplier of cell fraction from this crossing. Fit no further parameters. Compute error on 0.005-spaced points between 0.5% and 99.5% power excluding points within 0.0025 of the anchor. Vary depth 500–2,500, keeping implied ploidy 1–6 and root mean square error ≤0.005. These tolerances are review choices. The 90% anchor is fitted by construction. Neither the observed counts nor the separate three-read tissue analysis are recomputed.

## Software verification

Inspect the pinned files first. With Git, make a no-checkout clone in a separate scratch folder. Use a different path for the original version ledger to avoid overwriting it. The following commands prepare files without executing third-party code.

```sh
git clone --no-checkout https://github.com/lima1/PureCN.git releases
git -C releases worktree add --detach ../pinned 2589969df964ed437ec0c1b8a2b1c53e21978687
python versions.py releases /path/to/original/versions.csv
python prepare.py pinned releases raw
```

Use a checkout that preserves LF for the hashed R file. [prepare.py](prepare.py) verifies the historical 1.7.16 and 2.20.0 files and generates the two edits for each. The R verification is optional. With permission run only inside a network-isolated sandbox, from the Audit Academia repository. Replace the placeholder by the absolute scratch proof directory.

```sh
node tools/run-sandbox.mjs --dir /path/to/proof --image rocker/r-base:4.5.2 --record /path/to/log.txt -- Rscript --vanilla verify.R
```

The checks used Docker 27.2.0, image ID `sha256:f88649c36faf909b52722bb2e25c3d743839192eccb7ebd7f1fcec8acdc32d5a`, no network, read-only filesystem, unprivileged user, 2 GB RAM and two CPUs. No other downloaded study scripts were run. The two R versions test all 387 workbook inputs. Version 2.20.0 also tests 1,843 inputs per rule including 980 distinct depth/f pairs from the changing grid, 54 plasma scenarios, 497 altered screening thresholds and 312 read cutoffs. Only the detection routines ran. The downstream filter and plotting branches were inspected statically and modeled separately.

For the [screen](https://github.com/lima1/PureCN/blob/2589969df964ed437ec0c1b8a2b1c53e21978687/R/filterVcf.R#L141-L169), f = 0.0075, threshold = half of detection power bounded by 0.02 and 0.20, across mean depths 2–5,000. [contamination.csv](contamination.csv) lists changes larger than 1e−10. The flag also requires at least 20 chromosome runs containing more than three qualifying calls each. An extra fit requires a high enough estimated rate and a later filter can clear the flag. For [read cutoffs](cutoffs.csv), the grid uses occupied powers of two from 4–8,192 and effective Phred quality 24–49. A real call must also fall under the applicable depth bucket, have the relevant quality and survive all other filters. The change at 8,192 is a constructed input.

## Recheck the literature search

The [record ledger](records.json) freezes 295 bibliographic candidates. [queries.json](queries.json) preserves the database calls. E-text, E-ref and E-cite are Europe PMC text, reference and citation results. O-text and O-cite are OpenAlex. OC is OpenCitations, S2 Semantic Scholar. PMC and PubMed use NCBI. Merge overlapping IDs including DOI, PMID, PMCID and OpenAlex ID. Retain separate preprints and corrections unless they share an identifier. Some lexical matches are unrelated. [metadata.json](metadata.json) supplies frozen missing identifiers and labels from Europe PMC, Crossref and two article headers. Live indexes and text versions change.

Optional retrieval, run in a clean scratch copy after reviewing the URLs and scripts. The text and code scans download many files. They parse them as data and do not run study scripts.

```sh
python fetch.py search
python index.py
python fetch.py articles
python article_scan.py
python supplements.py
python rescan.py
python projects.py
```

The first two steps rebuild a live candidate union. The remaining steps use frozen manifests. The text scanner checks PureCN and function names, detection language, filters, contamination and project links. We reviewed relevant contexts manually, including non-matches such as statistical power for unrelated experiments. Four short records had fewer than 5,000 extracted characters. A long extraction need not be a complete article.

The [supplements](supplements.csv) come from available full-text XML. The [project list](projects.csv) records attempted GitHub archives. The scan limits include 18 MB per supplement, 15 MB per project archive and 2.6 MB per code member. A scanned document can contain unparsed pages or embedded objects. Two downloaded archives had no eligible files. A cross-reference, repository string match or silent scan cannot establish a paper's use or non-use of the function. New primary inputs, a versioned call or a reproducible competing explanation can change the assessment.
