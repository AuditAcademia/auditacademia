# Evidence trail for Carter et al. (2012)

[Start with the four-read example and rerun instructions](README.md) · [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/) · [Web trace](https://auditacademia.org/t/carter-2012.reuse.power/)

## Where the boundary term reappears

The journal PDF, Online Methods p. 13, Equation 9, and manuscript pp. 20–21 put the added mass at k. The accompanying coefficient interpolates between the null tails at k and k − 1. The rule for a strict call is also given separately. The [journal copy](https://bd.dbio.uevora.pt/Diferenciacao/ABSOLUTE.pdf) helps resolve the layout of the manuscript equation.

**PureCN.** [The source](https://github.com/lima1/PureCN/blob/00960df2dfe4d692a5f2445b295f9f362af58dd9/R/powerDetectSomatic.R#L22-L114) names Carter and reproduces the settings of Supplementary Figure 7b–c in its examples. The pinned file matches the power file in [Bioconductor 3.24, PureCN 2.20.0](https://bioconductor.org/packages/3.24/bioc/html/PureCN.html) byte for byte. We ran that file alone on valid inputs, including the seven purities and both coverage grids in its documentation. The two local changes were applied separately and together. Only the test copies changed.

| PureCN calculation | Four reads, f = 0.89 | Results over one in 2,639 | Changes across 80% vs original |
|---|---:|---:|---:|
| Unchanged | 1.170387 | 119 | 0 |
| Use the null tail only | 1.170335 | 117 | 0 |
| Change the boundary only | 0.980764 | 0 | 7 |
| Both changes | 0.980755 | 0 | 7 |

The count above one uses a buffer of 10⁻¹⁰. All 119 exceedances in the original occur among the 2,422 S7c demonstration inputs. The largest is about 100.77%. There are 217 S7b inputs. The ten additional controls in [case.csv](case.csv) are excluded from these counts. The seven documentation decisions all move **below** 80%. They occur at 330–331, 255–257, 136 and 88 reads in four different curves. They are unrelated to the seven individual Table 1 specimens. [Full R results](results/sandbox.csv) · [Independent grid summaries](results/documentation.csv) · [Independent controls](results/implementations.csv)

Three checks help locate the effects.

1. At five reads with f = 0.5, the two-hit and three-hit probabilities are identical. The original and boundary-only versions give 0.640708436. A unit test in `tests/testthat/test_calculatePowerDetectSomatic.R` expects 0.6407084. That example cannot distinguish the boundary terms.
2. The same test file checks power near 80% at 330 reads, f = 0.02. It moves from 0.800504 to 0.797711 with both changes, putting the first qualifying depth at 332.
3. The helper at lines 102–114 uses the chance of exactly m errors. At depth 442, the chance of **at least** five errors at q = 0.001/3 is 5.0099201 × 10⁻⁷. The original helper selects five. The tail cutoff requires six. This second difference comes from the later code. The paper defines a tail.

In the release, `R/plotAbs.R` around 577 uses predicted power for a plotted threshold. `R/filterVcf.R` around 156 uses it in a bounded calculation for a contamination comparison, and around 751 uses the count helper for binned depths. A change to a helper need not propagate through those conditions. These isolated examples establish no changed clinical classification, published variant call or patient outcome.

**ABSOLUTE.** The later public [v1.5 reference function](https://github.com/getzlab/ABSOLUTE/blob/b68368ba53129bab39c01c03e246bbaf66f86885/v1.5/Power_calc.R#L36-L48) identifies Carter 2012. R stores the zero-hit probability at index one. With this indexing its extra term is the mass for k − 1. We ran the unmodified `orig_PowerCalc` with q = 0.001/3 and A = 5 × 10⁻⁷. The maximum absolute difference from PureCN with both changes was 2.71 × 10⁻¹¹ across 2,649 inputs. The later file also has a different, skew-aware beta-binomial model. A [separate call site](https://github.com/getzlab/ABSOLUTE/blob/b68368ba53129bab39c01c03e246bbaf66f86885/v1.5/print_PP_call_table.R#L57-L66) passes 0.5 × 10⁻⁷ to the coverage search. It would be unsafe to use this repository as proof of the 2012 settings.

## Running the source comparison

After checking the [source hashes](review.json) and reading the two files, use [prepare.py](prepare.py) on local inputs. It reads a single tar member without unpacking the archive, isolates the named ABSOLUTE function unchanged and produces the original and three test variants. The [test patch](probe.diff) records the only three changed lines. It illustrates the changes at the tested inputs and defaults. It is not a general production fix for all supported error rates. The R driver uses valid numeric arguments and no remaining package dependencies.

Follow the repository’s downloaded-code protocol. The example below assumes the Audit Academia checkout as the working directory, a separate sibling scratch directory with the two pinned sources, and the six [earlier commands](README.md#rerun) already completed. Use the sandbox only with owner agreement. Mount only the newly prepared probe folder. See [the runtime record](environment.txt) for image ID, isolation flags and hashes. The container ran with no network, no writable host directory, an unprivileged user and a read-only file system apart from temporary memory. The driver prints the compared values to standard output.

```sh
r=reviews/pmid-22544022/r3l1c7-1
python "$r/prepare.py" ../scratch/PureCN_2.20.0.tar.gz ../scratch/Power_calc.R ../scratch/probe
for v in original tail boundary fixed
do
  node tools/run-sandbox.mjs --dir ../scratch/probe --image rocker/r-base:4.5.2 --record "../scratch/env-$v.txt" -- Rscript --vanilla compare.R "$v" > "../scratch/$v.out" || exit 1
done
python "$r/verify.py" ../scratch "$r/out"
```

The outputs of each version matched a second isolated run byte for byte. [verify.py](verify.py) compares every R result against independently calculated probabilities and verifies both grid counts and threshold decisions. The first ten rows of [sandbox.csv](results/sandbox.csv) pass f directly. Zero in the purity field there is a placeholder. The other rows pass purity, ploidy 2 and cell fraction 1 or 0.2 through the public function. For a historical rerun one would still need the versioned analysis, inputs and settings for each published result.

## Reading the pictures

[figures.py](figures.py) checks that the PDF supplement p. 8 and the DOCX embedded image for S7 have identical pixels. They are the same evidence. Coordinates are zero-based from the upper left.

- **S7c.** In the 1,098 by 746 image, depth 50 falls at x = 853.334. Zero and one are at y = 284 and 64.5. Interpolating ink centers across columns 853 and 854 gives [seven curve readings](results/curves.csv). At effective fraction 0.06 the graph gives 0.51392, corrected interpolation 0.51345 and Equation 9 as printed 0.47326. The largest residual under interpolation is 0.118 pixel at these selected points. Subpixel agreement is evidence of consistency at the drawing resolution.
- **S7d.** Fit a straight calibration to the 12 horizontal ticks. For each row measure the center of the rightmost spot and round to a read. The [14 maxima](results/depth_extremes.csv) match for 7 groups with the printed expression evaluated at displayed purity and ploidy, 14 with corrected interpolation at those inputs and zero with the table maxima. Imposing all four rounded fields leaves three endpoint discrepancies. In colorectal cancer the plotted value is about 118 while the reconstructed maximum spans 113–116. Lung adenocarcinoma gives 105 versus 101–104 and medulloblastoma 71 versus 69–70. A pixel or small input change matters near a boundary. The dot identities and inclusion list are unavailable.
- **Figure 6c.** In the manuscript p. 33 image, measure the zero-doubling band over a 230-pixel bar and subtract its fraction from one. All [14 comparisons](results/bars.csv) are within 0.32 percentage points. The reconstructed cohort reproduces every denominator and the bars. Other subsets might also agree.

## From 3,155 specimens to the plotted groups

[Flow](results/flow.csv) · [Figure 3](results/calls.csv) · [All groups](results/groups.csv) · [Segment reconciliation](results/reconcile.csv)

The text gives 2,445 older arrays, 680 TCGA inputs and 30 additional cell lines. The files give 2,445, 677 and 33. The TCGA ovarian count is 485 in Figure 3a and Table 1, versus 488 on manuscript p. 5. The inputs total 3,155 either way. Among the broad calls Figure 3b–c list 469 TCGA ovarian and 91 breast, while the table gives 470 and 90. These differences do not identify any swapped sample.

The six status labels partition Table 1. Excluding low purity (231), non-aneuploid (288) and non-clonal (217) yields 2,419 broad calls. These comprise 2,242 called, 103 high entropy and 74 high non-clonal. The extra numeric row SM-1244 is labeled low purity. Join ARRAY to Sample. The 219,538 segments represent 2,253 arrays, including 85 segments for SM-11YZ with no numerical fit. Of 2,420 numeric rows, 168 lack segments. The 2,252 matches contain 219,453 segments and split into 1,943 primary tumors and 309 cell lines.

Count a positive sample_WGD once. Of the primary tumors, 760/1,943 are positive. High entropy and high non-clonal together contribute 94/109, compared with 666/1,834 in status called. These strata may differ biologically. Restriction changes the sample as well as the result. In the breast group it takes 43/84 to 32/71. Colorectal remains just below half (49/100, 45/95) and glioblastoma stays at 20/168. No inference that the population rate is below half follows from 49/100.

Normalize the W-weighted sum of expected_A1 + expected_A2 by total W. The median absolute ploidy difference is 0.00341 and 2,218 of 2,252 are within 0.05. Lines 286, 287, 809, 903, 1131, 1407, 1554 and 2807 differ by more than one copy. Those eight persist under modal counts, physical length weights and twice the unnormalized weighted expected sum. The last has 175 segments and gives 2.583 against 5.14. Supplementary Figure 11 distinguishes ploidy estimators and discusses calibration. These are reconciliation questions. The data do not establish which estimate should replace the other.

## Why MFH4 remains ambiguous

Let p be purity, t average ploidy, a and b the two homolog counts and m the number carrying a variant. Put D = 2(1−p)+pt and L = 2(1−p)+p(a+b). Multiply t, a, b and m by s and set p′ = p/[s+(1−s)p]. Both denominators and the corresponding numerators acquire the same factor s/[s+(1−s)p]. This leaves pt/D, L/D, 2(1−p+pa)/D, the analogous signal for b, (1−p+pa)/L and pm/L unchanged wherever defined.

[Scale checks](results/scale.csv) verify doubling on all 219,453 linked segments. Among 996 linked positive profiles, MFH4 alone can halve **every modal homolog count** and retain integers. [Its 38 unordered states](results/mfh4.csv) are one (0,0), 28 (0,2) and nine (2,2). With s = 0.5, purity moves from 0.52 to 0.68421, ploidy from 2.35 to 1.175 and cancer DNA stays at 0.56004. The largest signal gap is below 4 × 10⁻¹⁶.

An existing two-copy mutation scaled to one copy retains its fraction. For a **new one-copy target in each model**, the fraction at an average locus changes from 0.23831 to 0.47663. With the alternative settings that changes the required reads from 22 to 8, or 17 to 8 under the stated settings with interpolation. Priors, learned chromosome patterns, mutation multiplicities and independent DNA content can distinguish fits. This exercise does not rerun the full model or disprove a doubling event. The authors discuss the ambiguity on pp. 17–18. [ASCAT Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2947907/) offers a separate validation example of near-half estimates.

## Checks that need the original analysis sets

- **S7f.** For ordinary simple regression with intercept, t² = (n−2)R²/(1−R²). At n = 214, R² rounding to 0.24 gives two-sided P around 1.26–5.18 × 10⁻¹⁴. The reported 2.7 × 10⁻¹³ is compatible with [193 to 202 observations](results/regression.csv) under the same rounding convention. The number of complete cases and regression details could settle this. The association is strong either way.
- **NF1.** If 15 events each represent a distinct tumor and all 214 are eligible, the counts are 13/93 and 2/121. Two-sided Fisher P = 0.000624 by probability ordering. The same numerator and a different second denominator of 97 to 109 can round to 0.002. An event-to-specimen map is required. A count of events does not give that map.
- **Timing.** Shared arm frequencies across groups do not uniquely date a change. A comparison with an independent-gain model addresses one alternative. Matched simulations with recurrent selection and independent lineage measurements could distinguish earlier and later changes. Leukocyte data bear on admixture. No microbial or inflammatory exposure history in these files identifies the cause of a tumor.

## What later authors used

[Van Loo and Campbell](https://pmc.ncbi.nlm.nih.gov/articles/PMC3428863/) discuss the mathematical ambiguity and the specimens resistant to inference. The [Broad account](https://www.broadinstitute.org/news/absolutely-new-view-cancer-genome) also describes choosing among plausible solutions.

[Zack et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3966983/) cite Carter at reference 29 and describe applying HAPSEG and ABSOLUTE to 4,870 cancers with calls in 3,847. [Berger et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5959730/) cite Carter for estimates used in copy-number analysis. Those paths use purity and ploidy. A claim that the detection error changed either study would require a different link and a rerun.

[Bielski et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6072608/) cite Carter at reference 5 but analyze 9,692 advanced cancer patients using FACETS 0.3.9. They report doubling in nearly 30%. Differences in cohort and method preclude direct comparison of rates. The broader finding of frequent genome doubling has independent support.
