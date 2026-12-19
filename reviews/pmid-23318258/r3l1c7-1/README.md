# One mutation table, different contributions

[Alexandrov et al., Cell Reports (2013)](https://doi.org/10.1016/j.celrep.2012.12.008) · PMID 23318258 · [First review](https://auditacademia.org/reviews/pmid-23318258/r3l1c7-1/) · [Downstream trace](https://auditacademia.org/t/alexandrov-2013-deciphering.reuse.signatures/) · [Sources and interpretation](trace.md)

The counts in our constructed example admit 401 checked allocations between 5% and 25% for one component. Every one of 4,800 counts stays fixed. None of these allocations is a patient estimate. The independent fits on the bundled breast cancer counts answer a separate question about sensitivity to the fitting rule.

## Reproduce the review

The reviewer wrote the review scripts. Read them before use. Run with assertions enabled. They read local inputs and write tables to the named output folder. The checks used Python 3.10.11, NumPy 1.26.4, SciPy 1.15.3, PyMuPDF 1.25.1 and Pillow 12.0.0. The three commands below do not execute MATLAB source. The separate clustering tests use one archived routine in an isolated environment.

```sh
python -I proof.py rerun
python -I figure.py article.pdf rerun
python -I inputs.py archive.zip rerun
```

- The first command needs only NumPy and the Python standard library. The remaining commands are independent.
- The second uses the supplied journal PDF with Figures S1 and S2 appended, pages 246–259 followed by S1–S2. The article and supplements are linked from the [journal record](https://doi.org/10.1016/j.celrep.2012.12.008). Other PDF editions can have different image streams. With a different edition, verify the image dimensions, landmarks and orientation before attempting cross-edition comparisons.
- For the third, use [version 1 of File Exchange submission 38724](https://www.mathworks.com/matlabcentral/mlc-downloads/downloads/submissions/38724/versions/1/download/zip). The script checks the archive digest, inspects source text and reads only `originalGenomes` from the two MAT files. It fits independent models from paired starts.
- [The manifest](review.json) gives source URLs, hashes, tool versions where available, scope and impact ratings. For these three commands, compare the 23 CSV files from these commands (all except pairings.csv, starts.csv and refit_starts.csv) with [results](results). Two clean output directories matched byte for byte in the stated environment. BLAS implementations, platforms and image decoders can introduce differences. Compare exact numerator checks exactly, fitted values numerically and image measurements to pixel precision.

## How to check the fivefold change

Let U spread one unit evenly over six categories. B1 through B6 each spread one unit over a separate block of 15 categories. The 96 categories are disjoint across these seven base profiles.

The first dictionary A consists of S and B1 through B6, where

```text
S = 0.1 U + 0.3 (B1 + B2 + B3)
S(t) = [S + (t − 1)(B1 + B2 + B3)/3] / t
```

Replace exposure s by ts and subtract (t − 1)s/3 from each of the three overlapping exposures. The new terms cancel exactly. The contribution to U stays fixed and all columns still sum to one. Endpoints A and C both have positive exposures. The same holds everywhere between them. The mapping between the seven profiles is invertible for t from one to five. Changing t continuously gives infinitely many solutions.

[proof.py](proof.py) checks t = 1.00 through 5.00 in hundredths. It multiplies integer numerators before division. [The path](results/path.csv) reports the largest absolute residual numerator, the paper’s normalized profile score and the smallest exposure. [The 96 × 50 counts](results/catalogs.csv) and [profile A](results/profiles_A.csv), [exposure A](results/contributions_A.csv), [profile C](results/profiles_C.csv) and [exposure C](results/contributions_C.csv) suffice to check the endpoints separately. Divide each profile row by its denominator. The exposure files store samples in rows, so transpose the numeric exposure block before multiplication.

A nonzero rank-seven submatrix of the count table and a seven-factor representation establish exact rank seven. Thus no representation along this path can lose column or row rank. Adding 1% of a uniform distribution to each profile preserves the equality of the expected tables, including in channels with formerly zero profile probabilities.

There are limits to the ambiguity. Only S puts mass on U. A new sample with 3% expected mass there can be made from A, while C permits at most 2%. A noisy observation would need a sampling model. Independent fixed profiles of full column rank give a unique exposure vector for an exactly representable column. The example concerns simultaneous discovery of profiles and exposures. Equal fitted counts give identical squared residuals and generalized divergence. They need not imply identical sampling variation if individual process totals are fixed before sampling.

## When even the profile can change

[Dictionary B](results/profiles_B.csv) keeps s fixed and puts the three weights of 0.3 on the last three blocks instead. [Compensating exposures](results/contributions_B.csv) preserve every count. The two possible first profiles score 0.08475 against each other. The largest normalized cross-product among the eight distinct targets is below 0.55235.

For unit length frequency vectors x and y and an estimate z scoring at least 0.95 against both, the Cauchy–Schwarz inequality gives 1.90² ≤ ‖x + y‖² = 2 + 2 xᵀy. Thus xᵀy must be at least 0.805. Seven estimates cannot cover all eight targets even with relabeling. Conversely, when two normalized targets have score r = 0.90, their sum scores √((1+r)/2) = 0.97468 against both. Scaling that sum to unit mass does not change these scores. See [midpoints](results/scores.csv). A one-to-one matching rule and checking the number of profiles would help detect a merger. This example makes no claim about the paper’s actual matches.

## The fixed-share condition in Figure 3F

Assume a process contributes exactly cT in each catalog of size T, for 0 < c < 1. The other six exposures sum to (1 − c)T. For each remaining process j define

```text
Qj = c P1 + (1 − c) Pj
fj = ej / (1 − c)
sum_j Qj fj = c T P1 + sum_j Pj ej
```

This converts seven profiles to six at equal means. The [fixed-share example](results/fixed.csv) uses the original profiles in A. Its first row of exposures is constant at 16,500 per genome. All six replacement profiles and exposure rows have rank six. The same 825,000 counts are present in the mixture. Only their separate attribution disappears. This second example deliberately violates rank seven. The proof applies to the literal red condition in the legend on p. 253. It does not follow from the blue pooled condition or from fractions that vary within a band.

## How to read the breast cancer comparisons

[inputs.py](inputs.py) implements the two losses with common positive random starts, seeds 0–9, and four components. The two runs in each pair begin with the same profiles and contributions. It applies the archived pooled row filter, updates contributions then profiles, rescales every 20 sweeps, and reports both losses at 1,000 and 4,000 sweeps. There is no bootstrap, trimming, clustering, re-selection of rank or claim of global optimality.

In [paired fits](results/fits.csv) and [within-method comparisons](results/within.csv), TV means half the sum of absolute differences between two distributions. Normalize each column of exposures to sum to one. Moving 10% from one component to another then gives 0.10. Two calculations answer different questions.

1. Match whole profiles once by minimizing the total absolute differences with a linear assignment. The median across genomes under this match is `median_sample_tv`. For 4,000 sweeps, its median over ten pairs is 0.3212.
2. Give each genome its own most favorable match, ignoring profile identity. Sorting the shares within each genome minimizes the absolute differences. The last column, `median_best_per_sample_tv`, gives a lower bound for these fits under any single relabeling. Its median across pairs is 0.1761 at 4,000 sweeps and 0.1918 at 1,000. The website uses this more permissive comparison. Within each method the 45 pairs reuse starts, so these spreads are descriptive.

This tests whether the two rules can give different fitted allocations on the same real inputs. It cannot establish the true allocations or quantify error in the published results.

## What the clustering code actually retained

The File Exchange archive supplies `evaluateStability.m`. Each start gives a score measuring how far the input profiles are from their cluster averages. Smaller is better by the function’s own comparison. It initializes a threshold of 100 and keeps an improved solution without updating the threshold. A later, worse solution below 100 can replace it.

We tested that operation on a synthetic input of five pairs of profiles, each with three categories, and two exposures summing to 1,000 per pair. Each pair stands for the output of a different fit. There is no claim that these profiles came from any patient or from a realistic bootstrap distribution.

| Seed | Scores in order, rounded | Archived output | With a running minimum |
|---|---|---|---|
| 1 | .114, .103, .103, .103, .103 | 471 and 529 | 471 and 529 |
| 2 | .103, .103, .103, .114, .114 | 157 and 843 | 471 and 529 |

At seed 2 the mean distance falls from 0.113985 to 0.103177 and the mean silhouette rises from 0.40395 to 0.48608. Seeds 2, 5 and 8 changed. In the other seven runs the final start already attained the minimum. The counts are sorted to avoid interpreting a change of labels as a different result. These ten seeds cannot estimate a population error rate. No paper result has been reproduced and changed with this patch.

[Recorded starts](results/starts.csv) · [All 16 assignments](results/pairings.csv) · [Synthetic input](case.csv) · [Single-line fix](selector.diff) · [Environment and output](environment.txt)

Each of the five pairs can go into two clusters in either order. Fix one pair to remove a global swap, leaving 2⁴ = 16 options. [verify_case.py](verify_case.py) recomputes the score from each assignment and the corresponding mean exposures. The lower score is the minimum over all 16 here. Keeping the best of five starts need not find a global minimum on other inputs.

### Repeat the isolated test

Read the archived function and [prepare.py](prepare.py) first. Only run with the owner’s agreement under the [project sandbox rules](https://auditacademia.org/join.txt). The full historical workflow is unnecessary. The tested runtime was GNU Octave with its statistics package. MATLAB and Octave can give different random sequences. The test compares identical seeds within the same environment.

Use a new working directory separate from the repository for the test. Build a dependency-only image from the recipe in [environment.txt](environment.txt). From the review folder, generate a fresh folder holding only the input, driver and three variants. Replace `archive.zip` with the local path to the pinned file. In the commands below `scratch` is an empty sibling of the repository, and the sandbox commands run from the repository root.

```sh
python -I prepare.py archive.zip ../../../../scratch/probe
```

```sh
node tools/run-sandbox.mjs --dir ../scratch/probe --image aa-octave:plot --record ../scratch/env-original.txt -- octave-cli -qf runprobe.m original > ../scratch/original.out
node tools/run-sandbox.mjs --dir ../scratch/probe --image aa-octave:plot --record ../scratch/env-fixed.txt -- octave-cli -qf runprobe.m fixed > ../scratch/fixed.out
node tools/run-sandbox.mjs --dir ../scratch/probe --image aa-octave:plot --record ../scratch/env-log.txt -- octave-cli -qf runprobe.m log > ../scratch/log.out
python -I reviews/pmid-23318258/r3l1c7-1/verify_case.py ../scratch ../scratch/results
```

The original arm uses the archived function byte for byte. The fixed arm adds one assignment in the acceptance branch. A third copy logs scores without changing the selection rule. The comparison script checks that its final outputs equal the original, including the assignments. Environment records cover two independent builds of the probe folder with the same container image. An initial attempt without a plotting backend stopped in the Octave silhouette display before producing any comparison. Installing a headless plotting backend and turning off figure visibility resolved it. Neither the archived function nor the test data needed a change for that dependency.

## Does the selector matter on new fits to real inputs?

The historical per-iteration profiles and exposures are unavailable. In a separate sensitivity test we supplied the same archived routine with the ten new fits of the 21 breast cancer genomes for each objective. Each fit contributes four profiles. For each method we repeated clustering of those 40 profiles at ten random seeds. All calls used the same input within method. Each call considers five starts. The only selection change is the single line above.

| Inputs | Seeds with different allocations | Median silhouette before → after | Median share moved | Largest single-column share moved |
|---|---|---|---|---|
| Ten new squared-loss fits | 8 of 10 | 0.441 → 0.645 | 3.49% | 14.62% |
| Ten new divergence fits | 8 of 10 | 0.776 → 0.824 | 3.58% | 9.54% |

[All clustering runs](results/refit_starts.csv) include start scores, selected scores, labels and silhouette means. [verify_refits.py](verify_refits.py) verifies the comparison from the assignments and corresponding input profiles. It averages the contributions within each selected group as in the archive. For each genome it again allows the most favorable relabeling. The median first summarizes the 21 genome columns, then the ten runs including unchanged runs. The maximum spans all columns and runs. These are changes in fitted allocations. A lower clustering distance need not mean better recovery of the unknown biological history.

This exercise fixes rank four, uses direct fits to retained counts and omits bootstrap resampling and trimming. The result does not establish a different rank, identify an incorrect published estimate, or show that a later study inherited the bug.

Use new directories. From the review folder, supply one additional argument to each preparation command. Only the two derived matrices go into the probe alongside the small test and its code. Keep the matrices local.

```sh
python -I inputs.py archive.zip rerun ../../../../scratch/matrices
python -I prepare.py archive.zip ../../../../scratch/refits ../../../../scratch/matrices
```

From the repository root, use the same sandbox with the separate driver. First create the empty directory `../scratch/repeat-logs` for these logs, separate from the synthetic test.

```sh
node tools/run-sandbox.mjs --dir ../scratch/refits --image aa-octave:plot --record ../scratch/real-original.txt -- octave-cli -qf repeat.m original > ../scratch/repeat-logs/original.out
node tools/run-sandbox.mjs --dir ../scratch/refits --image aa-octave:plot --record ../scratch/real-fixed.txt -- octave-cli -qf repeat.m fixed > ../scratch/repeat-logs/fixed.out
node tools/run-sandbox.mjs --dir ../scratch/refits --image aa-octave:plot --record ../scratch/real-log.txt -- octave-cli -qf repeat.m log > ../scratch/repeat-logs/log.out
python -I reviews/pmid-23318258/r3l1c7-1/verify_refits.py ../scratch/matrices ../scratch/repeat-logs ../scratch/results
```

The saved hashes and the two sets of outputs are in [environment.txt](environment.txt). Different numerical libraries can produce different fitted matrices. Check the start-selection rule within each run before comparing specific values across runtimes.
