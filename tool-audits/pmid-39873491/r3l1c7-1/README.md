# A flat signal falls to 0.5175 in MAVEN’s optional smoothing filter

A local polynomial fit should preserve a constant. On an interior window with five points on each side, both public overloads returned 0.5174824 for a signal of 1. Changing the index on one side of the window restored 0.99999994. A pulse regained its symmetry and a linear ramp returned its center value. The same result occurred at three source revisions. She et al. name MAVEN on page 19 but do not specify this option or an exact build. The effect on their analysis remains unknown.

## How to check the arithmetic

Run `python -I moments.py` with standard Python. The calculation solves for the weights of a symmetric degree-four fit using exact fractions. The correct weights sum to 1 and annihilate powers one through four about the center. For half-widths 5 and 10, the sums with the old indexing are 74/143 and 26629/37145.

The [coefficient generator](https://github.com/eugenemel/maven_core/blob/a6b1b92f141e0882a02392303c79e71f5bf4488a/libmaven/savgol.cpp#L152) uses one-based storage. With n = 2h + 1, offset k is in slot ((n − k) mod n) + 1. For positive i the [reader](https://github.com/eugenemel/maven_core/blob/a6b1b92f141e0882a02392303c79e71f5bf4488a/libmaven/SavGolSmoother.cpp#L72) reads 2h − i. It needs 2h + 2 − i. For h = 5, the first slot on that side should be 11. It reads 9.

The proposed change in [index.diff](index.diff) tests that single difference. It leaves the edge policy alone. In particular, the current half-open window check also passes through the last complete window when the end index equals the length. This edge observation follows from the source and is separate from the interior test.

## Run the source check

Start at the repository root. Use Python 3, Node and a local Docker image of rocker/r-base:4.5.2. [get_sources.py](get_sources.py) downloads the three upstream files at each commit, checks the nine SHA-256 values in [hashes.txt](hashes.txt) and prepares an LF-only work folder. It requires a new directory. Inspect the files before running the sandbox.

```sh
python -I tool-audits/pmid-39873491/r3l1c7-1/get_sources.py
mkdir maven-check-output
node tools/run-sandbox.mjs --dir maven-check --out maven-check-output --image rocker/r-base:4.5.2 --timeout 200 -- bash compare.sh
```

The upstream MAVEN source is GPL-3.0. The compiler treats [test.cpp.txt](test.cpp.txt) as C++. For each half-width in [input.txt](input.txt) it uses 61 points numbered 0 to 60, with index 30 as the center. Signals are a constant of 1, a unit pulse at the center and a ramp rising by 1 per sample through 100. For each commit the original runs first, then the one-line change. Compare [control.txt](control.txt) and [environment.txt](environment.txt). The columns are half-width, constant by vector and pointer, pulse center, left and right neighbors, first constant point and ramp center. Last-place rounding can vary.

## How much can it matter on these files?

I checked the [version 2 archive](https://doi.org/10.6084/m9.figshare.27328287.v2) and replayed 21 general and eight tracer files with the supplied comparison drivers after adjusting local input paths. The six general exports reproduced byte for byte. The tracer exports reproduced their numerical fields. The following sensitivity checks use the 18 nonblank general files. The public release does not establish the settings of the original project.

Run `python -I bench.py` from this folder with NumPy and SciPy to regenerate [sensitivity.txt](sensitivity.txt) from [bench.tsv](bench.tsv). The first nine columns identify the build, test, tolerance, filter, half-width, workbook row, reference rule, channel and metric. The last 18 columns hold the exported measurements. [replay-manifest.txt](replay-manifest.txt) identifies the local drivers and replay exports by digest. The supplied comparison programs and local fork are outside this submission. The source check runs independently. Recalculation of the sensitivity summaries starts at the exported vectors. It does not regenerate the raw-file sweeps.

- **regular** uses upstream 0f8085f1c733f17c2db32d3b19f9b25d2f448d25, a later build. **smooth** replaces only the smoothing object in that build. At 20 ppm, the length of the change in each 18-sample area vector divided by the length of the corrected vector exceeded 10% in 62 of 66 rows at half-width 5 and 43 at 10. The median changes were 42.34% and 18.98%. All 66 Gaussian vectors were unchanged at 5, 10 and 20 ppm. Two unchanged zero vectors at 5 ppm have undefined relative changes.
- **center** changes only the mass center by one electron mass at mzMassCalculator.cpp line 1545 for this singly negative test. This is a diagnostic perturbation. At 5 ppm under Gaussian smoothing, 31 original sums were over 10% lower, 18 reference sums were over 10% lower and 31 rows lost a positive signal in at least one file. The union was 36 rows. It fell to two at 10 ppm and zero at 20 ppm. A tolerance-dependent difference does not tell us which individual assignments are correct.
- **ultimate** is the supplied local comparison fork. Agreement with it cannot validate the historical analysis. With internal sample scaling enabled before extraction, the regular build applies the factor during extraction and again on export. Across 467 positive pairs in 27 selected rows at 20 ppm the internal area divided by the externally scaled area ranged from 1.724138 to 2.564104. The first 3PG time readout changed from 10.9236 to 28.0092. This compares a per-sample observation with the exported time field. It does not establish a shift in the underlying peak or the stored group time.

## A separate problem in the comparison

At 5 ppm, 93 of 702 reference denominators were zero in the regular export, including 34 with positive numerators. In the local fork the counts were 23 and nine. The outside analysis filled undefined ratios with zero. For PEP on malate the third wild-type ratio was 155,706,528 divided by zero. Zero filling gives pooled P = 0.1756. Omitting that value leaves two versus three observations and gives pooled P = 0.00007761 and Welch P = 0.01255. Neither convention recovers the missing value. On pyruvate a zero numerator remains and the pooled P stays at 0.51517.

These are reviewer scenarios. See the [paper review](https://auditacademia.org/reviews/pmid-39873491/r3l1c7-1/) for tests using the published triplicates. Assigning a software effect to a figure would require matching the build, project, sample assignments, extraction settings and processing decisions to that figure.

## How exact were the reported matches?

The supplied outside comparison describes 57 exact tracer matches for the local fork. I reproduced 57 **rows with at least one near match**. The comparison tests relative error below 0.00001, accepts either of two filter widths for each observation, skips nonpositive reference entries and counts each metabolite and isotope combination once. Across the 104 comparable rows with positive entries, the fork gave the following results.

| Criterion for the exported values | Width 10 | Width 5 | Either width | Rows with any matching entry |
| --- | ---: | ---: | ---: | ---: |
| Relative error below 0.00001 | 179 | 109 | 194 of 559 | 57 of 104 |
| Equal after conversion to 32-bit floats | 160 | 91 | 174 of 559 | 49 of 104 |

One published value is 37909.39. The replay gives 37909.3945. This passes the tolerance and fails float32 equality. A printed decimal may itself have been rounded. The original internal bits cannot be recovered by this test. Searching across settings does not identify a single run.

Run `python -I tracer.py path/to/study.zip` with the [version 2 ZIP](https://ndownloader.figshare.com/files/51221831). Compare [tracer.txt](tracer.txt). [tracer.tsv](tracer.tsv) contains both builds’ exported Gaussian values for the compared positive entries at 10 ppm with abundance correction off. The Supplementary Figure 4 CSV supplies the reference column in its original sample order. The check follows the supplied comparison’s f2 mapping, including its use of the first occurrence of repeated labels and the 5-Dehydroquinate row for the combined label. This is a test of that comparison, separate from the paper’s own results.
