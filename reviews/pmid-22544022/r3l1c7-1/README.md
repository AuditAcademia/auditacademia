# How a four-read calculation reaches 117%

[Study](https://doi.org/10.1038/nbt.2203) · [Manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/) · [Review](https://auditacademia.org/reviews/pmid-22544022/r3l1c7-1/) · [Downstream trace](https://auditacademia.org/t/carter-2012.reuse.power/) · [Source and figure notes](trace.md)

**Seven inputs give probabilities above one.** The paper supplies the formula and the sample inputs. The percentages below are calculated here. The authors tabulated depths.

## Check one row without software

For MFH664, Supplementary File 1 line 1630, use four independent reads with the published fraction 0.89. The cutoff is three supporting reads. Under a binomial model the probabilities are

| Hits | Calculation | Probability |
|---|---|---|
| 4 | 0.89⁴ | 0.62742241 |
| 3 | 4 × 0.89³ × 0.11 | 0.31018636 |
| 2 | 6 × 0.89² × 0.11² | 0.05750646 |

Three or more already includes all of the second row. Equation 9 adds 0.75027794 times that row again, producing **1.170335**. If the goal is interpolation, multiply the two-hit row by that weight instead, giving **0.980755**. If the call requires at least three reads, the answer is simply **0.937609**. [All seven](results/impossible.csv) remain above one under the printed rule even when the displayed fraction is adjusted within the joint rounding constraints. For MFH664 the other rounded fields put the fraction just below the displayed center.

## Rerun

The [manifest](review.json) lists hashes, locations, access dates and missing material. Use the supplied article editions or matching public files. Preserve original input bytes. Download the Nature Biotechnology [supplementary files](https://www.nature.com/articles/nbt.2203) ending in `MOESM14_ESM.pdf`, `MOESM15_ESM.txt` and `MOESM16_ESM.txt`. Obtain the 34-page manuscript PDF and NIHMS368579 supplement DOCX from [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/). Give the local copies the names below. The last script also reads [PureCN 2.20.0](https://bioconductor.org/packages/3.24/bioc/src/contrib/PureCN_2.20.0.tar.gz) and the pinned [Power_calc.R](https://raw.githubusercontent.com/getzlab/ABSOLUTE/b68368ba53129bab39c01c03e246bbaf66f86885/v1.5/Power_calc.R) as data. Its outputs come from independent arithmetic. These six commands do not execute downloaded R code. The separate isolated tests of the actual functions are documented in [trace.md](trace.md#running-the-source-comparison).

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, pandas 2.2.3, PyMuPDF 1.25.1 and Pillow 12.0.0. Inspect the scripts before running. Work in a copy with a fresh output directory. Keep the scripts together and leave assertions enabled.

```sh
python power.py S1.txt out
python segments.py S1.txt S2.txt out
python independent.py S1.txt out
python figures.py manuscript.pdf supplement.pdf supplement.docx S1.txt out
python checks.py S1.txt out
python source_math.py PureCN_2.20.0.tar.gz Power_calc.R out
```

The first five commands are independent of the downstream code archives. Two complete local passes produced identical bytes for the 21 CSVs from these commands. Repeating the isolated runs also reproduced the 22nd CSV, [sandbox.csv](results/sandbox.csv). Minor floating-point differences across libraries are possible. The output names match [results](results/). Line numbers count the header as line one. The derived numbers do not replace the original data.

## The decision rule

Let T(n,u,j) be the chance of **at least** j successes in n binomial trials with probability u. Let B(n,u,j) be the chance of exactly j. The error probability for one particular incorrect base is q = 0.001/3. Set A = 5 × 10⁻⁷. Choose the smallest k with T(n,q,k) ≤ A. Using a strict inequality gives the same studied cutoffs. For the published interpolation weight,

```text
d = [A − T(n,q,k)] / [T(n,q,k−1) − T(n,q,k)]
  = [A − T(n,q,k)] / B(n,q,k−1)

Hard call      T(n,f,k)
Printed        T(n,f,k) + d B(n,f,k)
Interpolated   T(n,f,k) + d B(n,f,k−1)
```

The last expression calls all counts at or above k and a fraction d of those one below. At f = q this gives size A by substitution. It is a mathematical way of smoothing the discrete threshold. It does not imply a historical caller randomized decisions. The difference between the two fractional expressions can have **either sign**. At 50 reads and f = 0.10 they give 87.56% and 84.61%. At f = 0.06 they give 47.33% and 51.34%. Truncating at 100% would leave errors below one.

## How the table was tested

For purity p, ploidy t and cancer DNA fraction r, the model at a locus of mean copy number gives f = 1/(g + t), g = 2/p − 2 and r = tf = 1 − gf. Treat all four displayed quantities as rounded to hundredths even where trailing zeros disappear. Intersect their rounding intervals with physical bounds. Subscripts L and H denote the low and high ends, including the reversal when converting p to g.

```text
max(fL, rL/tH, (1−rH)/gH, 1/(gH+tH)) ≤ f
min(fH, rH/tL, (1−rL)/gL, 1/(gL+tL)) ≥ f
```

Omit the upper ratio constraint if gL = 0. These bounds follow by requiring the three intervals for r, namely its reported interval, [tL f, tH f] and [1−gH f, 1−gL f], to overlap. We require **positive width** when intersecting with the first-depth interval. No reported match requires a special tie convention.

For each depth through 400, [power.py](power.py) finds the first f reaching 0.8 by bisection. For the printed expression and k ≤ n, the derivative inside (0,1) has the sign of k(1+d) − (k+dn)f. Any decline toward the right endpoint stays above the target because the endpoint is at least one. We evaluate both endpoints and any interior maximum when checking impossible results. When k > n, only the boundary rule can reach the target, and only for sufficient weight on all successes.

Take the running minimum of the crossing fractions through n, denoted by h(n). First qualification at n requires f in [h(n), h(n−1)). This accounts for jumps in k. The [thresholds](results/thresholds.csv) are running minima. The [row comparison](results/first_crossings.csv) records whether the intersection exists.

| Rule | Specific error q | Limit A | Compatible | Exact from displayed p and t |
|---|---:|---:|---:|---:|
| Printed | 0.001/3 | 5 × 10⁻⁷ | 271 | 236 |
| Hard call | 0.001/3 | 5 × 10⁻⁷ | 612 | 588 |
| Interpolated | 0.001/3 | 5 × 10⁻⁷ | 432 | 392 |
| Change q after interpolation | 0.001 | 5 × 10⁻⁷ | 903 | 758 |
| Change A after interpolation | 0.001/3 | 10⁻⁷ | 611 | 586 |
| Change both | 0.001 | 10⁻⁷ | 2,420 | 2,112 |

[Summary](results/compatibility.csv) · [Examples](results/examples.csv) · [100-read subclonal calculation](results/subclonal.csv)

The 1,988 incompatibilities under corrected interpolation are all in the same direction. The table asks for more reads. Allowing the displayed f alone to vary would give 491 compatible rows. The narrower count of 432 uses all four fields.

**Why a different false-positive limit alone fails.** For each candidate f, first choose the randomized upper-tail threshold that would give exactly 80% under f. Evaluate that same rule under q to get its minimum null cost. A reported depth needs at least the cost at its largest feasible f. The preceding depth requires a limit below the cost at the smallest feasible f. As f exceeds q, the likelihood ratio increases with hit count. One can always ignore an extra read, so optimal randomized power cannot decrease with depth. These are necessary constraints on a common limit.

At q = 0.001/3, line 2085 needs A ≥ 3.686735 × 10⁻⁹ while line 1119 needs A below about 4.773296 × 10⁻¹⁰. At q = 0.001, the corresponding aggregate bounds span approximately 9.9231 × 10⁻⁸ to 1.00753 × 10⁻⁷. See [limiting rows](results/inverse.csv). The alternative is a fit to these records. Other models or a different historical input version could explain the depths.

**Constructive verification.** Take an interior f in each feasible intersection and an interior r in its three-way intersection. Then t = r/f and p = 2f/(1−r+2f). [These inputs](results/witnesses.csv) are constructed examples. [independent.py](independent.py) reads their p and t, reconstructs all fields with 55-digit decimal arithmetic and sums binomial terms recursively. It checks all 2,420 first crossings and 48,996 earlier positive depths without importing the main analysis, and recomputes the [seven exceptions](results/decimal.csv). This verifies compatibility of the examples, not uniqueness.

For pixel calibration, subgroup sensitivity, the MFH4 transformation, the NF1 and regression questions, and later software and literature, see [the evidence trace](trace.md).
