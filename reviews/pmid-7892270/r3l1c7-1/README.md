# Can the two lamp results explain the simulated sunlight column?

The sharpest difference in [Drobetsky, Turcotte and Châteauneuf (1995)](https://pmc.ncbi.nlm.nih.gov/articles/PMC42481/) is easy to see without a test. Two adjacent Cs changed to Ts in **9 of 36** mutants under simulated sunlight. Under the individual lamps the figures were **3 of 54** and **4 of 74**. No weighted average of 5.56% and 5.41% reaches 25%.

That comparison supports the authors’ warning about using a single lamp as a stand-in for sunlight. It also makes it hard to work backward from the table to say how many mutations came from each component. The paper did not fit a linear mixture. This is a check of what a reader could infer from the columns.

## Start with what entered the table

The unit is a recovered hamster ovary cell mutant selected for loss of function at one gene, APRT. A double change can count as **one** mutant. Cells with damage that was repaired, changes elsewhere or changes that left the gene functional do not supply the denominator.

| Collection | Mutants | Single T→G | Single C→T | Double CC→TT |
|---|---:|---:|---:|---:|
| Earlier spontaneous series | 86 | 2 | 22 | 0 |
| UVC | 59 | 3 | 33 | 3 |
| UVB | 74 | 7 | 49 | 4 |
| UVA | 54 | 20 | 12 | 3 |
| Simulated sunlight | 36 | 9 | 13 | 9 |

These are selected columns from [Table 1](results/table1.csv), p. 2351. The subset CC→TT sits inside the tandem row. Counting that subset again would inflate four totals. With it counted once, each column adds up. Of 65 percentages, 62 follow ordinary nearest-integer rounding. UVC has 33/59 = 55.93% and 5/59 = 8.47% where the table shows 57% and 9%. For UVA, 3/54 = 5.56% appears as 5%. All 13 UVC entries would round as printed using 58. That clue does not establish why the denominator differs. [Nearby denominators](results/rounding.csv)

## Is the effect real within this assay?

Yes. The single T→G share is 37.04% under UVA and 9.46% under UVB. The absolute gap is 27.58 percentage points. The share ratio is 3.92. A two-sided Fisher test gives P = 0.000313. The exact 95% binomial interval for 20/54 is 24.3–51.3%, conditional on independent sampling.

The [three comparisons](results/multiplicity_lab.csv) emphasized on p. 2352 also hold up.

| Simulated sunlight vs UVB | Counts | Two-sided Fisher P | Holm P across these three |
|---|---|---:|---:|
| C→T | 13/36 vs 49/74 | 0.00399 | 0.01196 |
| CC→TT | 9/36 vs 4/74 | 0.00872 | 0.01744 |
| T→G | 9/36 vs 7/74 | 0.04300 | 0.04300 |

The last result is sensitive to one classification. Replacing 9 with 8 gives P = 0.0808. Replacing 7 with 8 gives P = 0.0887. These are stress tests. There is no identified miscoded record. The adjustment covers only the named family. The tests below are exploratory and assume that the reported clonal independence adequately describes sampling. [All contrasts](results/lab_tests.csv)

A mixture matching T→G alone would require 56.35% weight on the UVA column. Matching C→T alone gives 68.43%. For CC→TT, solving the same equation gives a weight of 130.5 where a fraction between zero and one is required. The two lamp shares are so close that this third weight is numerically unstable. The useful observation is simply that 25% lies above both. [Mixture calculations](results/mixtures.csv)

Could sampling explain that last observation? For the directional question of whether the simulated sunlight share exceeds **both** individual shares, compare each separately with a one-sided Fisher test. Under the null, at least one of those comparisons has no increase. Require both tests to pass and take the larger P, max(0.00998, 0.00477) = 0.00998. This is a nominal check chosen after reading the table. The historical collections, spectral cutoffs, selection and sampling differ. None of these calculations establishes synergy or identifies a physical mechanism. [Calculation](results/convex_test.csv)

## How 37% becomes 50%

Let b be the fraction of the UVA collection arising spontaneously. Subtract its expected contribution and divide by the remaining fraction.

`(20/54 − b × 2/86) / (1 − b)`

For b of 20%, 25% and 30%, the answers are 45.71%, 48.61% and 51.91%. Exactly 50% requires 27.19%. So the abstract’s estimate is plausible under the assumption on pp. 2351–2352. The historical rate and the fraction attributable to background are both uncertain. [Background adjustment](results/adjustment.csv)

The denominator matters again for yield. The authors report overall mutant frequencies of 3–5 times background for UVA and 20–30 times for UVB. With a common baseline, the implied T→G yield ratio per survivor at the midpoints is `(20/54)/(7/74) × 4/25 = 0.626`. The corners span 0.392–0.979 before sampling uncertainty. Even holding both midpoints fixed, the approximate log-scale 95% interval from the two shares alone spans 0.285–1.375. The data cannot settle which yielded more T→G mutants per survivor.

For G→T, 2/54 versus 11/86 looks like a lower share, yet multiplying by 3–5 gives 0.87–1.45 times the spontaneous yield. The paper’s rough 50,000-fold UVB/UVA comparison per unit of incident energy also depends on definitions. Multiplying the reported 5,000-fold energy contrast by the ratio of total fold changes gives 20,000–50,000. Subtracting a common background from both first gives 23,750–72,500. These are illustrative calculations at the reported conditions. The missing UVA response curve precludes an estimate of a general slope. [All nine scenarios](results/yield.csv)

## What happens without the hotspot?

Read p. 2352, Figure 2, exon 2, positions 238–246. The legend says that the displayed portions cover 80% of the **coding sequence**. Boxes join changes in one event. A repeated letter can occupy a compressed stack. There is no complete mutant-by-position key.

I read five and six unboxed purple G marks at the two adjacent T positions 243 and 244. Three other unboxed changes and one boxed pair bring the count touching those two positions to 15 mutants. One more G is in the box. Another high mark is near the right boundary. Counting a G in a double as a single would mix the Table 1 categories. I carry a second reading with 12 T→G among 16 as a sensitivity case. The working UVB tally at the pair is four T→G among five. For the full run I use 20 UVA and 33 UVB mutants. The UVB reading includes a compressed stack of 25 single transitions and three boxed pairs. The totals depend on reading the stacks, color and boundaries. They do not independently verify the paper’s aggregate 31% for this region.

| Removal and reading | UVA left | UVB left | Fisher P |
|---|---:|---:|---:|
| Positions 243–244, single changes | 9/39 | 3/69 | 0.00772 |
| Same pair, alternative allocation | 8/38 | 3/69 | 0.01550 |
| Entire run, single changes | 9/34 | 3/41 | 0.03040 |
| Entire run, alternative allocation | 8/34 | 3/41 | 0.05788 |

The direction survives. Declaring the finding gone depends on which marks count and where one draws a significance line. The [sensitivity grid](results/hotspot.csv) also varies each residual total by one. All of these deletions were chosen after seeing the map.

## Why the historical comparison matters

Table 1 puts 24 insertions, deletions or duplications among 86 spontaneous mutants. [Phear and colleagues](https://pubmed.ncbi.nlm.nih.gov/2585501/) describe 89 examined and three unresolved. [De Jong et al. (1988)](https://pmc.ncbi.nlm.nih.gov/articles/PMC280239/) Table 1 gives 1/30 under the same narrow grouping. The two baselines differ at P = 0.00388. Including the separate frameshift class gives 30/86 versus 2/30, P = 0.00207.

Against 0/54 after UVA, the two narrow comparisons give P = 0.00000310 and P = 0.357. If each recovered mutant independently has a 25% probability of coming from background, and only background produces this class, the chance of seeing zero is `(1 − 0.25 × 24/86)^54 = 2.01%`. Using 1/30 gives 63.64%. These use fixed baseline estimates. Neither establishes that amplification missed deletions. Culture history, selection, sequence recovery and sampling remain possible explanations. [Zero-count scenarios](results/background.csv)

## Reproduce the review

Read the scans first. Compare the transcription in [mutants.py](mutants.py) with the 1995 Table 1 and Figure 2, and the [isolate list](results/isolates.csv) with the 1987 Table 2. Run `python -I mutants.py` from an empty working directory containing that file. Tested with Python 3.10.11 and SciPy 1.15.3. The script enumerates fixed-margin tables, checks two-sided results against SciPy and writes eleven CSVs. Two runs matched byte for byte. That verifies repeatability of the arithmetic. It cannot verify a visual transcription. Use [the source trail](trace.md) to check the 1987 counts, 2003 reuse and the distinct human comparisons.

| Scope | What could be verified | What remains open |
|---|---|---|
| Table and tests | All five totals, 65 percentages and the three highlighted contrasts | Original statistical program and analysis plan |
| Figures and selection | Lamp definitions and the competing readings of the hotspot | Exact mutant ledger, failed calls and culture-level denominators |
| Interpretation | Distribution differences in this assay and reuse of the original map | Contribution of individual sources to a person’s tumor |
