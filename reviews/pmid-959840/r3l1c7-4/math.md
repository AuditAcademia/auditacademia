# How much can a marker tell us?

## One band in all 27 tumors

[Table 1 on p. 68 and discussion on p. 69](https://courses.washington.edu/gs466/readings/gartler.pdf#page=2) give both the observations and the authors’ own two-cell alternative. The five tumor totals are 5, 5, 7, 4 and 6. Normal samples with both forms number 7 + 6 + 14 + 18 + 40 = 85. One other normal sample showed B only.

Suppose q is the chance that a single fibroid shows one detectable form, either A or B. Assume identical q and independent outcomes. The chance of all 27 showing one form each is q^27. This calculation ignores the A/B split, the selection of informative women and the normal tissue measurements. It addresses only that event.

| Assumption | q | Probability of the observed uniformity |
| --- | ---: | ---: |
| Two independent cells with equal chances of A and B | 0.50 | 0.00000000745 |
| Two adjacent cells, Linder and Gartler’s rounded estimate | 0.96 | 0.33214 |
| One founder, stable expression and perfect observation | 1 | 1 |

One founder under that idealization makes this event 3.01 times as likely as the specified adjacent pair. The data favor the one-cell account over this particular alternative, but hardly eliminate the pair. Any q above 0.05^(1/27) = 0.89498 puts the event above 5%. If q varies across women, use the product of the five woman-specific probabilities raised to their respective tumor counts under conditional independence. Shared conditions may also correlate outcomes. There are only five women.

## How a 5% decision can change

The [expanded series, Table I on p. 627](https://digicoll.lib.berkeley.edu/record/113155/files/math_s5_v4_article-39.pdf#page=3) includes the same five case IDs, tumor counts and A/B splits as the Science table. Do not add those 27 again. The expanded study involved 17 uteri, 206 ordinary muscle samples and 129 fibroids. Of 122 viable lesions separated from surrounding tissue, 53 showed A, 68 B and one both (case 41, in a uterus with an early pregnancy). Two other small lesions retained their periphery and five were grossly necrotic. Those seven fall outside the 122. The two small lesions with the periphery attached had weak second bands. The authors discuss vascular and adjacent tissue as possible sources and report finding no second form in repeated core samples from two large lesions.

On [p. 631](https://digicoll.lib.berkeley.edu/record/113155/files/math_s5_v4_article-39.pdf#page=7) the authors use a run of 121 to exclude two adjacent starters under their assumptions, including no selection. The reported 121 equals 53 + 68. There is also a mixed observation in that table, so I checked two different events. Let q be the probability a pair produces one detectable form. For 121 independent results, P(all single) = q^121. Across the full 122, P(at most one mixed) = q^122 + 122(1 − q)q^121. The latter treats case 41 as genuinely mixed for this calculation. If the second band came from vessels, it need not describe tumor cells. Neither assumption can be selected from the band alone.

### Count the edges before taking powers

Let L = ∛10,000 ≈ 21.54435. This is a continuous approximation. A cube of intact cells needs integer sides. The [script](origins.py) checks both formulas at 21 and 22. Use face neighbors only. A cube contains 3L²(L − 1) internal pairs and touches 6L² crossing pairs. Let d be the chance a crossing changes the marker. Assume both starters would remain detectable.

- **Pick a pair uniformly in the tissue.** A crossing belongs to two cubes. Give each cube half of each crossing. The crossing fraction is 3L² / (3L²(L − 1) + 3L²) = 1/L. Then q = 1 − d/L.
- **Pick a cube and count the pairs touching it.** Include all six faces in the denominator. The crossing fraction is 6L² / (3L²(L − 1) + 6L²) = 2/(L + 1). Then q = 1 − 2d/(L + 1).

| Rule | q | All 27 | All 121 | At most one mixed in 122 |
| --- | ---: | ---: | ---: | ---: |
| Printed rounded q | 0.960000 | 33.21% | 0.72% | 4.18% |
| Uniform pairs, every boundary switches type | 0.953584 | 27.71% | 0.32% | 2.10% |
| Uniform pairs, independent fair labels | 0.976792 | 53.05% | 5.84% | 22.22% |
| Pairs touching one cube, independent fair labels | 0.955643 | 29.38% | 0.41% | 2.63% |

The last row rounds to the published 0.96 even though half the neighboring blocks have matching labels. It fits one reading of the 1965 description. No derivation fixes their rule uniquely. The uniform result uses the unrounded q. Starting at 0.977 instead gives 53.35% for the 27. For 121, the 5% boundary occurs at q = 0.975546. With uniform starts this corresponds to d ≈ 0.527. A small change in d can move the result across the threshold.

Independent labels describe hypothetical blocks of cells. If we instead define patches by merging contiguous cells of the same form, adjacent patches must differ and their sizes change. A 50/50 overall split cannot settle the neighbor distribution. In fact the A/B ratios in the expanded series vary sharply between women. These are sensitivity calculations under independent outcomes and a common q. They are neither fitted probabilities for the women nor proof of two founders.

## Both colors in every woman

Each woman had at least one A-only and one B-only fibroid. That tells against a rule that always favors the same marker within a woman. Does it rule out a different winner in each lesion?

Condition on a single visible winner per lesion. Under independent fair A/B winners, the chance that each woman has at least one of each is the product of 1 − 2^(1−n) over n = 5, 5, 7, 4, 6. That gives **73.34%**. Alternatively, hold the observed totals fixed at 17 A and 10 B. Among C(27,17) = 8,436,285 equally weighted assignments, exactly 5,554,500 show both kinds in every woman, or **65.84%**. To reproduce this count, take the coefficient of x^17 in the product of ((1+x)^n − 1 − x^n) over the five women. The two removed terms represent all B and all A. These examples condition on dominance. Neither calculates the probability that dominance evolved, nor assumes any allele caused it.

## The gel, the small tumor and the normal culture

[Science p. 68](https://courses.washington.edu/gs466/readings/gartler.pdf#page=2) says a component below 5% could go undetected. The gel measures enzyme activity. In the [expanded account, p. 626](https://digicoll.lib.berkeley.edu/record/113155/files/math_s5_v4_article-39.pdf#page=2), calibration with known mixtures varied from run to run, with single-band categories beginning around 85–95% of the predominant type.

**Case 139.** [Am J Hum Genet, May 1965, Table 3 and p. 219](https://pmc.ncbi.nlm.nih.gov/articles/PMC1932600/) give 0.027 cm³ × 1,000 = 27 mm³. The gel category was approximately 10% A, 90% B, with 40% A in adjacent material. If tumor cells contributed only B and the admixture had the local 40% A signal, then 0.10 = 0.40 × f requires f = 0.25 of the signal from that admixture. This is approximate, with no measured f. The minor form could come from other tissues or from the tumor cells. This separate observation cannot be added as a 28th tumor in the Science series. In the expanded table case 139 falls under tumors studied with the periphery retained. Its small volume alone establishes no time sequence.

**The culture shift.** In the normal culture example the A:B odds rose from 40/60 to 80/20 over about 25 generations, a factor of six. If those odds kept increasing at the same pace, the B fraction at generation g would be 1 / (1 + (2/3) × 6^(g/25)). Assuming equal activity per cell, the value falls to 9.57% at generation 37 and first drops below 5% at generation 47. Science p. 69 says some tumors exceeded 10¹¹ cells. A population of 10¹¹ represents log₂(10¹¹) = 36.54 net doublings from one cell, or 35.54 from two. Turnover can make the number of actual generations larger. Neither the culture rate nor the extrapolation was measured in the fibroids.

### Why 37 and 47 answer different questions

From a single cell, 2³⁶ < 10¹¹ < 2³⁷. So 37 is a lower bound in **whole rounds** with at most one doubling per round. Perfect doubling gives the fastest history. The rounded count alone cannot establish zero deaths. From two cells the corresponding minimum is 36 rounds. A net doubling is not a count of individual mitoses along every surviving branch. The experiment supplied no clock linking a generation of the normal culture to a round of growth in a fibroid.

The 60% B, 40% A culture was already mixed. Its A-to-B odds changed. It would be impossible to give one founding cell that initial mixture. To illustrate the distinction, start instead with two A and three B cells. Suppose the average population multiplier per round is 2(1 − f), where f is the fraction of potential daughter cells lost overall. Independently impose the culture’s sixfold change in odds every 25 rounds. These are hypothetical aggregate trajectories.

    g = log(10¹¹ / 5) / log(2(1 − f))
    B(g) = 1 / (1 + (2/3) × 6^(g/25))

| Daughter loss f | Average multiplier | Interpolated rounds to 10¹¹ | B share |
| ---: | ---: | ---: | ---: |
| 10% | 1.8 | 40.35 | 7.68% |
| 20% | 1.6 | 50.47 | 3.87% |

In this example the crossing occurs at f ≈ 16.95%. It depends on the initial mixture, size goal and sustained odds change. This f is a fraction per hypothetical round. It is distinct from the ratio of two continuous rates below. No conversion is assumed. A shift in culture proportions alone cannot distinguish selection from random fluctuations or changes in enzyme expression.

## An alternative published alongside the expanded series

On [p. 630](https://digicoll.lib.berkeley.edu/record/113155/files/math_s5_v4_article-39.pdf#page=6) Linder and Gartler themselves discuss a later change in one of several founders, selective expansion and chance loss in a small population. [Bühler, pp. 635–636, theorem 2, equation 4](https://digicoll.lib.berkeley.edu/record/113156/files/math_s5_v4_article-40.pdf#page=2) shows how both founders can have the same birth and death rates. Begin with one A and one B. Assume two independent lineages, each growing on average, with death rate divided by birth rate r below one. Condition at a late time on the combined population reaching at least a fixed detectable size. For a detection fraction a between 0 and 1/2 the limiting probability of seeing both types is

    (1 − 2a) × (1 − r) / (1 + r).

The survival factor is easy to check. With extinction probability r for each independent lineage, the chance both survive given at least one survives is (1 − r)²/(1 − r²). Given both survive, their limiting relative share in this equal-rate model is uniform. The interval from a to 1 − a has width 1 − 2a.

| Death/birth ratio | Detection fraction | Both visible | Expected mixed among 122 | All 27 single if independent |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 10% | 80.00% | 97.60 | <0.001% |
| 0.50 | 10% | 26.67% | 32.53 | 0.023% |
| 0.95 | 5% | 2.31% | 2.82 | 53.24% |
| 0.95 | 10% | 2.05% | 2.50 | 57.14% |
| 0.95 | 15% | 1.79% | 2.19 | 61.32% |

With Bühler’s illustrative r = 0.95 and a = 0.10, the probability is 4/195. Under independent tumors the chance of at most one mixed in 122 is 28.36%. Neither turnover nor a universal cell-fraction detection threshold was established for these samples. This model starts with **different** markers. The neighboring-block model asks whether founders **already share** a marker. The two percentages answer different questions and should not be multiplied.

### Where the turnover argument changes

Compare the **same event** across models. The printed 0.96 gives 0.72% for all 121 single results, but 4.18% for at most one mixed among 122. Here we use the latter count, treating case 41 as mixed. The 122 include multiple lesions per woman. Independence and equal rates across them are simplifying assumptions.

Let p be the probability of seeing both forms in a single large surviving tumor under Bühler’s assumptions. Let X count mixed observations. For 122 independent tumors,

    p = (1 − 2a) × (1 − r)/(1 + r)
    P(X ≤ 1) = (1 − p)^122 + 122p(1 − p)^121
             = (1 − p)^121 × (1 + 121p).

| Death rate / birth rate r | At most one mixed at 5% detection | At 10% | At 15% |
| ---: | ---: | ---: | ---: |
| 0.50 | 6.74 × 10⁻¹⁶% | 1.67 × 10⁻¹³% | 3.19 × 10⁻¹¹% |
| 0.80 | 0.003807% | 0.01508% | 0.05789% |
| 0.90 | 1.8969% | 3.3451% | 5.8133% |
| 0.95 | 22.4910% | 28.3586% | 35.4437% |
| **r at which this probability reaches 5%** | **0.918378** | **0.908642** | **0.896267** |

There are two different percentages here. The gel threshold a represents minimum detectable share, which assumes equal enzyme activity per cell. The 5% probability cutoff is a choice for comparing model predictions with the observed count. With a = 0.05 and r = 0.80, for example, p = 0.10. The probability of at most one mixed observation is 0.90^121 × 13.1 = 0.000038073, or 0.003807%.

The tail probability decreases with p. Solving for a tail probability of 0.05 gives p* = 0.038292574264. Rearranging the first line gives r* = ((1 − 2a) − p*) / ((1 − 2a) + p*). The script brackets each boundary directly and checks the grid with exact fractions. At the 5% detection floor, a death rate exceeding about 91.84% of the birth rate clears this lower-tail threshold. This is a property of the assumptions, not a turnover estimate or a probability of two founders.

**What about still higher turnover?** Clearing one tail is insufficient to establish a fit. If the single mixed sample is genuine, an extreme rate ratio of 0.9999 at a = 0.05 gives only 0.55% probability of even one mixed sample. If the second band came from vessels, the event definition would change again.

### Did the tumors have that turnover?

For constant birth and death rates λ and μ, the expected net growth rate involves λ − μ. The ratio r = μ/λ cannot be recovered from the difference alone. In arbitrary common units, (1, 0.5) and (10, 9.5) have the same difference but ratios of 0.50 and 0.95. Changes in volume need not track cell number exactly either.

The later [serial MRI study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2604959/) followed 262 fibroids in 72 participants. The endpoint was volume. [Dixon et al.](https://pubmed.ncbi.nlm.nih.gov/12111201/) studied proliferation and apoptosis markers. [Bourlev et al.](https://pubmed.ncbi.nlm.nih.gov/12904692/) reported differences by region and menstrual phase. These later samples do not supply the historical lesions’ lifetime birth and death rates. The 0.95 example is an assumption. A measured low rate ratio would weigh against that particular equal-rate model, while leaving the separate same-marker and unequal-growth alternatives to test.

See [the executable calculations](origins.py) and [output](origins.txt).

## Seven adjacent cells can mean several things

The authors considered a cubic patch of about 10,000 cells and gave a probability below 5% for the run with seven starters. That statement needs the layout and a way to sample adjacent groups. Here is an independent sensitivity check. It is a model of an assumption, with no claim to have recovered the actual shapes in those women.

Tile space with cubes of side 21 or 22 cells (9,261 or 10,648 cells). Give each cube an independent fair A/B label. Assume every starter contributes detectably. Place a group at each possible offset within one cube, allowing it to extend into neighboring cubes. If it touches k distinct cubes, the probability of seeing just one form is 2^(1−k). Combine across offsets before taking the 27th power.

For a pair one step apart, 1/L of starts cross a boundary at side L. Thus q = 1 − 1/(2L) for uniform starts. Alternatively, counting every placement touching a particular cube gives groups spanning k cubes k times the weight, because any one of the k could be the reference cube. This gives q = L/(L+1) for pairs. At L = 22 the latter rounds to 0.96. The original paper does not specify every counting convention.

| Group at side 22 | Uniform starting site, all 27 | Count placements touching a particular cube, all 27 |
| --- | ---: | ---: |
| Two neighbors | 53.76% | 30.11% |
| Seven cells in a straight line | 1.91% | 0.15% |
| Seven cells in a 2 × 2 × 2 block with one corner missing | 15.20% | 2.52% |

For the compact group there are 9,261 placements touching one cube, 1,323 touching two, 63 touching four and one touching seven. With uniform starts q = (9,261 + 1,323/2 + 63/8 + 1/64) / 10,648 = 0.932606. For a line q = 1 − 3/22. The 5% conclusion can hold under one convention and fail under another. Neither layout is established by a homogenized tissue sample. Small real patches, variable clone sizes or unequal contribution can change these results.

## An independent unit check on the source

On p. 68 the prose gives a smallest fibroid volume of 38 mm³. Table 1 labels sizes in thousands of mm³. The smallest printed entries by woman convert to 100, 4, 3,300, 3 and 36 mm³. Case 6 gives 0.003 × 1,000 = 3 mm³. The largest table entry converts to 269,000 mm³, consistent with the rounded upper end in the text. The original measurements would resolve the lower limit. No enzyme count or power calculation here uses volume. This discrepancy belongs to the 1965 source.

## What does “nearly every case” mean?

Nowell p. 26 names three chromosome changes during progression of chronic granulocytic leukemia. [Levan and Mitelman, one of two works in reference 11](https://doi.org/10.1111/j.1601-5223.1975.tb01474.x), summarize 23 reported blast transformations. In the accessible passage, 16 had an extra Philadelphia chromosome, 10 an extra long arm of 17 and 8 an involvement of chromosome 8. Only one had none of those changes. A person could appear in several columns.

The broad union is 22/23. Seven of the eight chromosome 8 events were trisomies. One was a translocation. For the narrower list on p. 26 that leaves 21/23 to 22/23 (91.3–95.7%), depending on overlap of that single case with the other two categories. The phrase is defensible for those reports. The missing denominator is the number of all eligible cases from which they came. I could inspect the passage, not the full set of original case histories.

For perspective, [Ruff et al.](https://pubmed.ncbi.nlm.nih.gov/7621419/) reported new abnormalities in 52 of 75 transformed patients in a series of 125. Ascertainment and the definition differ. Subtracting one percentage from the other would not estimate a change over time.

## Which cells got into the count?

If a group comprises fraction f of a tissue and is w times as likely as the rest to yield a readable observation, its expected share among observations is fw / (fw + 1 − f). At f = 0.10 and w = 9 the share is 50%. This illustrates dependence on sampling. The paper supplies no ninefold estimate, and this example makes no correction to an actual karyotype.

Even with perfect sampling, two marker percentages may fit more than one history. Take the following hypothetical group of 100 cells, assuming the percentages are cell fractions and that markers are inherited without loss.

| Arrangement | A only | B only | Both | Neither | Total A | Total B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B arose within A | 15 | 0 | 40 | 45 | 55 | 40 |
| A and B in separate branches | 55 | 40 | 0 | 5 | 55 | 40 |

Joint observations in individual cells would distinguish these arrangements. A pair of marginal frequencies cannot. The example gives no estimate of the frequency of either history in human cancer.
