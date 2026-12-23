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
