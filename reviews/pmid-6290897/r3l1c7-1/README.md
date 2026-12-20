# Eight comparisons agree. What did they measure?

[Tabin et al., Nature 300, 143–149 (1982)](https://doi.org/10.1038/300143a0) · [Seven-page scan](https://courses.washington.edu/gs466/readings/tabin.pdf) · [Review](https://auditacademia.org/reviews/pmid-6290897/r3l1c7-1/) · [Follow-up studies](trace.md)

**The strongest result survives.** In all eight pairs in Figure 5, the version carrying the relevant EJ region gave a large mean number of foci, or patches of abnormal growth. The other version scored zero. Each comparison was made in an established line of mouse cells. The last paragraph takes a further step when it suggests an important role in the growth of the patient's bladder cancer. The study had no series of samples showing when the change first appeared in that person.

## Three corrections to the reading of the paper

1. **Separate an abnormal colony from a tumor.** On p. 145 the authors report tumors from two selected EJ lines in five of five mice each. In a [follow-up by Land, Parada and Weinberg](https://courses.washington.edu/gs466/readings/land.pdf), early rat cells had a higher proportion of altered colonies than established rat cells. Using all starting cells as the denominator reverses that order, roughly 160–180 versus 480–600 altered colonies per million. Tumors per injection were 0/11 versus 6/6. Report the starting cells and the outcome each time. The two studies address different comparisons.
2. **Qualify the claim about expression.** Figures 1 and 2 show broadly comparable signals. The paper does not establish how small an expression difference could be ruled out. The [1988 expression result](https://pubmed.ncbi.nlm.nih.gov/3133569/) concerns a second change in a different part of the gene. It cannot be assigned to the coding change.
3. **Correct the printed percentage and document replication.** Page 147 says 55% coding. Figure 6 gives 111 of 330 positions, or 33.6%. The same page says several independent clones confirmed every result. Figure 5 lists one for row c2. The missing records could clarify replication. Neither problem removes the contrast in the other seven pairs.

## Recount the means before counting successes

[All 16 rows in eight pairs](results/pairs.csv) · [Omit each pair](results/omissions.csv) · [What the summaries bound](results/identification.csv)

The eight positive means are 910, 780, 720, 1,030, 1,070, 590, 730 and 800. Six occur in the second row of the pair and two in the first. Their mean is 828.75, their median is 790 and weighting the printed means by clone counts gives 825.83. These are descriptive averages across different comparisons. The gap from 1,070 down to 590 is 44.9% of the larger value. Measuring from 590 up to 1,070 gives 81.4%. There is no before-and-after experiment here.

| Comparisons retained | Pairs with the same direction | Mean of positive rows |
| --- | ---: | ---: |
| All | 8/8 | 828.75 |
| Exclude c, whose positive entry is 720 from one clone | 7/7 | 844.29 |
| Exclude each of a through h in turn | 7/7 in every case | 794.29–862.86 |

The 24 clones in the positive rows and 24 in the zero rows belong to one mapping exercise. Suppose reported means are exact, counts are nonnegative and there is no additional upper bound. Each positive row requires at least one positive observation. The same means could come from as few as 8 or as many as 24 positive clones out of those 24. Exact zero means would imply all zeros. Rounding could loosen that last bound. The printed means cannot recover clone-level variation. A sign test on eight independent coin tosses would assume a sampling scheme these related comparisons do not provide.

## Two 75% figures with different denominators

On p. 145, 75% of the selected EJ colonies looked transformed. The authors detected the introduced material in all transformed EJ colonies. How many of the others had it? With 100 illustrative colonies, there would be 75 positives plus anywhere from 0 to 25 other carriers. The proportion transformed among detected carriers could therefore be 75/100 to 75/75, assuming exact percentages and correct detection. The other 75% concerns detection in the **comparison** colonies, none of which looked transformed. It cannot fill the missing EJ count.

The [colony examples](results/colony_examples.csv) use invented denominators to show why this matters. If each arm had four independent colonies, 3/4 versus 0/4 gives two-sided Fisher P = 0.143. If each had eight, 6/8 versus 0/8 gives P = 0.007. Both fit the percentages. Neither is a P value for the paper.

For the mouse experiment the authors report zero tumors from the two comparison lines without stating the number of control mice. [Varying that missing number](results/mouse_sensitivity.csv) from 2 to 10 gives P = 0.0152 to 0.0000108 for 10/10 versus zero, assuming independent animals. Using the four selected lines as the units instead gives 2/2 versus 0/2 for any tumor, P = 0.333 under exchangeability. Selection, clustering and differing opportunity to observe an event make these illustrations unsuitable as definitive tests. The observed 10/10 remains worth reporting.

## A bound that survives the fragment-length discrepancy

The six displayed runs in Figure 6 on p. 148 contain 26 + 60 + 61 + 70 + 70 + 43 = 330 positions. Count the alternative at the same position once. The authors mark 37 amino acids, which take 111 positions. That leaves 26 upstream and 193 intronic. [All three fractions](results/allocation.csv) are 7.9%, 33.6% and 58.5%. The prose gives 10%, 55% and 35%. Swapping the last two labels would come close. An approximate fragment size could explain the 330 versus 350 difference. Even assigning all 20 additional positions to coding gives only 131/350 = 37.4%.

The [print-width check](results/print_lengths.csv) measures grouped characters independently of the manual count. Of 72 combinations of threshold, spacing and character width, 69 give 330 and three give 329. Those are repeated readings of one scan. They measure sensitivity to the reader's settings.

## How much can a photograph establish?

Figure 2b compares two selected lines on each side. The [81 print measurements](results/print_contrast.csv) use the same four bands with 27 window choices and three background conventions. The ratio of the combined EJ signals to the two comparison signals spans 0.912–0.966 against white, 0.906–1.001 against the negative lanes and 0.790–0.928 against the nearby area above each band. The foreground and reference windows are defined in [the script](print_check.py). The scan has streaks. These numbers describe darkness on the printed page. They supply neither a calibrated protein ratio nor independent repeats. The authors themselves distinguish steady-state levels from transcription rates.

## Reproduce the checks

Use a fresh working directory. Save the [university scan](https://courses.washington.edu/gs466/readings/tabin.pdf) as `tabin.pdf` and the [Kompier article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC2972209.1/PMC2972209.1.xml) under its original filename. The two short programs here were written for this review. Inspect them before use. No study program is required. Versions used here were SciPy 1.15.3, PyMuPDF 1.25.1 and NumPy 1.26.4.

```sh
python -I numbers.py PMC2972209.1.xml
python -I print_check.py tabin.pdf
```

[The arithmetic script](numbers.py) includes the manually transcribed summaries and reads Kompier Table 1 from XML. It checks every two-sided Fisher result against an integer enumeration with fixed margins. Intervals use equal-tailed exact binomial limits. The comparisons are exploratory, with no adjustment for multiple testing. [The source trail](trace.md) distinguishes full papers from abstract checks. File URLs and digests appear in [the review record](review.json). Repeating the checks in a clean directory with a second copy of the scan reproduced all 11 tables. The two PDFs rendered identically on every page. Identical images provide a check on transcription, with no additional biological observations.

## What this review could check

**Share with caveats.** Review of the printed comparisons is complete. Verification of the underlying observations is partial. The proposed changes concern wording in the [review](review.json). The article itself is unchanged. Counts below refer only to the specified groups of checks. They overlap. A zero means no defect was observed in that group.

### Reading the paper

| Category | Observed defects | Assessment |
| --- | --- | --- |
| Interactive navigation | N/A | This is a printed article. |
| Analytical clarity | 0 / 2 | The colony and mouse passages distinguish their groups. Missing totals limit reanalysis. |
| Interactive states | N/A | There are no interactive controls. |

### Evidence for the claims

| Category | Observed defects | Assessment |
| --- | --- | --- |
| Primary sources | 0 / 4 | Both figures and both outcome passages can be checked in the original. |
| Value accuracy | 1 / 2 | The coding percentage fails. The Figure 5 means are legible but individual counts are unavailable. |
| Figure and text | 2 / 2 | The confirmation statement conflicts with row c2. The printed percentages conflict with Figure 6. |
| Source detail | 3 / 4 | Missing items include colony group sizes, the control mouse count and individual clone scores. |
| Independent comparisons | 0 / 2 | T24 corroborates the molecular difference. The rat study changes the starting cells. Neither supplies a second EJ patient. |
| Data quality | 2 / 3 | Clone counts are listed. Missing denominators limit both the colony and mouse comparisons. |
| Conclusion support | 1 / 3 | Mapping holds up. Equality of expression exceeds the evidence. The qualified inference about the patient remains unresolved. |
