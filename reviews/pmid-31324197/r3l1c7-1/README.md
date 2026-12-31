# Wu et al. 2019 · Figure 1 and the conclusions drawn from it

The first and fourth CD56/CD3 examples in [Figure 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC6642486/#Fig1) have the same pattern of scattered marks. Their labels describe different samples and give three different percentages. A figure assembly error could affect a picture while leaving the group calculations intact. The checks below test those calculations separately.

## Reproduce the checks

Use the original files linked and hashed in review.json. Place them in an input directory using these names.

| Manifest ID | Local name | What to inspect |
|---|---|---|
| paper | article.pdf | Page 5, Figure 1, including the lower plots in A and the top chart in B |
| figure | figure1.jpg | The journal’s second rendering of Figure 1 |
| s1 | s1.doc | All three tables in the original binary Word file |
| s2 | s2.pdf | All six subgroup plots |
| s3 | s3.pdf | Receptor expression graphs, inspected visually |

Tested on Python 3.10.11 with PyMuPDF 1.25.1, OpenCV 4.12.0, NumPy 1.26.4, SciPy 1.15.3 and olefile 0.47. A compatible fresh environment can use opencv-python-headless 4.11.0.86 with NumPy 1.26.4. The programs make no network requests. Work in a copy of the submission because the first two programs regenerate the tables beside the scripts.

```sh
python plots.py inputs
python stats.py inputs
python cites.py
```

For the full citation check, save the eight PubMed Central XML files linked by trace.tsv in the input directory as the numeric part of the PMCID plus .xml. For example, use 7611243.xml for PMC7611243. Run `python cites.py inputs`. Each file can be obtained from the Europe PMC fullTextXML endpoint or the PMC public archive. XML versions may change reference tags. Check the linked prose in context before interpreting the tag.

## A picture and its numbers

The PDF stores the dot pattern in a black ink layer without the printed percentages. The script decodes image object 88 on page 5. The upper plots show light scatter. The lower plots show CD56 and CD3 within the selected cells. The second column is patient blood. The fourth column is tumor tissue.

| Lower plot | Upper left | Upper right | Lower right | Remainder if exhaustive |
|---|---:|---:|---:|---:|
| Normal-B | 12.4 | 10.5 | 47.4 | 29.7 |
| Tumor | 11.1 | 12.3 | 50.3 | 26.3 |

The first three values are printed percentages. The last is 100 minus their sum. A fixed set of cells, weights and quadrant assignments would give a single set of percentages. The graphic may show a subset and dense points can overlap. No cell counts can be recovered by counting printed dots.

* **islands.tsv** compares every pair of lower plots. Use the four fixed integer crosshair locations in gates.tsv. Threshold ink at 128 on a 0–255 scale. Keep small connected components of 2–15 pixels away from the borders and crosshairs. Count mutually nearest centers within each distance using ordinary Euclidean pixel distance. At one pixel, 44 of the 47 isolated tumor marks match among 48 healthy blood marks. All five other pairs have zero or one match. At 0.75 and 1.5 pixels the count is 31 and 47 respectively. These settings are exploratory. The other pairs are internal controls, not a sampling distribution for a probability of misconduct.
* **pairs.tsv** masks labels, crosshairs and outer edges. For the continuous-image comparison only, search horizontal and vertical shifts from minus two to plus two pixels using squared error. The target pair needs no extra integer shift in the PDF. Squared Pearson correlation of intensity is 0.9530. Mean absolute difference is 5.37 intensity units. Subtract a Gaussian blur to focus on detail. Squared correlation is then 0.6798 versus at most 0.00038 in other pairs. The corresponding upper scatter pair gives 0.00635 on intensity. The JPG lower pair gives 0.9743 after a one-pixel horizontal adjustment. The two renderings are the same publication.
* **gates.tsv** also estimates line centers using intensity-weighted profiles. After aligning the integer references, the lower plot line centers still differ by about a quarter pixel horizontally and 0.14 vertically. Pixel-perfect identity and a precise zero displacement are stronger claims than these checks support.

## The group calculations

**Figure 1B.** In figure1b.tsv, the zero tick is at image row 1046.5 and 50 is at 822.5. A one-point change is 4.48 pixels. Horizontal center lines give about 13.84%, 17.75%, 2.79% and 4.24%. The last two groups are paired and original pairings are unavailable. The highest visible tumor symbol reaches roughly 11% even using the top edge.

For the separate blood comparison the legend specifies 35 and 52 people. Using bar half-heights of 31.5 and 44.75 pixels as standard deviations, the pooled variance is (34 × 31.5² + 51 × 44.75²) / 85. Divide a mean gap of 17.5 pixels by the square root of this variance times (1/35 + 1/52). The two-sided Student P is about 0.0485. The legend calls the bars standard errors. That reading gives about 0.773. The Methods say standard deviations. A sample of size n within a range R has a standard error at most R / (2 × sqrt(n − 1)). The visible blood ranges, including symbol margins, are too small for the drawn half-bars to be standard errors if all points appear. See bounds.tsv and sensitivity.tsv. The latter varies both means and both spreads by two pixels in 16 corner combinations. This is a reading sensitivity check, not a confidence interval or a recovery of the original P value. The prose threshold of 0.05 is possible. The three-star threshold of 0.001 does not reproduce under the checked interpretations.

**Additional file 2.** The caption on page 13 identifies tumor-infiltrating NK cells. Treat the horizontal lines as means and apply the group counts from Additional file 1. For each chart subtract each line’s image row from 1367.5, divide by 24 and weight by group size. The stage result is (17 × 20.3125 + 8 × 19.6042 + 24 × 18.6875 + 3 × 7.9792) / 52 = 18.74%. The six implied means span 18.74–19.55%. The maximum marker centers also differ, near 41% and 45%. See supplement.tsv. Scores above 40% cannot be recovered by reordering the main tumor chart. Different patients, different cell gates, incomplete groups or a labeling problem could account for this. The numbers alone cannot assign the supplement to blood.

**Additional file 1.** The program reads the original Word piece table and checks the two patient sex counts and the controls. Fisher, Pearson and continuity-corrected tests are in balance.tsv. The Fisher results change from 0.0076 to 0.8194. Neither count identifies the correct participants. If 42 and 80 are the extreme ages, these two alone force a sum of squared deviations of at least 38²/2. Divide by 51 and take the square root for the minimum sample standard deviation. A Welch age comparison treating the printed spreads as standard deviations comes near the published P but does not resolve the incompatible range.

**Survival.** Figures 6D and 7B show the high-staining groups below the low groups. Low versus high as the reference contrast could explain hazard ratios below one. The additional calculation in bounds.tsv is conditional on an ordinary unweighted binary Cox model with a log-Wald interval. Each death contributes at most 1/4 information. With standard error estimated from the printed log interval width divided by 3.92, the implied minimum event count is the ceiling of 4 divided by the squared standard error. Both limits fit within 103. These are conditional checks only. The estimator, numbers of deaths, censoring times and original analysis are unavailable. A log-rank test need not equal a Wald test.

## What changes downstream

The search on 30 December 2026 combined Europe PMC CITES:31324197_MED and PubMed cited-in links. There were 160 and 136 records with 134 in common, giving 162 IDs including three preprint IDs. These are database records, not independent confirmations. In screen.tsv a body_link of 1 indicates a reference linked from the body in the XML searched. The script matches the DOI, PMID or title fragment, then checks body cross-references. A zero includes unavailable text and missed formatting. Among 114 linked records we selected eight examples covering summaries and new studies. Selection was purposive and does not estimate a rate of errors.

[Reference 91 in Cózar](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611243/) discusses tumor secretion. Wu’s Figures 5G–I test signaling in NK cells after exposure. The direction matters even if the authors eventually replace both examples in Figure 1. The other seven entries in trace.tsv distinguish repeated explanations from new measurements. None of the eight passages used the three printed percentages in a new calculation.

The priority for a reply is the sample-to-file key, original flow cytometry files, saved gates, per-sample numerators and denominators and the table used for each graph. The cell line and animal records would resolve a separate set of questions. The review makes no finding about intent.
