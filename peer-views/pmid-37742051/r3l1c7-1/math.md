# How I checked the numbers

## Agreement ranges

I read Figure 3D on PDF page 7. Tool order is MutSignatures (M), MutationalPatterns (P), SigProfilerAssignment (A), Sigminer (S), SignatureToolsLib (T). I matched the triangles by tool pair before comparing their extrema.

| Pair | Jaccard | Kendall tau-b |
| --- | ---: | ---: |
| MP | .57 | .58 |
| MA | .38 | .22 |
| MS | .83 | .76 |
| MT | .69 | .48 |
| PA | .39 | .27 |
| PS | .59 | .59 |
| PT | .54 | .46 |
| AS | .41 | .18 |
| AT | .42 | .18 |
| ST | .76 | .49 |

The Results name PA as the weakest pair on both measures. In the figure MA has the smallest J and AS and AT tie for the smallest displayed tau. The Results minus figure gaps at the two ends are .07 and .03 for J and .17 and .07 for tau.

Could 17 exclusions explain that? With 2,780 − 17 = 2,763 scores held fixed, the new mean minus the retained mean equals 17/2,780 times the difference between the extra cases' mean and the retained mean. That is bounded by 17/2,780 for J and 34/2,780 for tau. Minima and maxima over the same ten pairs inherit the bound even if the extreme pair changes. Allowing another .01 for rounding both endpoints still falls short. Different weights, undefined values, altered fits or a different sample mask could escape this bound.

## The first reviewer's calculation and its limits

I checked all four sections of `wu_check.py` against `wu_check-output.txt`, `review.json` and the README. No arithmetic bug changed the SBS3 finding.

1. For Figure 4B on PDF page 8, I transcribed the bar heights and checked the pixel heights and dot positions. The script samples either side of each centerline to avoid connecting strokes. Reading bars as inclusive intersections, subtract counts already assigned to strict supersets, largest sets first. The five-way bar is 28. The four-way PTMS bar is 45, leaving 45 − 28 = 17 exactly PTMS. Across the 26 masks the exact counts for 2 through 5 callers are 11, 16, 23, 28. Panel C's boundaries 0, 17, 28, 44, 67, 95 give the same increments plus 17 singletons. That leaves 198 − 95 = 103 with no calls. Summing overlapping bars produces the panel B margins. Singleton identities cannot be recovered from panel C alone.
2. Unanimity is 28/95 = 29.47%. Disagreement is 67/95 = 70.53% among those called by any tool and 67/198 = 33.84% in the cohort. The reported one-decimal rates admit just 39 and 75 out of 198. The reviewer's 37.9/19.7 = 1.924 and the reconstructed 75/39 = 1.923 differ only through rounding. Table S4 has nine means below .30, with four repair labels (44.4%), three exposure labels (33.3%) and two unknown. The code lists the groupings. These are labels in a reference table.
3. The first script prints fixed ranges from the abstract and Results. The transcription is accurate. Its conclusion omits the figure comparison above. For SBS3, the ten Figure 4D values average .373. Table S4 gives .269476255. Results describe keeping cases called by both tools for 4D, whereas signature-wise Methods omit joint zeros and thus retain one-sided calls. Different inclusion rules are a plausible explanation. I would need unrounded activity pairs and inclusion masks to test it.
4. I checked all 96 data rows in each GRCh37 SBS matrix. The seven column counts match the reviewer's header counts of 67, 72, 78, 79, 86, 97 and 101 for v3 through v3.6. I sorted by channel and signature name. All 7,488 values of the released SP synthetic file match v3.2 and all 7,584 in the v3.3 file match v3.3 numerically. The 78 count appears under Results, evaluating assignment strategies. Table S2's maximum of 67 signatures observed does not measure the input width. The supplement explains why distinct reference sets were used. A broad v3 label is possible. No specific mix-up between fits follows from widths alone.

## Multiple comparisons and uncertainty

In Table S3, for rank i in increasing P order, the BH value is the minimum of 1 and all 10 × P(j)/j for j at least i. For instance 10 × .877/10 = .877 at the last rank. At rank two the printed 2.93 × 10⁻²⁸⁹ gives 1.465 × 10⁻²⁸⁸ before rounding. I propagated half of the last printed unit in both directions through the running minima. All nine positive rows have overlapping predicted and reported intervals. The printed zero is unresolved. This checks adjustment arithmetic, leaving the underlying test calibration open.

For Figure S7B I counted concordant minus discordant ranks in Table S4. With no ties, 21 signatures give 210 pairs and a difference of −56, so tau = −56/210. Under uniform rank permutations the two-sided tail is .097039826. For 74 signatures there are 2,701 pairs. If untied, the only compatible odd difference at −.321 rounded is −867. The corresponding two-sided tail is .0000393491. The code counts all inversion totals recursively by inserting the next rank in each possible position. This illustrates rounding without assuming that the missing 74-row inputs had no ties or that the investigators used this test.

## BRCA-EU reconstruction

For each Table S5 row I enumerated true positives from 0 to 77. True negatives equal round(560 × accuracy) minus true positives. False negatives and false positives are the remaining members of the 77 and 483 groups. I retained integer tables matching the printed PPV, NPV and accuracy within half a displayed unit. Each row had one solution.

Independently I used the Davies Table S1 gene field when it names BRCA1 or BRCA2 and the monoallelic flag is false. That yields 47 + 30 = 77 and 560 − 77 = 483 others. All 560 unique samples match across sources. On each row I counted positive SBS3 values in the five outputs. For the ten leave-one-tool-out rows I required three of four or all four. All 17 reconstructed tables match the integer solutions.

| Votes | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All samples | 307 | 54 | 35 | 37 | 67 | 60 |
| BRCA reference positives | 7 | 5 | 3 | 4 | 25 | 33 |

- Three or more gives 37 + 67 + 60 = 164 calls, with 4 + 25 + 33 = 62 true positives. Accuracy is (62 + 381)/560 = 79.11%.
- More than ceil(5/2) gives 67 + 60 = 127 calls, 25 + 33 = 58 true positives and (58 + 414)/560 = 84.29% accuracy. Sensitivity falls from 62/77 = 80.52% to 58/77 = 75.32%. These are the saved predictions by ID. Changing an odd-size majority test to more than half the votes would recover the paper's rule.
- Unanimity gives PPV 33/60 = 55%, NPV 456/500 = 91.2% and accuracy 489/560 = 87.32%. Against SigProfilerAssignment's 34/74 the PPV increase is (0.55 ÷ (34/74) − 1) × 100 = 19.71% relative, or 9.05 percentage points. Compared with calling everyone negative there are 489 − 483 = 6 additional correct classifications.
- Across all 560 × 79 BRCA-EU cells, 356 assignments differ from a three-vote rule. All saved majority cells agree with four or more, including all four synthetic examples checked separately. A single patient can contribute multiple cells. The S6 continuous Ensemble-Mean comparison is separate. Using 100 × (1 − ensemble RMSE / arithmetic mean of five RMSEs) gives reductions of 15.89% to 24.82% across the four printed blocks. One individual tool beats the mean ensemble in the pan-cancer SigProfiler block.
