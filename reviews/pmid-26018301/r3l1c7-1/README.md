# Three tests declared mice germ-free. Researchers used those same tests to check whether they were right.

[Fontaine et al., Gut Microbes (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4615677/) compared three ways to check mouse colonies for bacteria. The headline refers to how the authors classified samples during verification. The study did not certify each mouse, each tissue or all germ-free facilities.

## If the audit is correct

**What did the researchers say?** Culture and microscopy worked well enough for routine screening at their facility. The DNA test showed no clear advantage.

**What did I find?** All 15 reported percentages match. But three negative results made a sample count as clean. That label then helped score the very same tests. Culture matched all seven negative calls. There was no separate verdict on those seven in the published table.

**Why does it matter?** If all three tests missed the same bacteria, the study would score that as a success. These results show how often tests agreed with the team’s labels. They cannot tell us how often all three missed bacteria together.

## Where the reference matters

Read p. 232 under the calculation heading. Agreement on a negative was enough. On the positive side, the authors used repeat agreement. When results differed, a later specimen from the same mouse or cage could help decide the original label. An unconfirmed positive could be an incidental contaminant, a real but transient finding or a difference between specimens. These possibilities have different meanings.

This is [incorporation bias](https://catalogofbias.org/biases/incorporation-bias/). It does not guarantee 100% agreement. Individual tests could disagree, and Table 1 records such disagreements. The other evidence matters too. Some mice had known exposure, calibration samples had bacteria added, and microscopy was scored after masking and shuffling the slides. Those checks tell us something about detection. They do not independently determine the status of every negative.

The authors explicitly warn about low-level colonization in the abstract and conclusion. The concern is the meaning of the accuracy numbers. No missed organism has been identified here. Nothing in these data estimates the frequency of L-forms, resolves a cancer mechanism or invalidates an unrelated mouse study.

## Rebuild the numbers

Run `python verify.py` with Python 3 from this folder. It needs only the standard library. It rewrites the four CSVs beside the script. The input is Table 1 on p. 228, copied as true positive, false positive, false negative and true negative **relative to the authors’ labels**.

| Test | TP | FP | FN | TN | Agreement | Exact 95% range if independent |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Culture | 17 | 2 | 0 | 7 | 24/26 = 92.31% | 74.87–99.05% |
| DNA test | 32 | 1 | 4 | 40 | 72/77 = 93.51% | 85.49–97.86% |
| Microscopy | 19 | 2 | 1 | 30 | 49/52 = 94.23% | 84.05–98.79% |

- **metrics.csv** gives all five measures per test. Sensitivity uses positive labels. Specificity uses negative labels. The predictive values instead use positive and negative test calls. The exact binomial limits are a scale check. Even with independent observations, 17/17 has a lower limit of 80.49% and 7/7 one of 59.04%. Repeated cage samples and dependent labels preclude treating these as intervals for true colony status. The text calls microscopy intermediate. Its sensitivity and specificity are intermediate. Its unrounded accuracy is highest by less than one point over the DNA test.
- **overlap.csv** asks whether a ranking follows from the totals. Suppose every culture observation is also in both other tables with the same reference labels. Select 17 positive labels and nine negative labels from each. All four DNA misses and its one false alarm could fit inside that subset, leaving 21 agreements. All five errors also fit outside, leaving 26. Microscopy permits 23 to 26. Culture has 24. The file enumerates all nonnegative splits within each test. These are bounds from the margins under an assumption of maximum overlap, not observed pairs. Without linked outcomes, a paired significance test would require invented data.
- **mix.csv** holds observed sensitivity and specificity fixed while varying the positive share. Expected agreement equals that share times sensitivity plus the remaining share times specificity. With 20% positive labels culture scores 82.22% and the DNA test 95.83%. With 80% they score 95.56% and 90.62%. These are illustrations, not estimates for another facility.
- **scenarios.csv** leaves the published table intact. If one of the seven negative cultures actually missed a positive, the negative predictive value would be 6/7 and sensitivity 17/18. With two such misses they would be 5/7 and 17/19. This changes only the assumed underlying status for that calculation. Nothing here estimates the number missed. The table cannot establish which other assays shared any of the seven specimens.

## Audit the units and pictures

1. Page 227 lists 8 + 23 + 26 = 57 source samples. It also describes 77 DNA test entries. Repeats from cages are counted separately, two targets are discussed and p. 231 acknowledges incomplete coverage. A sample, a test reading and a mouse need separate IDs. The extra 20 entries are unexplained by the totals alone. They do not prove duplicate data.
2. Table 3 on p. 229 has 12 high counts in 13 slides from colonized groups and none in 20 germ-free slides. If those 33 are part of Table 1, the remaining 19 must include seven true positives, two false positives and ten true negatives. The six slides from the dietary control all scored high and are kept separate. Table 3’s last column is a subset of high counts. Pages 227 and 232 use a total over 25 fields, p. 230 switches to a single field, and Table 3 leaves equality at 50 unclear. There is no basis to rescore any particular slide.
3. Figure 1A on p. 226 shows an apparent exception to the statement about all readings at and above the 100,000 group. A point at pixel (240,87) reads about 26.9, against a stated maximum of 26. A point in the lower 10,000 group reads about 25. The second fits the authors’ account of inconsistent detection at lower levels. Amounts were estimated and grouped. Original values could resolve the first point.
4. Figure 6 on p. 230 shows five visible points in the dietary group near 28, 36, 37, 37 and 39. Page 228 describes three fecal samples and one food sample and mentions two targets. The graph is labeled for the short target in mouse material. Points could be repeated readings. They do not establish five mice. All five lie on the negative side. Even if the three fecal specimens were independent, zero positives in three leaves an exact two-sided 95% upper endpoint of 1 − 0.025^(1/3) = 70.76% under a common probability. This illustrates the imprecision of a very small series.

## Follow the number in both directions

- **2013.** Page 226 cites [Tyler et al.](https://journals.plos.org/plospathogens/article?id=10.1371/journal.ppat.1003236) for the culture estimate of 100 to 1,000 colony-forming units per gram (CFU/g). I found high counts in the article on pp. 5 and 8, but could not verify a direct lower-limit calculation in its main PDF. A text search is only a cross-check. No claim is made about unpublished records.
- **2015.** Pages 226–227 summarize about 1,000 for culture, 100,000 for consistent DNA detection and a billion for consistent microscopy. Page 231 gives 100,000 as a lower bound across methods. Earlier culture work and occasional detection are different from reliable detection in the calibration series. The summary needs those distinctions.
- **2021.** A [separate 21-mouse study](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2021.709399/full) reported good detection by culture and molecular tests under known challenges. Its microscopy method differed. This is evidence that screening can work. It does not identify the true status of the 2015 negatives.
- **2023.** The [Dremova review](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1275109/full) attributes a single lower limit to Fontaine on p. 10. Reference 88 on p. 14 is Fontaine. Reference 133 on p. 15 is Packey. The PDF places 105 in one regular text span. The [PMC XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC10662041.1/PMC10662041.1.xml) also has plain 105. This confirms the rendering in two formats of the same paper. It does not establish whether the intended value was 105 or 10⁵. Neither reading supplies a measured common limit for all three tests. The review’s comparison of practical screening methods uses additional literature. No downstream colony reclassification or changed disease result was demonstrated.

## Optional source verification

Use the journal PDF of Fontaine, the [Tyler PDF](https://journals.plos.org/plospathogens/article/file?id=10.1371/journal.ppat.1003236&type=printable), the [Dremova PDF](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1275109/pdf) and Dremova XML linked above. File hashes are in review.json. I used PyMuPDF 1.25.1.

```
python sources.py fontaine.pdf tyler.pdf dremova.pdf dremova.xml
```

The script extracts both 2015 tables directly, checks the 2023 reference identities and typography and reports the figure readings. Inspect the embedded images at native size. Pixel coordinates begin at the top left. The manual readings use the zero and upper labeled ticks. Allow about two pixels for point placement. Pixel darkness alone cannot distinguish dots from grid lines. The article PDFs and underlying laboratory records are not redistributed.
