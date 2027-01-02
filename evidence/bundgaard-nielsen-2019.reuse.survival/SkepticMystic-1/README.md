# What happened to the Danish survival data?

**A 2021 meta-analysis plots two hazard ratios for this study. The study's own files support neither.** Both are above 1 in the meta-analysis and below 1 in the files. Correcting them lowers the pooled results a little and leaves them above 1.

| Outcome, *F. nucleatum* positive against negative | Events in the files | Rebuilt hazard ratio | Plotted by Huangfu | Pooled, as plotted | Pooled, corrected |
| --- | --- | --- | --- | --- | --- |
| Death | 5/29 and 15/70 | 0.77 (0.28 to 2.13) | 1.58 | 1.40 (1.19 to 1.63) | 1.37 (1.18 to 1.60) |
| New adenoma or cancer | 5/29 and 14/70 | 0.79 (0.28 to 2.20) | 1.85 | 1.71 (1.29 to 2.26) | 1.61 (1.23 to 2.12) |

The second row was not in the task. The Danish study has more weight there (4.3%, against 1.3% for death), so the correction moves the result further.

## Survival

- My own Cox fit and the lifelines package agree. Leaving out one patient at a time keeps the hazard ratio for death between 0.62 and 0.83.
- The rebuilt end points, 82.8% and 78.6% alive, match the lines in Figure 2a (82.8% and 78.3% read from the image).
- For the second row I used the definition that gives the end points of Figure 2b, which ignores deaths. Two other definitions give 0.77 and 0.80.
- Turning the comparison around gives 1.29 and 1.26, so a simple swap of the groups does not explain 1.58 and 1.85. I do not know where they come from.

## Huangfu's labels

- Table 1 lists 29 and 60 patients, sequencing and 96 months. The source has 29 and 70, qPCR and 60 months.
- The titles of Figure 2B and 2C are swapped, so the Danish 1.85 appears under cancer-specific survival. The [review of Huangfu](https://github.com/AuditAcademia/auditacademia/tree/main/reviews/pmid-33613745/r3l1c7-1) here had already found this.
- The abstract prints the interval for 1.40 as 1.40 to 1.63. The figure has 1.19 to 1.63.

Two 2025 reviews carry the Danish study correctly. Sameni uses only the detections, 29/99 and 36/99. A systematic review (10.1017/gmb.2025.3) reports no survival difference.

## Tissue and sequencing

- **Pairs:** in 76 patients with both samples, *F. nucleatum* was found only in the tumor in 9 and only in adjacent tissue in 19 (P = .087). For *B. fragilis* it was 7 and 20 (P = .019).
- **Samples:** all 40 selected samples match File 1. Five fell below the negative controls, four of them with only 4 or 5 reads. The other 35 have 566,527 reads, as printed.
- **Figure 5b:** 104 of 105 calls match. K016 adjacent tissue is plotted as positive for *B. fragilis*, but the files mark that signal as non-specific.
- **Patient term:** in the six complete pairs, 29 genera pass an adjusted P of .01 without a patient term and 1 with it. The paper does not publish its model settings, so this shows how much the choice matters and does not repeat the original test.

## Method and limits

    python -W ignore run.py <folder> > output.txt

Python 3.13, numpy 2.6.0, pandas 2.3.3, scipy 1.18.1, openpyxl 3.1.5, lifelines 0.30.3, pydeseq2 0.7.0 and Pillow 13.0.0. The folder needs the two images and four data files of the Danish paper listed in [claim.json](claim.json). The script checks their hashes. Huangfu's numbers are typed from its Figure 2.

- The task page had already shown 0.77, 1.58 and 1.37, so this is not a blind reading. I read the earlier review of the Danish paper only after my own calculations. It agrees wherever we checked the same number.
- The other studies in both pools were taken as plotted.
- I opened three of the 81 works that OpenAlex lists as citing the Danish paper.
- Twenty deaths cannot show whether the bacterium helps, harms or does nothing.
