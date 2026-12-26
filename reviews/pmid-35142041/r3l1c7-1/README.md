# A later review puts four bacterial links in early lung cancer. Huang’s figure puts all four in advanced disease.

The airway microbiota of non‐small cell lung cancer patients and its relationship to tumor stage and EGFR gene mutation
[PMID 35142041](https://pubmed.ncbi.nlm.nih.gov/35142041/)

[Huang et al. (2022)](https://doi.org/10.1111/1759-7714.14340) examined sputum from 85 people with non-small cell lung cancer. The stage comparison covers 73. A later review assigns four of the bacterial associations to the wrong stage.

## Follow reference 36

[Yi et al., page 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11332872/) describe the four links as exclusive to early disease. Their reference 36 points to this study. The source says advanced disease in the coabundance results. Figure 5a is early and 5b advanced. I traced the lines in the two panels separately.

| Link to Actinomyces | Early | Advanced |
| --- | --- | --- |
| Granulicatella | Absent | Drawn |
| Veillonella | Absent | Drawn |
| Prevotella | Absent | Drawn |
| Streptococcus | Node absent | Drawn |
| Rothia | Drawn | Drawn |
| Atopobium | Drawn | Drawn |

A missing link means it is absent from the published graph. It does not prove a zero biological association. The graphs include estimated correlations that pass the authors' filters. They cannot establish contact, infection of a cell or cooperation.

The script detects the colored nodes and tests the straight paths between centers outside the disks. I mapped labels by reading the original figure. The primary line check requires ink at least 18 units below 255 within one pixel along at least 95% of the path. For the four disputed advanced links, coverage is 100%. In early disease the three available paths have 35%, 21% and 23% coverage. One partner has no node. The last two rows are controls. All four of their lines are present. Coverage is a pixel measurement, not a correlation coefficient.

I count 33 and 19 visible nodes, as reported. The line screen picks up 76 and 41 likely edges against the authors' 78 and 44. Overlapping lines, compression and labels can defeat a line count. An exported list would settle it. The four disputed links are clear across thresholds and by inspection.

Using the authors' counts, mean degree (twice the links divided by nodes) is 4.73 versus 4.63. The fraction of possible pairs joined is 78/528 = 14.8% versus 44/171 = 25.7%. More links in the early panel coexist with a greater density in the advanced panel. Which network is better organized requires a definition, a common set of genera and uncertainty estimates.

## Can the same person have two richness scores?

S5 gives 21 EGFR-positive tumors across stages I through IV (3, 2, 2 and 14). None lacks a stage. Another 22 of 23 EGFR-negative patients are staged. Every staged patient should belong to a stage group in Figure 3a.

The largest Chao1 richness score in Figure 3a is about 285. In Supplementary Figure 8a, the highest EGFR-positive point is near 345. The figure shows about six positive and four negative points above 300. Only one of those ten could come from an unstaged patient. Even the single highest positive dot suffices for the comparison.

These cannot be subsets of one unchanged per-patient vector. An analysis that filtered the features again for each comparison could produce different scores for the same patients. The [software tutorial](https://rest.xialab.ca/api/download/microbiomeanalyst/tutorial_mdp.pdf#page=10) illustrates filtering and the diversity module. It does not establish which choices the authors made. I found no original feature table, per-patient scores or saved analysis settings to choose among recalculation, a panel error or a change of sample list.

Figure 3a has 300 at raster row 58 and 100 at row 551. No colored mark reaches 300. Supplementary Figure 8a has 300 at 145.5 and 200 at 297.5. The top positive center at row 77 gives 300 + (145.5 − 77) × 100/152 ≈ 345. The program also reports top edges and black diamonds for other panels. The diamonds in S3b lie near 188 and 186 versus an advanced mean of 198.75 in the main comparison. Treat the latter as a secondary visual check because the symbol definitions are incomplete.

## What reproduces in the five tables?

- The recruitment diagram reconciles 116 entries, two not assessed and 29 exclusions to 85. S1 has 13, 9, 11 and 40 patients at the four known stages. S2 combines those into 22 early and 51 advanced.
- All 13 two-sided Fisher tests in S3–S5 reproduce to three decimals, including multi-category tables. For those I enumerated every first row that preserves the margins. Each integer weight is a product of binomial coefficients. Sum weights no larger than observed and divide by the number of equally likely assignments.
- The EGFR-positive group includes 17/21 women and 19/21 never smokers, compared with 11/23 and 14/23 among those testing negative. Fisher P is .03069 and .03649. The never-smoker analysis reuses 33 of these 44. The margins alone put the number of women at 15–17 of 19 positive and 2–11 of 14 negative never smokers. That permits a difference of 0.4 to 75.2 percentage points.
- S2's pathology P = .917 fits Yates correction after dropping the two “other” patients. Its antibiotic P = .165 fits Pearson after dropping four unknowns. The footnote for antibiotics identifies a t-test. In S3 the antibiotic P = .058 includes the unknown category. Among those with information, it becomes .491 by Fisher.
- S5 lists six unknown antibiotic histories among 44. Only one of the 44 lacks a stage. At least five staged patients must have unknown histories. S2 lists four in the entire staged set. A change in coding or who entered a table needs clarification.
- S1 gives 66 adenocarcinomas, the EGFR paragraph says 65 and S5 covers 44. Subtracting S2 from S1 leaves 12/12 unstaged patients with a smoking history and 11/12 men. If the same definitions apply, stage availability is highly uneven. The corresponding two-sided Fisher P values are .0000425 and .00976. Treating age summaries as means gives an unstaged average of (85 × 59.21 − 22 × 62.818 − 51 × 60.235)/12 ≈ 48.2 years. The two “other” pathologies in S2 also need mapping to S1’s one unidentified case.
- In S3, one of 15 with unspecified nodal status is 6.7%, printed as 66.7%. In S4, 11 of 16 adenocarcinomas is 68.75%, printed as 58.8%. The counts in both nodal groups reconstruct the parent group of 28, including its age and BMI means to rounding.

## The BMI result and three correlations

The S3 BMI row gives 20.30 (3.73) in 15 patients and 22.43 (3.49) in 28. Reading the row label as mean and sample SD gives pooled t-test P = .06968 or Welch P = .07907. Checking all rounding endpoints keeps both between .068 and .081. The table reports .913. Its footer describes medians, which would be insufficient to reconstruct t. These checks retain the same side of .05. A nonsignificant difference is no guarantee of balance.

The abstract names Granulicatella alongside the predicted NAD salvage pathway. Results and Discussion identify Actinomyces, with Spearman r = .547. These two genera have different stage directions in Figures 2 and 4. The public text needs a consistent name. I cannot infer the other correlation from the group means.

For r = .5779, the usual rank-correlation approximation t = r × sqrt((n − 2)/(1 − r²)) gives two-sided P = .0000495 with the 43 patients in S3. The text gives .017. The same method gives .01202 for r = .468 with 28 patients and less than .0001 for .547 with 73. The first mismatch needs the actual number of complete pairs, ties, test and any adjustment. The approximation is a check, not an exact permutation analysis.

## How much depends on the analysis?

The three within-sample tests for stage give .038, .705 and .815. Holm adjustment changes the first to .114. Including the whole-community comparison (.045) in the same family gives .152 for both smaller values. This is one defensible family for the broad diversity claim. No prospective priority for a single test was found.

For a no-ties two-sided Mann–Whitney normal approximation with continuity correction, a higher early group and sizes 22 and 51, only U = 734 rounds to .038. Removing an early observation beating all 51 moves P to .0686. Removing one beating only two moves it to .0152. Exact no-ties calculations give .0683 and .0144. These are conditional examples of movement in both directions. The original ranks and tie pattern are unavailable.

The four pathway plots show 29, 31, 23 and 20 contrasts. The script independently counts the markers, then checks transcribed P values. Among the 20 in Figure 6e, the smallest P is .015. Holm adjustment over just those rows gives .30 for the smallest. Figure S7d specifically labels its values corrected. I did not adjust those again. The complete test universe is unknown. The pathway profiles are predictions based on the same bacterial data, so their correlations with genera do not independently measure metabolic activity.

## What later papers say

- [Huang et al., biomarker review, Table 1](https://doi.org/10.3390/jcm11247298) describe reduced beta diversity. A PERMANOVA P of .045 is a comparison of community distributions. It supplies no direction of reduction by itself.
- [Guardamagna et al., Table 2](https://doi.org/10.21037/tlcr-24-216) describe differences in beta diversity by EGFR status and activated pathways. The study reports P = .212 and predicts functions. Selected bacterial groups can still differ.
- [Ali et al., reference 99](https://doi.org/10.3390/cancers18121948) describe salivary Parvimonas. The original sample was sputum. [Li et al., reference 10](https://doi.org/10.1186/s12866-026-04773-7) preserve that distinction.
- [Rehman et al., reference 122](https://doi.org/10.3390/medsci14020231) preserve the early versus advanced abundance directions. They concern individual genera and are separate from the network reversal.
- I checked 23 citing full texts available in PubMed Central and eight further full texts citing Yi. I found no verified repetition of the four-link reversal in the latter eight. A reference appearing in a bibliography is weaker evidence than use in the relevant sentence.

The paper itself acknowledges cross-sectional sampling, missing validation and the difference between sputum and tumor tissue. Its [reference 64](https://pubmed.ncbi.nlm.nih.gov/25024367/) concerns an endodontic model. I could check the indexed abstract and figure descriptions, which do not demonstrate induction of EGFR mutations in human lung tumors. The current data cannot separate inflammation before cancer from airway changes after disease or effects of recent treatment with antibiotics.

Run `Rscript --vanilla crosscheck.R` to check the manually entered table margins, rank allocations and plot scale using base R. See [the R results](crosscheck-results.txt). The t-test check constructs artificial vectors with the exact reported moments and does not reconstruct individual patients.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [air/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8930493.1/PMC8930493.1.pdf)
- [air/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8930493.1/PMC8930493.1.xml)
- [air/TCA-13-858-s001.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8930493.1/TCA-13-858-s001.pdf)
- [air/TCA-13-858-s002.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8930493.1/TCA-13-858-s002.pdf)
- [air/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=31912902,29364287,23734647,28542458,29864375,27987594,32676331,29023689,30143034,30127774,24895247,27687962,27468850,31598405,31382038,15935951,30257213,28982615,22173705,27602120,32132671,30298251,23955772,16820507,32483366,24225315,25061070,23028285,28822617,32541778,32466482,31494531,27535389,24398667,29690599,19962209,30942501,18077362,23607627,32664956,31737343,21744326,27018053,30631755,30974124,30712876,31611994,28126350,24202395,9084754,5219700,24362353,18413733,28748451,33022274,31485458,28729000,30582157,26693063,29570613,18827153,32943695,32831925,25024367,29885665,22872870)
- [airf1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13498880.1/PMC13498880.1.xml)
- [adirect2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13296512.1/PMC13296512.1.xml)
- [airf2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13214846.1/PMC13214846.1.xml)
- [airf3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13141924.1/PMC13141924.1.xml)
- [airf4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12965067.1/PMC12965067.1.xml)
- [lw4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12934093.1/PMC12934093.1.xml)
- [adirect7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12786020.1/PMC12786020.1.xml)
- [adirect8/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12586745.1/PMC12586745.1.xml)
- [airf6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12529560.1/PMC12529560.1.xml)
- [airf7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12503387.1/PMC12503387.1.xml)
- [adirect11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12476202.1/PMC12476202.1.xml)
- [adirect12/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12318835.1/PMC12318835.1.xml)
- [airf8/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11915794.1/PMC11915794.1.xml)
- [airf9/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11878090.1/PMC11878090.1.xml)
- [adirect15/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11775180.1/PMC11775180.1.xml)
- [lw11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11384476.1/PMC11384476.1.xml)
- [cvsym/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10873922.1/PMC10873922.1.xml)
- [airf12/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10605430.1/PMC10605430.1.xml)
- [airf13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11332872.1/PMC11332872.1.xml)
- [cvco/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10334658.1/PMC10334658.1.xml)
- [cvbio/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9782454.1/PMC9782454.1.xml)
- [airf16/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9563611.1/PMC9563611.1.xml)
- [adirect23/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9264919.1/PMC9264919.1.xml)
- [yifw1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13720254.1/PMC13720254.1.xml)
- [yifw2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13297202.1/PMC13297202.1.xml)
- [yifw3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13291210.1/PMC13291210.1.xml)
- [yifw4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13186154.1/PMC13186154.1.xml)
- [yifw5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12938800.1/PMC12938800.1.xml)
- [yifw6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12875120.1/PMC12875120.1.xml)
- [yifw7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12381301.1/PMC12381301.1.xml)
- [yifw8/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13441154.1/PMC13441154.1.xml)
- [airf13/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11332872.1/PMC11332872.1.pdf)
- [lw11/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11384476.1/PMC11384476.1.pdf)
- [cvbio/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9782454.1/PMC9782454.1.pdf)
- [adirect2/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC13296512.1/PMC13296512.1.pdf)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1, Pillow 12.0.0.

```sh
python -I audit.py air airf1 adirect2 airf2 airf3 airf4 lw4 adirect7 adirect8 airf6 airf7 adirect11 adirect12 airf8 airf9 adirect15 lw11 cvsym airf12 airf13 cvco cvbio airf16 adirect23 yifw1 yifw2 yifw3 yifw4 yifw5 yifw6 yifw7 yifw8
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
