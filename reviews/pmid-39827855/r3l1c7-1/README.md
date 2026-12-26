# Kodama reports P = 0.027 for stomach tumor shape. The exact test gives 0.524.

Comparison of Genetic Mutations of Gastric Cancer Diagnosed before or after Helicobacter pylori Eradication and between Differentiated and Undifferentiated Types Using Next-Generation Sequencing
[PMID 39827855](https://pubmed.ncbi.nlm.nih.gov/39827855/)

The study compared 20 stomach cancers from different people. Each had either current Helicobacter pylori infection or a history of successful eradication. There were five differentiated tumors in each group and six and four undifferentiated tumors, respectively. Five additional people without cancer gave samples twice. The questions below use people as the unit.

## How surprising are three depressed tumors versus one?

Table 1 gives the counts in differentiated tumors. The footnote specifies Fisher’s exact test for this row.

|Shape|Infected|After eradication|Total|
|---|---:|---:|---:|
|IIa|3|2|5|
|IIc, depressed|1|3|4|
|Other|1|0|1|
|Total|5|5|10|

There are 252 ways to choose five of ten patients. Exactly 10 × 4 × 1 = 40 give the observed table. Its probability alone is 15.87%. Adding all tables of equal or lower probability gives 132/252 or 0.52381. The same result follows for depressed versus all other tumors. The one-sided test in the reported direction gives 0.26190.

The smallest change of explanation would be a typo in one count. I varied every cell while keeping five patients on each side. For two, three or four categories, none of the four footnoted P values can be obtained to the printed precision using the ordinary probability-ordered test for its row. The right-hand block serves as a check on the transcription.

|Characteristic|Differentiated, printed|Exact|Undifferentiated, printed|Pearson, uncorrected|Exact|
|---|---:|---:|---:|---:|---:|
|Location|.834|.714|.517|.517|.743|
|Shape|.027|.524|.329|.329|.714|
|Histology|.209|1|.778|.778|1|
|Depth|.943|1|.375|.375|.667|

The two histology counts and depth counts on the left reduce to identical tables. On the right all four P values reproduce with Pearson’s test after removing empty categories. Sparse cells make the approximation questionable. The match identifies a numerical route, without establishing which commands were run. Neither a larger analysis population nor an earlier draft can be checked here.

## Which counts went into Figure 2?

The legend gives the same hotspot description for both colors. The dark portions are consistent with lower counts than the light portions and with the same direction as the caption. I measured each dark portion from one border to the other in the native image. Grid lines are 54 pixels apart per five units. The table below rounds to the nearest integer total after multiplying by the group size. Treating the dark portion as hotspot SNPs is an assumption.

|Patients|Table 2 or 3 hotspot total|Apparent Figure 2 dark total|Mean of dark portion|
|---|---:|---:|---:|
|Infected, differentiated|15|15|3.0|
|After eradication, differentiated|10|3|0.6|
|Infected, undifferentiated|45|18|3.0|
|After eradication, undifferentiated|12|10|2.5|

The tables count variants at hotspots and Figure 2 discusses SNPs, so the columns need not be identical. Using the printed hotspot column alone gives two-sided rank permutation P values of 0.452, 0.374 and 0.492 comparing the second row with the other three. I used every assignment of labels to the tied ranks, counting absolute departures from the null mean at least as large as observed.

The first P = 0.006 bracket compares five against five. A two-sided exact rank test must count the observed split and its complement. Even perfect separation gives 2/252 = 0.00794. Approximate tests can go lower. The second bracket, five against six, has different arithmetic.

## Can the same five people appear in both tests?

I enumerated all unordered lists of nonnegative integer counts consistent with each group total. For the first three groups there are 84, 3 and 199 possible lists. Each group represents people, regardless of the number of variants per person. These counts of possibilities are not probabilities.

For a two-sided large-sample Mann–Whitney calculation with ties and no continuity correction, exactly one pair of lists per comparison gives a P that rounds to 0.006. Here they are.

|Comparison|Five after eradication|Infected comparator|P|
|---|---|---|---:|
|Differentiated|0, 0, 1, 1, 1|2, 2, 2, 2, 7|.006170|
|Undifferentiated comparator|0, 0, 0, 1, 2|2, 3, 3, 3, 3, 4|.006098|

The middle group cannot have both lists. The exact and continuity-corrected procedures also fail to fit both brackets together. The individual counts behind the bars are unavailable. These examples illustrate a calculation and are not estimates of actual patient values.

The sensitivity to reading the picture matters. Allow each group total to differ by one, without restricting its relation to the tables, and 3 sets fit both labels without continuity correction and 17 with it. None also fits the labeled 0.016 control comparison under the same procedure with five controls. The control calculation assumes that each observation time contributes five individuals separately.

If every patient’s plotted hotspot SNP count is a subset of that person’s tabulated hotspot calls, the table sets a ceiling for each count. A sorted list can fit some assignment to patients if and only if each entry is at most the corresponding sorted ceiling. Even allowing one count either way per total, the smallest exact P values are 0.02381 and 0.02381. The smallest approximate values without continuity correction are 0.01349 and 0.02640. A different definition, sample set or counting unit would change this analysis. The paper supplies neither the missing patient series nor a third bracket for the remaining tumor group.

## The marker that separates all ten

In Figure 3 all five infected differentiated cases have the shaded PDGFRA marker and none of the other five differentiated cases does. The two-sided Fisher P is 0.00794. Switching one classification gives 0.04762. If ten markers were examined on equal terms, a Bonferroni sensitivity gives 0.07937. I do not know the number of candidates considered. The change shown leaves the amino acid unchanged. This result is distinct from both the total hotspot comparison and the five retained calls.

## Where are the five final calls?

I read the median gray level inside each Figure 4 cell at several patch sizes. The five marks agree exactly with Table 4. TP53 is in cases 2, 17 and 20. CTNNB1 is in 11 and ATM in 12. The Discussion adds the post-eradication differentiated group to the TP53 list, contrary to the abstract, the Results and every call in that group. The observed proportion with a retained mutation there is 0/5, with exact 95% interval from 0% to 52.2%.

There are 51 rows but 49 distinct labels. JAK3 and FGFR1 each occur twice, and APC from the manufacturer’s list is missing. No called cell is on a repeated row. This concerns the displayed key. It does not demonstrate that APC was omitted from sequencing. The methods also describe subtracting the tumor results from the nontumor results. Taken literally, that is the reverse of keeping tumor-specific changes. The printed tumor frequencies alone cannot settle what happened.

Cases 15 and 19 account for 583 of 867 initial variant calls and 40 of 82 initial hotspot entries. Neither has a final call. All 20 assigned-read percentages reproduce. These are different stages of filtering, and high initial counts alone do not identify a faulty sample.

## What did reference 10 find?

The Discussion refers to 15 mutations. In [Tsuyuki et al.](https://doi.org/10.1038/s41598-021-02761-7) Tables 1 and 2, the two groups contain 36 and 32 point mutation entries in 28 and 19 tumors. The 15 counts distinct genes. The earlier study measured past infection differently. Neither study follows mutations through treatment in the same gastric cancer.

The separate R check uses direct transcription. Run `Rscript --vanilla crosscheck.R` and compare with `crosscheck-results.txt` from R 4.6.1. Python reads the four figure files, the full-text tables and the manufacturer’s gene list. Figure 1 supplies illustrative cases only. The article lists no separate supplement.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [gamuts/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11965840.1/PMC11965840.1.xml)
- [gamuts/fig1.jpg](https://pmc-oa-opendata.s3.amazonaws.com/PMC11965840.1/ddi-2025-0043-0002-543645_F01.jpg)
- [gamuts/fig2.jpg](https://pmc-oa-opendata.s3.amazonaws.com/PMC11965840.1/ddi-2025-0043-0002-543645_F02.jpg)
- [gamuts/fig3.jpg](https://pmc-oa-opendata.s3.amazonaws.com/PMC11965840.1/ddi-2025-0043-0002-543645_F03.jpg)
- [gamuts/fig4.jpg](https://pmc-oa-opendata.s3.amazonaws.com/PMC11965840.1/ddi-2025-0043-0002-543645_F04.jpg)
- [tsuyuki/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8648804.1/PMC8648804.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, Pillow 12.0.0, PyMuPDF 1.25.1.

```sh
python -I audit.py gamuts tsuyuki
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
