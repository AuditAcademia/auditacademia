# Dong’s lung cancer chart counts 158 people. The text counts 143.

Convergent alteration of lung tissue microbiota and tumor cells in lung cancer
[PMID 35005565](https://pubmed.ncbi.nlm.nih.gov/35005565/)

The worksheet for all people and the worksheet for people with a usable microbial profile give different answers to the question of how many people appear in Figure 3C. The difference matters for tracing what was measured in the same people.

## Which 15 people make the difference?

There were 158 operations. Ninety-eight participants yielded two qualifying profiles, 20 a tumor profile alone and 25 a non-tumor profile alone. All 15 remaining people still have a recorded TP53 result. Counting them adds 4 smokers with 2 positive calls and 11 non-smokers with 3 positive calls. This exactly accounts for the difference between chart and text. A larger group is reasonable for a human mutation count alone. The reader needs to know where the group changes.

The script extracts the chart directly from page 6. In the bottom right crop the tick centers for 150, 100, 50 and 0 are at rows 144, 250.5, 358 and 465. A line through the four calibration points gives about 0.467 person per pixel. I used the middle of each dark border. The two totals are 112.07 and 45.98. The lower segments are 24.97 and 22.86. A one-pixel move at each boundary still separates the two candidate populations.

## Smoking, diagnosis and missing tissue

Fisher's exact P is 0.00127 for the 143 and 0.00105 for all 158. I also calculated the Pearson test named by the caption. The output gives the cross-product odds ratio with exact conditional confidence limits. All comparisons use people once. The four nested populations share records.

For a sensitivity check I held the margins fixed within each combination of sex and diagnostic group. With n people, k positive and s smokers, the number of ways of giving t positive people a smoker label is C(k,t) times C(n−k,s−t). Convolving these integer counts across groups gives the possible totals. I added probabilities no greater than that of the observed total. The script also gives twice the smaller tail. They can disagree in a small sample.

For the 143 people the common odds ratio is 2.54 and the probability-order P is 0.0723. Restricting to the two major diagnoses gives 3.40 and 0.0319. Among 98 paired people the results are 2.62 and 0.210. No reversal occurred. Only one of 69 women in the 143 was a smoker. Histology could be on the route between exposure and the outcome. These are descriptive comparisons with different precision and meaning. They are exploratory and share data. They do not establish which covariates should be adjusted for.

Of the 118 eligible tumor profiles, squamous tumors account for 11 of 35 with TP53 calls and 9 of 83 without. Give every squamous tumor a score of one and all others zero. Even with no difference within a diagnosis, the positive group's mean score would be 2.90 times the negative group's. That example illustrates how mixing diagnoses works. It estimates no bacterial abundance.

## What Figure 4B leaves open

The comparison tissue was taken at least 5 cm from the tumor. The authors excluded calls shared with non-tumor tissue in defining a tumor-specific mutation. In this plot every positive specimen is a tumor and every negative specimen is from outside it. In a regression including a constant, tissue type and TP53, two of the three columns are identical.

The p53-labelled bars give a tumor difference of about −0.0095 percentage point on the plotted scale. Consider three hypothetical changes among the 71 eligible negative pairs. A zero change leaves a difference of −0.0095. The same change cancels it. A change twice as large gives +0.0095. All three agree with the plotted comparison of the 27 eligible positive pairs. They are examples, not observations. Figure S3 separately compares bacteria between tumor groups. It does not supply the absent pathway comparison. Its colors for TP53 are reversed relative to Figure 4.

I used the tick spacing on each side of the break in Figure 4B. Five labels including small cell lung cancer and influenza A have identical pairs of bar widths at this resolution. Shared annotation and rounding are possible. Counts mapped to disease names do not identify those diseases in the people or demonstrate activity in the bacteria.

## Other evidence

In Figure 3B I measured each filled bar. All 22 show a higher value for smokers. Dividing by the sum of the displayed widths changes the question to whether a label occupies a larger share of those bars. The six replication and repair bars together account for about 32.02% versus 32.08%. The difference spans zero when the widths are allowed to vary by a pixel. The authors selected the shown categories and annotations can overlap. This sensitivity check is neither a reconstruction of the full profile nor a statistical comparison between patients.

For Table S2 I weighted the four Q30 percentages by the corresponding yields. A weighted mean with positive weights reaches each extreme at a corner of the rounding box, since it is monotone or constant in each weight separately. I allowed every weight and every percentage to move by half the last displayed unit. For run 2 that gives 82.81% to 83.20% before rounding the result. I also tried the printed cycle counts and the two main reads alone. Table S3 contains a reference tab of normalized values from another study. I checked its summaries separately.

For a cross-cohort comparison I used the [corrected Maryland data](https://doi.org/10.1186/s13059-020-01961-0). I matched the tissue labels by their common identifier and checked agreement on age, sex, histology and race. I summed microbial columns by named genus, used 5,500 units per sample to remove numerical tie artifacts and compared paired differences by sign and signed rank. Of eight named genera in the Figure 2D key, seven had corresponding columns. I adjusted each test family across those seven. Massilia was higher in 44 tumors, lower in 55 and tied in six. The signed-rank P was 0.220. In 86 pairs on a common plate it was 0.121. This is a separate cohort with different classification and processing. It is a check of the tissue comparison alone.

## Follow the citations

Compare Dong's paragraphs immediately before Figure 4 with [Jiang, references 161 and 162](https://doi.org/10.1016/j.apsb.2026.03.022), [Song, reference 358](https://doi.org/10.1002/cac2.12520), and [Song, reference 32](https://doi.org/10.1038/s41398-025-03346-y). The first joins two taxa under a squamous emphasis. The second describes a sequence leading to progression. The third calls Acidovorax an established lung cancer biomarker. Dong provides no validated diagnostic rule. The [Huang table](https://doi.org/10.3390/jcm11247298) preserves the two tissue counts and the difference between diversity measures.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [conv/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8718896.1/PMC8718896.1.pdf)
- [conv/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8718896.1/PMC8718896.1.xml)
- [conv/mmc1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8718896.1/mmc1.pdf)
- [conv/mmc2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC8718896.1/mmc2.xlsx)
- [conv/mmc3.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC8718896.1/mmc3.xlsx)
- [conv/mmc4.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC8718896.1/mmc4.xlsx)
- [lgerr/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7033853.1/PMC7033853.1.xml)
- [lgerr/13059_2020_1961_MOESM1_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7033853.1/13059_2020_1961_MOESM1_ESM.xlsx)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1, scipy 1.15.3, numpy 1.26.4, pandas 2.2.3, openpyxl 3.1.5, opencv-python 4.12.0.88, Pillow 12.0.0.

```sh
python -I audit.py conv lgerr
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
