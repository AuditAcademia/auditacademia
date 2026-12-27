# FLAURA’s survival advantage survives a check on missing outcomes. Its size is less certain.

Overall Survival with Osimertinib in Untreated, EGFR-Mutated Advanced NSCLC
[PMID 31751012](https://pubmed.ncbi.nlm.nih.gov/31751012/)

## What survives if we give every unknown outcome to the other arm?

Figure 1 shows 138 of 279 people assigned to osimertinib still alive and being followed at month 36. Could the other arm have had an even larger fraction alive, including people who disappeared from follow-up? We can bound this from the printed graph and Table 1 without treating the people who withdrew as a representative sample.

I used ordinary unweighted Kaplan–Meier survival from randomization with no delayed entry. I assume the table and risk rows refer to the same people at the same landmarks, with the usual rounding and no event on an ambiguous boundary. The plan on PDF p. 509 uses 30.4375 days per month. Its annual landmarks are fractional days with integer dates. If the source software used different dates, interpolation, weights or conventions, obtain the data before relying on the bound.

From a starting risk set a to an ending risk set b, suppose d deaths occur. The remaining a − b − d removals are censorings. Moving censorings before deaths gives the smallest possible multiplier for the survival curve, b/(b+d). Moving them after gives the largest, (a−d)/a. Moving one censoring across a death establishes the ordering. Multiplying the death factors then cancels all intermediate risk counts.

For each successive three-month interval I tried all possible integer death counts. I intersected the possible survival range at months 12, 24 and 36 with the reported rounding ranges. Where two paths have the same total number of deaths, the code encloses both ranges. Filling any gaps can widen these bounds. They need not be attainable endpoints.

- The paper alone requires at least 141 recorded control deaths by month 36. At most 136 of 277 can be alive. Assign every earlier unknown outcome against osimertinib and 138/279 − 136/277, about 0.365 percentage points, still separate the sample proportions. This is a narrow margin. One fewer known survivor in the first arm and one more possible survivor in the second would erase it.
- The September 2019 release reports survival to tenths of a percent. Its figures give at least 143 control deaths, hence at most 134 alive. The lower gap is 1.087 points. Its published Kaplan–Meier estimate is 53.7% minus 44.1%, or 9.6 points.
- These are bounds on this sample, with no allowance for sampling error. They do not guarantee a population benefit, significance of a fresh test or a 6.8-month gain for any particular patient. The stratified hazard ratio, its significance and the estimate at one time answer different questions.

## Short independent calculation

Let u, v, w be control survival at one, two and three years, as proportions. The minimum number of deaths is bounded below by

    219(1/u − 1) + 148(u/v − 1) + 110(v/w − 1).

This uses only the three annual risk sets. The expression decreases in all three coordinates within the printed rounding boxes. For example 219/u² exceeds 148/v and 148u/v² exceeds 110/w even at the least favorable corners. The separate R script checks those inequalities. Use .835, .595 and .445 for the paper. The result is 140.05158. Deaths are whole numbers, so at least 141 are required. With .8255, .5895 and .4415 the result is 142.41827.

## Censoring and confidence limits

The study report addendum, file p. 8, warns that censoring occurred from 39 months. That fits the administrative end of follow-up. Earlier individual censoring is visible. Figure 1's vertical strokes of the plus signs before month 24 number 15 and 20. Those are drawing elements and can conceal ties. Independently the whole percentages and risk sets force at least 13 and 17 earlier censorings. Only two people and one person are labelled lost to follow-up in the French assessment. Decisions to leave and other reasons are separate.

The same page of the addendum calls the .799 result interim. Its own p. 10, the journal and the French assessment identify this as final. The study ended participation for 175 and 191 patients in the two arms by that cutoff. Death was the recorded termination reason for 150 and 163. The survival analysis counts 155 and 166 deaths. The plan permits later verification of vital status. Counting the 313 primary termination reasons as the entire death outcome would omit eight. The public data do not link those fields person by person.

I used log HR = U/V, SE = 1/√V, and the two-sided normal tail of U/√V. One pair of values inside the printed rounding intervals reproduces both confidence intervals and the P value. This is a consistency check. I do not have the trial's score, variance or event times. The separate two-look calculation uses correlated normal test statistics with correlation √(141/D), fixes the first nominal boundary at .0015 and solves for 5% overall rejection probability. It is an illustrative sensitivity calculation. The signed 2018 addendum itself gives .0495.

## Treatment after assignment

Table S3 groups subsequent regimens. Its footnotes also refer to successive treatment starts and allow combination therapies. Table S4 independently partitions the same patients by two characteristics. Both sums give 65 and 84 with two or more regimens, compared with 72 and 92 second starts. An episode list with dates and grouping rules would distinguish a counting error from different definitions.

The supplement reports 70 within-trial switches to osimertinib. Table S2 gives the control denominators in the four race-by-variant cells. Let x be the number who switched among Asian participants with an exon 19 deletion. The other switch counts must be 39−x, 53−x and x−22. All integers from 22 through 39 fit. I averaged variant-specific rate differences across race with weights 173/277 and 104/277. For the comparison by race I used variant weights 174/277 and 103/277. The ranges describe uncertainty about the overlap only. Nothing here assigns a biological cause to either difference. Switching also requires survival, progression, testing and access.

## Safety and source checks

Table 2 counts each type of event separately. The program verifies every percentage shown and reconciles the five rows with residuals using the footnote about grade 4, grade 5 and unknown grade. It compares all 26 any-grade counts with two-sided Fisher tests and a Holm correction across the displayed rows only. That family was selected by a frequency rule, and exposure differed. The comparisons are exploratory and unadjusted for time. The absolute differences for patient-level totals use unpooled normal intervals for description. Serious events and grade 3 or higher events are distinct outcomes.

For the higher precision rate table see the [30 September 2019 conference release](https://www.astrazeneca.com/media-centre/press-releases/2019/tagrisso-is-the-only-1st-line-treatment-for-egfr-mutated-non-small-cell-lung-cancer-to-deliver-a-median-overall-survival-of-more-than-three-years.html).

The slides, trial diagram and Figure S2 are visual readings. Other checks use labelled fields, text and vector paths in the named editions. The release supplies the two arrays of tenths in the code. All percentages for later treatment refer to the population indicated. The R script is an independent calculation on the same sources, with no extra patient data. Run it with `Rscript --vanilla crosscheck.R`.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [rama20/article.pdf](https://bookcafe.yuntsg.com/ueditor/jsp/upload/file/20200731/1596163506975078732.pdf)
- [rama20/NEJMoa1913662-author-draft-with-appendix.pdf](https://air.unipr.it/bitstream/11381/2872427/3/Flaura.pdf)
- [rama20/NCT02296125-Prot_000.pdf](https://cdn.clinicaltrials.gov/large-docs/25/NCT02296125/Prot_000.pdf)
- [rama20/NCT02296125-SAP_001.pdf](https://cdn.clinicaltrials.gov/large-docs/25/NCT02296125/SAP_001.pdf)
- [rama20/nejmoa1913662_appendix.pdf](https://web.archive.org/web/20220226200706/https://www.nejm.org/doi/suppl/10.1056/NEJMoa1913662/suppl_file/nejmoa1913662_appendix.pdf)
- [rama20/nejmoa1913662_protocol.pdf](https://web.archive.org/web/20211123141412/https://www.nejm.org/doi/suppl/10.1056/NEJMoa1913662/suppl_file/nejmoa1913662_protocol.pdf)
- [rama20/D5160C00007-CSR-synopsis.pdf](https://portal.dimdi.de/data/ctr/O-2712488-1-0-FD1B5D-20181207110648.pdf)
- [rama20/D5160C00007-CSR-addendum.pdf](https://s3.amazonaws.com/ctr-med-7111/D5160C00007/a7df6075-7aaa-4e00-bdcf-10d09e9965bf/5e2fb6e3-858a-4236-98c9-eca32c7f3f3c/D5160C00007RedactedCSRaddendum-v1.pdf)
- [rama20/NCT02296125.json](https://clinicaltrials.gov/api/v2/studies/NCT02296125)
- [rama20/2014-002694-11-results.html](https://www.clinicaltrialsregister.eu/ctr-search/trial/2014-002694-11/results)
- [rama20/nejmoa1913662_data-sharing.pdf](https://web.archive.org/web/20220225085249/http://www.nejm.org/doi/suppl/10.1056/NEJMoa1913662/suppl_file/nejmoa1913662_data-sharing.pdf)
- [rama20/nejmoa1913662_disclosures.pdf](https://web.archive.org/web/20220225085251/http://www.nejm.org/doi/suppl/10.1056/NEJMoa1913662/suppl_file/nejmoa1913662_disclosures.pdf)
- [rama20/HAS-CT18220.pdf](https://www.has-sante.fr/upload/docs/evamed/CT-18220_TAGRISSO_PIC_EI_AvisDef_CT18220.pdf)
- [rama20/PMDA-2018-review.pdf](https://www.pmda.go.jp/drugs/2018/P20180913002/670227000_22800AMX00385_A100_1.pdf)
- [rama20/FDA-208065s021lbl.pdf](https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/208065s021lbl.pdf)
- [rama20/WHO-essential-meds-2021.pdf](https://cdn.who.int/media/docs/default-source/essential-medicines/2021-eml-expert-committee/expert-reviews/a23_osimertinib_rev1.pdf)
- [rama20/RTP-EGFR-webinar-2024.pdf](https://asset.researchtopractice.com/2024/Webinar/ASCO/EGFR_May31.pdf)
- [rama20/abstract-31787537.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=31787537&retmode=xml)
- [rama20/abstract-32112056.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=32112056&retmode=xml)
- [rama20/abstract-32374970.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=32374970&retmode=xml)
- [rama20/abstract-32374971.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=32374971&retmode=xml)
- [rama20/abstract-32374972.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=32374972&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3, beautifulsoup4 4.14.3.

```sh
python -I audit.py rama20
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
