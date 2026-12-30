# The charts start 28 patients short. Cetuximab still improved survival in the KRAS-negative group.

[Karapetis et al. 2008, PMID 18946061](https://pubmed.ncbi.nlm.nih.gov/18946061/) studied advanced colorectal cancer after standard treatment failed. Here “negative” means no KRAS exon 2 mutation detected by the original assay. Both treatment groups received supportive care.

The trial randomized treatment. KRAS status came from tissue available for 394 of 572 people. The average treatment effect within a tested group, the difference between those effects and the biological explanation are three separate questions.

| Question | Result | What it establishes |
|---|---|---|
| Did people who tested negative live longer on cetuximab? | Median 9.5 versus 4.8 months, hazard ratio 0.55 (95% CI 0.41–0.74). | The survival advantage holds in this group. The 4.7-month gap compares medians. |
| Does a positive result rule out benefit? | Median 4.5 versus 4.6 months, HR 0.98 (0.70–1.37). | The estimate is near no difference. The interval allows meaningful benefit or harm. |
| Did treatment effects differ? | Reported interaction P = .01 for death. Rebuilt from rounded subgroup limits, approximately .0113. | This analysis supports a difference. The strength of that evidence varies across analyses of the same trial. |
| Did the mutation itself cause resistance? | Treatment was assigned. The marker and other tumor features were observed. | This trial cannot separate the proposed mechanism from correlated features. It did not test microbial or inflammatory explanations for differences in response or study cancer initiation. |

## Two checks the first audit missed

**The abstract percentage.** The arms give 81/198 and 83/196. That makes 164/394, or **41.6%**. The printed 42.3% matches the control arm. No whole number over 394 rounds to 42.3%. All 27 nonzero Table 1 percentages and all 87 Table 2 percentages reproduce. Table 1 counts 171 mutations because seven people had two. That resolves the apparent extra seven. See [table calculations](tables.txt).

**The 4.5-month median.** The journal's Figure 1A shows 52.7% alive on cetuximab in the mutation-positive group at 4.5 months. Even allowing 0.10 month and one percentage point of reading error, the estimated 50% crossing is between 4.66 and 5.03 months. The later trial presentation shows a flat section at 50% from about 4.21 to 4.77 months. Its midpoint, 4.49, rounds to the published median. A midpoint convention would reconcile the later curve. The actual analysis settings and export history would settle this.

## Does the graph problem erase the survival difference?

The supplied journal PowerPoint repeats the article tables on slides 3–4 and figures on slides 5–7. Its appendix lists investigators. The NCIC CTG presentation from 2011 is a different document. I used the vector curves in both article PDF copies and in the NCIC presentation. Both article copies gave identical numeric output.

I integrated each survival curve from randomization to month 12, then subtracted supportive care alone from cetuximab plus supportive care. The result estimates the difference in **average time alive within the first year**. A patient alive past month 12 contributes at most 12 months to this measure. It answers a different question from the gap between medians.

| Time gained, months | Journal figures (366 at start) | NCIC figures (394 at start) |
|---|---:|---:|
| Alive through month 12, no mutation detected | +2.08 to +2.56 | +2.33 to +2.72 |
| Alive through month 12, mutation detected | −0.10 to +0.39 | −0.26 to +0.14 |
| Alive without progression through month 4, no mutation detected | +0.57 to +0.86 | +0.69 to +0.91 |
| Alive without progression through month 4, mutation detected | −0.13 to +0.16 | −0.10 to +0.16 |

These ranges cover gaps in the plotted steps and assumed reading error of 0.05 month and 0.5 percentage point. They **exclude sampling uncertainty**. The horizons are exploratory and within all corresponding curves. Four months avoids extending the shortest progression plot. At twice the reading allowances, the negative group's lower bounds for first-year time gained are still 1.89 and 2.14 months. The mutation-positive estimates remain near zero. The graph versions overlap in participants and cannot count as independent replications.

[The script](curves.py) converts the original axis coordinates into time and survival fraction. For a measured plateau from a to b at height y, a nonincreasing curve stays at least y − dy up to b − dx, and at most y + dy from a + dx onward. Integrate the tightest bounds from all plateaus and subtract the upper control bound from the lower treatment bound and vice versa. Figure 3 repeats the control curves and gives overlapping area ranges as a cross-check. [All three reading allowances and results](curves.txt) are included. Individual survival times cannot be recovered this way.

## Why 151 is too few

From the same time origin, the two journal figures have 75 and 76 people with a mutation and 110 and 105 without. Table 2 has 81, 83, 117 and 113. Both graphs start short in both arms. Figure 3 repeats the same two control rows. The 2011 O’Callaghan charts have the Table 2 denominators. I used horizontal position to restore the order of the columns for months 10 and 12 in the article file.

The 2008 single-covariate Cox analysis for progression or death gives a hazard ratio of 0.99 and limits of 0.73 and 1.35 for patients with a mutation. For binary treatment, each log denominator has form log(a + b exp(β)) for nonnegative risk weights a and b. Its second derivative is p(1−p) ≤ 1/4, where p is the treated share after weighting. Breslow and Efron ties retain this bound per event. D first events give information at most D/4. Ordinary model-based standard error on the log scale is at least 2/√D.

At 95%, log(U/L) must therefore be at least 4 × 1.959964 / √D for ordinary log-Wald limits. The same necessary width holds for conventional likelihood-ratio limits with the one-degree-of-freedom chi-square cutoff. The slope is zero at the best fit and the curvature bound holds everywhere, so twice the drop in log likelihood at distance h cannot exceed D h²/4. Each endpoint must be at least 2 × 1.959964 / √D away.

Even letting the limits round in the most favorable direction gives U/L ≤ 1.355 / 0.725. Squaring 7.839856 divided by the log of that ratio gives 157.15. At least **158 first events** are needed. The charts have 151 people. All 164 could support the width if at least 158 had events. Other variance estimators, nonstandard intervals, weights, repeated events or a misprinted limit would require another check. This bound does not recover the data used.

## Four readings of the same landmark

I compared the reported, journal-plot and later-plot percentages at 12 months. Readings use horizontal steps within about 0.11 month in the journal and 0.08 month in the slides. They are approximate, with unrounded output retained for verification.

|Group|Prose|Journal curve|NCIC curve|
|---|---:|---:|---:|
|Mutation, cetuximab|13.2|14.4|13.1|
|Mutation, control|19.6|19.1|19.7|
|No mutation detected, cetuximab|28.3|29.8|28.3|
|No mutation detected, control|20.1|22.0|20.2|

The difference between the two sets of risk rows never increases over time. The progression gaps never exceed the survival gaps at common time points. An earlier export is a good candidate explanation, pending dates, counts and the actual analysis files. NCIC lists 3.8 months for median progression-free survival with cetuximab and no detected mutation, while the paper gives 3.7.

## Were people with tissue a representative sample?

Table 2 tests the two marker groups against each other. I separately subtracted their totals from the trial totals to compare 394 tested with 178 untested people. Four of 15 exploratory baseline or assignment comparisons give nominal P below .05. None pass Holm adjustment. The survival slides tell us something else.

All 20 common risk counts for the full trial in the NCIC slides agree with Jonker Figure 1A. Jonker pp. 2041–2043 report recruitment through August 2005, contact every four weeks and a March 6, 2006 cutoff. Even August 31 was 187 days before cutoff. The scheduled end alone therefore does not account for losses before six months. Earlier last contact or withdrawal still could.

At six months the cetuximab arm has 136 of 287 at risk in total, 108 of 198 tested and therefore 28 of 89 untested. In the control arm the corresponding counts are 85/285, 64/196 and 21/89. A two-sided Fisher screen for **still in the observed survival risk set** gives P = .0003315 for the first arm at that time. Holm adjustment over nine displayed follow-up times in each of two arms gives .00597. The comparisons are exploratory and correlated. This is neither a survival test nor a treatment interaction.

A person who left observation could still be alive. For a single initial cohort with k left under observation, N starters and C prior censorings, ordinary Kaplan–Meier survival lies between k/(N−C) and (k+C)/N. Place censorings before or after all prior deaths to get the extremes. Use the same landmark conventions in both graphs with no delayed entry.

The vector steps around six months give about 50.42% for all 287 and 58.21% for the tested 198. Allow a full percentage point of error either way in each reading. At most 22 could have been censored overall and at least six among the tested. That leaves at most 16 among the untested. Even counting all 16 as alive gives 44/89 versus at least 108/198. Matching that proportion requires 21 extra survivors. With 1.5 points of error the upper bound permits 20. At two points it permits 23 and stops settling the direction. These are sensitivity settings, not calibrated confidence limits. The claim depends on alignment of times, censoring conventions and plotted scales. A bound that permits 23 does not exhibit a feasible individual history.

## What moved through the literature

* The 2009 reply addresses the possibility that missed mutations diluted the contrast. It also says randomization accounted for previous treatment. The parent paper and registry name center and performance status as balancing factors. Prior therapy was a separate eligibility and prognostic issue. Neither randomization nor a correlation of survival endpoints establishes mediation.
* FDA P110030, pp. 41–50, revisited the same trial with a seven-variant assay and 453 interpretable results. Page 42 gives overall survival interaction P = .0699 or .0703. The progression interaction persists. Neither this retest nor Loree’s expanded analysis is new randomization.
* FDA pp. 49–50 say 375 had both results, then use 376 in the agreement calculation. The first table has 578 interior counts against a printed 573 including one acknowledged duplicate. Replacing 6 by 1 at row 12ARG and column wild type reconciles both margins. This is the unique single-cell repair if the margins are right. The lower table has 111 versus a printed 113 in the first row and 246 versus 245 in the third. Its agreement arithmetic of 322/376 works. The published tables cannot identify the true individual reclassifications.
* The later review uses 110 and 105 for CO.17 and 115 and 114 events from Amado for the other trial. The participant total is 473 instead of 444. Changing those weights in a size-weighted log mean of the two progression HRs moves 0.42505 to 0.42495. A common-effect calculation from rounded trial limits gives 0.426 (0.348–0.521). The review’s 0.44 (0.35–0.52) cannot be log-symmetric even allowing rounding. The maximum geometric center is 0.43172. Its actual estimation scale and inputs require the original code.

Run `Rscript --vanilla crosscheck.R` for the separate count, interval, Fisher, censor-bound and pooling checks. Neither program fits individual survival models.

## How far did the errors travel?

A [Dutch assessment](https://www.zorginstituutnederland.nl/site/binaries/site-content/collections/documents/2009/09/28/cetuximab-erbitux-bij-tweede--en-derdelijnsbehandeling-van-gemetastaseerde-colorectale-kanker/Cetuximab%2B%28Erbitux%29%2Bbij%2Btweede-%2Ben%2Bderdelijnsbehandeling%2Bvan%2Bgemetastaseerde%2Bcolorectale%2Bkanker.pdf#page=7) already described 366 of 394 in 2009 on page 7. It did not identify which patients entered the model. The four smaller counts should be reconciled even though the survival advantage in the negative group survives both versions of the plots.

The **42.3%** is visible in four later sources. [Tan and Du, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3468848/) and [Ikoma et al., Cetuximab section, reference 42](https://pmc.ncbi.nlm.nih.gov/articles/PMC5648005/) put it beside 394. [Aetna bulletin 0715](https://www.aetna.com/cpb/medical/data/700_799/0715.html) repeats it as the overall figure in the background discussion of Karapetis. [Ontario's health technology assessment](https://pmc.ncbi.nlm.nih.gov/articles/PMC3377508/) uses it for 394 in Appendix 2 and again beside the 198 cetuximab patients in Tables 3 and 4. Those tables require 40.9%. Table 4 also has a progression-free subheading above the overall survival medians. Ontario separately cites 43% in 1,000 local samples. These are documented reporting discrepancies. I found no evidence of a changed funding decision or individual treatment due to them.

## What happened when the same trial was tested again?

Interaction P values test whether treatment effects differ across marker groups. The hazard ratios below compare treatment with control within each group. An HR below 1 favors cetuximab.

| Analysis | Death HR, negative / positive group | Survival interaction P | Progression or death interaction P |
|---|---:|---:|---:|
| Original exon 2, 394 classified | 0.55 / 0.98 | .01 | <.001 |
| FDA diagnostic review, 453 classified | 0.629 / 0.911 | .0703 | <.0001 |
| Expanded KRAS, comparison with RAS/BRAF V600E negative | 0.51 / 0.86 | .067 | .0002 |
| Combined KRAS and NRAS, same reference | 0.51 / 0.91 | .037 | .0001 |

The estimated differences point the same way. The evidence for different effects on survival by KRAS alone is weaker on retesting. The progression comparison is more consistent. Changes in which patients had results, which variants counted, specimen preparation and models preclude attributing the change to the test alone. Crossing .05 cannot establish a difference between analyses.

The [FDA summary](https://www.accessdata.fda.gov/cdrh_docs/pdf11/P110030B.pdf#page=42) gives 8.6 versus 5.0 months in the negative group. Its prespecified imputation for 119 missing kit results gives survival interaction P = .1822 (p. 48). This concerns a different set from the original 178 without results. The [US label, Table 11](https://dailymed.nlm.nih.gov/dailymed/fda/fdaDrugXsl.cfm?setid=8bc6397e-4bd8-4d37-a007-a327e4da34d9) uses the later efficacy analysis.

[Loree et al., Table 1 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC7785657/) show 97 + 204 + 9 + 15 = 325 classified patients. There were 242 assay attempts, three inconclusive RAS results, two filled from historical calls and 84 historical positives added without remaining tissue. The authors describe 34 changes from previously negative to positive for KRAS exon 2 and seven the other way. The original genotypes and the newer tests cannot be treated as interchangeable. Do not add these counts to the FDA discrepancies.

## Other checks and limits

- The reported rash contrast is consistent with one common continuity correction. [The table check](tables.py) gives P = .0204 under that calculation versus .0137 with Fisher's test using full treated denominators. The paper acknowledges one response among 81 treated patients with a mutation.
- Global health scores favor treatment by 10.9 and 17.9 points at weeks 8 and 16 in the negative group. Both intervals extend below the authors' ten-point benchmark. Comparing treatment effects across genotypes gives exploratory mean contrasts of 6.0 (approximate 95% CI −5.3 to 17.3) and 13.5 (−3.5 to 30.5). The original rank tests need individual scores. [Au et al.](https://pubmed.ncbi.nlm.nih.gov/19273701/) describe the quality-of-life analysis by KRAS as post hoc and give 67% versus 47% questionnaire compliance at week 16 for the full treatment arms. Genotype-specific completion remains unknown.
- Page 1759 prints 300 mM for nucleotides in the final mixture. Even interpreted as a total, dividing by the total in the [manufacturer's example, p. 2](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/amplitaq_gold_dna_polymerase_man.pdf#page=2) gives 300 / (4 × 0.2) = 375. This flags a unit to check against the laboratory record. The example cannot identify the actual concentration or establish a wrong call.
- The interaction approximation uses the difference of log hazard ratios for disjoint groups. Each log standard error is ln(upper/lower) divided by 3.92. Allowing every printed HR and limit to vary independently by 0.005 gives P between .0079 and .0158 for the original survival comparison. This only tests rounding. [Reported and reconstructed values](co17_retests.tsv) differ because the original joint models can use different baselines, references and adjustments.
- The next evidence to request is a dated export of both graph versions, group-specific event and censor counts, model inclusion records, the original analysis plan and a matched assay comparison with patient privacy protected.

## Additional checks for this revision

Run `python -I tables.py` and compare [tables.txt](tables.txt). Run `python -I retests.py` in a writable copy of this directory to regenerate [co17_retests.tsv](co17_retests.tsv) and compare [retest_results.txt](retest_results.txt). Both scripts contain the aggregate inputs and need only Python 3.10 or later. Run `python -I curves.py karap08` with PyMuPDF 1.25.1 and the two named PDFs below. An optional second argument selects the other verified article edition. This calculation reads no patient files. Source locators and checksums are in [review.json](review.json).

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [karap08/article.pdf](https://eclass.upatras.gr/modules/document/file.php/MED800/2.%20%CE%A6%CF%81%CE%BF%CE%BD%CF%84%CE%B9%CF%83%CF%84%CE%AE%CF%81%CE%B9%CE%B1/4.%20%CE%A6%CF%81%CE%BF%CE%BD%CF%84%CE%B9%CF%83%CF%84%CE%AE%CF%81%CE%B9%CE%BF%204%20-%20%CE%9A%CF%85%CF%84%CF%84%CE%B1%CF%81%CE%B9%CE%BA%CE%AE%20%CE%95%CF%80%CE%B9%CE%BA%CE%BF%CE%B9%CE%BD%CF%89%CE%BD%CE%AF%CE%B1%20-%20%CE%A0%CF%81%CF%8C%CF%83%CE%B8%CE%B5%CF%84%CE%BF%20%CF%85%CE%BB%CE%B9%CE%BA%CF%8C/nejm_K-ras%20mutations%20and%20anti-EGFR%20treatment_2008.pdf)
- [karap08/nejm_karapetis_1757sa1.pdf](https://web.archive.org/web/20130514033106/http://www.nejm.org/doi/suppl/10.1056/NEJMoa0804385/suppl_file/nejm_karapetis_1757sa1.pdf)
- [karap08/NCT00079066.json](https://clinicaltrials.gov/api/v2/studies/NCT00079066)
- [karap08/abstract-18003960.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=18003960&retmode=xml)
- [karap08/NCIC-2011-correlative.pdf](https://www.ctg.queensu.ca/docs/newinv/2011/presentations/PlenarySession3StatisticalAnalyses.pdf)
- [karap08/NCIC-CTG-Meyer-2011.pdf](https://www.ctg.queensu.ca/docs/newinv/2011/presentations/NCICCTGOverview-StructureandOpportunitiesforInvestigators.pdf)
- [karap08/FDA-2012-P110030b.pdf](https://web.archive.org/web/20160910160703/http://www.accessdata.fda.gov:80/cdrh_docs/pdf11/P110030B.pdf)
- [karap08/FDA-2018-125084s269arc.pdf](https://web.archive.org/web/20210331204631/https://www.accessdata.fda.gov/drugsatfda_docs/label/2018/125084s269lbl.pdf)
- [karap08/ep-pmid-23030695.json](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:23030695%20AND%20SRC:MED&format=json&resultType=core)
- [karap08/Loree2021.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7785657.1/PMC7785657.1.xml)
- [karap08/Amado-2008-JCO.pdf](https://air.unimi.it/bitstream/2434/349676/2/2008%20Amado%20et%20al%20J%20Clin%20Oncol.pdf)
- [karap08/PMC5557867.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC5557867.1/PMC5557867.1.pdf)
- [karap08/GBA-D717.pdf](https://www.g-ba.de/downloads/92-975-4997/2021-08-01_Informationen-zVT_Nivolumab-D-717.pdf)
- [karap08/eviQ-1681.pdf](https://www.eviq.org.au/getmedia/8f0539d0-f1fd-4803-8b5e-3f41165bd7ad/ID-1681-CRC-Met-Cetuximab-2-weekly-protocol-and-PI.pdf.aspx)
- [karap08/PMC10337749.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10337749.1/PMC10337749.1.pdf)
- [karap08/Stanford-Cox.html](https://web.stanford.edu/class/stats305b/notes/Survival_II.html)
- [karap08/abstract-18946069.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=18946069&retmode=xml)
- [karap08/abstract-19228630.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19228630&retmode=xml)
- [karap08/abstract-19238675.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19238675&retmode=xml)
- [karap08/abstract-19238676.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19238676&retmode=xml)
- [karap08/abstract-19238677.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19238677&retmode=xml)
- [karap08/abstract-19238678.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19238678&retmode=xml)
- [karap08/abstract-19238679.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19238679&retmode=xml)
- [karap08/abstract-19483733.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19483733&retmode=xml)
- [karap08/Jonker-archive20170508.pdf](https://web.archive.org/web/20170508060618/http://www.nejm.org:80/doi/pdf/10.1056/NEJMoa071834)
- [karap08/letters-archive20121202.pdf](https://web.archive.org/web/20121202085934/http://www.nejm.org/doi/pdf/10.1056/NEJMc082346)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3.

```sh
python -I audit.py karap08
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
