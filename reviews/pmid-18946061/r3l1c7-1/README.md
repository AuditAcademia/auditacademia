# The cetuximab study reports 394 people. Its survival graphs start with 366.

K-ras mutations and benefit from cetuximab in advanced colorectal cancer
[PMID 18946061](https://pubmed.ncbi.nlm.nih.gov/18946061/)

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
