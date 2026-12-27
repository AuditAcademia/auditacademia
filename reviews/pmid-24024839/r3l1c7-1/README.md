# Douillard reports a BRAF survival difference in 26 patients. All 26 tested negative for BRAF.

Panitumumab-FOLFOX4 treatment and RAS mutations in colorectal cancer
[PMID 24024839](https://pubmed.ncbi.nlm.nih.gov/24024839/)

## Start with one sentence, then count

Page 1031 describes a survival difference by BRAF status within patients with NRAS exon 3 mutations. Table S1 gives no BRAF-positive patient among the 26 with that NRAS result. All 26 have a recorded BRAF negative result. The converse is also checkable. All 53 BRAF-positive patients have a negative NRAS exon 3 result.

In NRAS exon 3 order negative, positive and failed, the BRAF negative, positive and failed cells are (538,53,19), (26,0,0) and (2,0,3). Only the last three double failures could hide joint positives in these 641 if recorded results are taken as fixed. They cannot supply an observed survival comparison. Restricting to the 26 makes the BRAF predictor constant in every risk set. In a Cox model the common exponential factor cancels at every event. Its coefficient has no information. This is a missing contrast even with perfect follow-up.

Supplementary Figure S7 shows separate rows. The BRAF comparisons involve 309 and 310 people, the two NRAS exon 3 rows 319 and 317. The European assessment pp. 13–14 gives the same BRAF estimates in the broader exon 2 negative cohort. Juxtaposing two separate results would explain the prose. Al-Shamsi et al. repeat that narrow wording in a paragraph citing reference 39. I found no separate data supporting it there.

## Which marker question did each patient answer?

I independently parsed the six additional tests for all 641 records, including failures and a row with two calls in one field. All six sets of Table 1 totals match. A positive is sufficient to classify a sample, while a negative requires all relevant results. Among the 656 originally negative, 641 have rows, 639 have some new information, 620 have definitive RAS status, 606 have both definitive statuses and 602 have complete tests. Of 108 newly RAS-positive patients, one has no BRAF result. The 440 previously positive were not retested. Thus 1,047 is the correct number classifiable on whether either marker was positive. Only 606 have both statuses separately known.

## Follow the same people through time

Panels S2 and S3, Table 2 and Figure 2 are transcribed with the combination arm first. The Japanese filing PDF pp. 96 and 98 has the parent progression counts. PRIME synopsis PDF pp. 4–5 gives the earlier death counts. The European assessment Tables 2–4 includes the updated cut. The date in the paper for primary survival is one day later than in the synopsis. Primary residuals assume these denote the same cut.

Subtracting classified groups leaves 15 and 21 participants with 2 and 9 recorded primary deaths, then 6 and 15. I enumerated allocations from those with deaths by the primary cut, deaths added later and no death recorded by the update. All 73,500 integer patterns keep arm and earlier event history fixed. Assigning nine combination patients without recorded deaths at the update and one control with a death at the first cut to the newly positive group would reverse both crude differences. Ten is the minimum across these scenarios. These are extreme sensitivity checks. The counts are not equiprobable, and absence of a recorded death is not proof of surviving to the cut. Nothing here refits a hazard ratio.

To check central response I first reproduced the four registry rates and their eight exact interval endpoints at two decimal places. I then enumerated group counts giving the European assessment’s rounded rates and exact intervals. Requiring the parent numbers of responses and measurable patients to reconcile narrows 40% to 19/48 or 20/50 and 54% to 30/56. This is conditional on identical assessment sets, dates and exact binomial intervals. Even without those assumptions the official rates document responses in both arms. The incremental effect of adding a drug is a separate question.

## Statistical checks

For a hazard ratio H with reported 95% limits L and U, the approximate standard error of log H is log(U/L) divided by 3.919928. I used the difference of log ratios over the root sum of squared errors for independent subgroups. These are checks against reported stratified tests. Within the combined positive group the updated HR 1.21 gives P about 0.0388. Comparing it with 0.77 in the negative group gives 0.000788. Table 2 prints 0.04 and 0.001 in adjacent columns. The latter follows the within-group estimate into Udar et al. p. 2009.

Table 4 gives worst grades and discontinuations. The serious-event contrast in positives remains below 0.01 after multiplying by 16 for eight rows in each of two marker groups. A direct comparison of absolute gaps gives a much weaker result. Reasons for discontinuation overlap by 7, 3, 7 and 1 people if the two reasons cover the union. Adding those rows as independent people would overcount.

For Udar I rechecked 441 paired samples and a 528-person later panel cohort, all 78 binary count/percent cells in supplement Table S2 and every possible common denominator up to 1,183 for Table S4. The 13 baseline comparisons are descriptive. Unavailable comparators need not imply disagreement. FDA P160038 pp. 38–40 give two overlapping analysis sets. Including valid results outside the primary quality rule changes the strength of the survival interaction and does not provide an independent replication.

## Input editions

Place the downloaded originals together. Use NEJMoa1305275-combined.pdf for the 39-page article and appendix, NCT00364013.json for registry, alshamsi-2015.html for the review, PMC6153611.1.pdf and 432_2018_2688_MOESM1_ESM.pdf for Udar, and FDA-2017-P160038B.pdf for the diagnostic assessment. The individual article and appendix entries refer to the corresponding sections of the combined source. The script extracts their contents directly from that combined file. Other material entries support manually transcribed or checked results. Use the identified versions since registry and web pages can change. Run Rscript --vanilla crosscheck.R for an independent check of the central arithmetic.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [douil13/article.pdf](https://publicationslist.org/data/richard.williams/ref-53/Douillard-RAS%20Mutations%20in%20PRIME%20Study-NEJM-2013.pdf)
- [douil13/20050203-MRT-KRAS-retesting-synopsis.pdf](https://www.clinicaltrialsregister.eu/ctr-search/rest/download/result/attachment/2006-000170-70/1/16791)
- [douil13/nejmoa1305275_protocol.pdf](https://web.archive.org/web/20150217204421/http://www.nejm.org/doi/suppl/10.1056/NEJMoa1305275/suppl_file/nejmoa1305275_protocol.pdf)
- [douil13/NEJMoa1305275-appendix.pdf](https://publicationslist.org/data/richard.williams/ref-53/Douillard-RAS%20Mutations%20in%20PRIME%20Study-NEJM-2013.pdf)
- [douil13/20050203-PRIME-synopsis.pdf](https://portal.dimdi.de/data/ctr/O-2670528-1-0-C83923-20150630150351.pdf)
- [douil13/NEJMoa1305275-combined.pdf](https://publicationslist.org/data/richard.williams/ref-53/Douillard-RAS%20Mutations%20in%20PRIME%20Study-NEJM-2013.pdf)
- [douil13/nejmoa1305275_disclosures.pdf](https://web.archive.org/web/20220121195113/https://www.nejm.org/doi/suppl/10.1056/NEJMoa1305275/suppl_file/nejmoa1305275_disclosures.pdf)
- [douil13/NCT00364013.json](https://clinicaltrials.gov/api/v2/studies/NCT00364013)
- [douil13/NEJMc1312697-archive20141102.pdf](https://web.archive.org/web/20141102032755/http://www.nejm.org:80/doi/pdf/10.1056/NEJMc1312697)
- [douil13/ep-pmid-20921465.json](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:20921465%20AND%20SRC:MED&format=json&resultType=core)
- [douil13/ep-pmid-24718886.json](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:24718886%20AND%20SRC:MED&format=json&resultType=core)
- [douil13/EMA-2013-367675.pdf](https://www.ema.europa.eu/en/documents/variation-report/vectibix-h-c-741-ii-0050-epar-assessment-report-variation_en.pdf)
- [douil13/PMDA-Vectibix-K107_2.pdf](https://www.pmda.go.jp/drugs/2010/P201000024/400256000_22200AMX00307_K107_2.pdf)
- [douil13/HC-Vectibix-63326.pdf](https://pdf.hres.ca/dpd_pm/00063326.PDF)
- [douil13/HAS-CT13386-2014-en.pdf](https://www.has-sante.fr/upload/docs/application/pdf/2015-03/vectibix_en_ct13386.pdf)
- [douil13/alshamsi-2015.html](https://jgo.amegroups.org/article/view/4116/html)
- [douil13/FDA-2012-P110027b.pdf](https://web.archive.org/web/20170209052009/http://www.accessdata.fda.gov/cdrh_docs/pdf11/P110027b.pdf)
- [douil13/FDA-2017-P160038B.pdf](https://web.archive.org/web/20220124143420/https://www.accessdata.fda.gov/cdrh_docs/pdf16/p160038b.pdf)
- [douil13/FDA-2021-125147s210lbl.pdf](https://web.archive.org/web/20220125093546/https://www.accessdata.fda.gov/drugsatfda_docs/label/2021/125147s210lbl.pdf)
- [douil13/PMC6153611.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6153611.1/PMC6153611.1.pdf)
- [douil13/432_2018_2688_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6153611.1/432_2018_2688_MOESM1_ESM.pdf)
- [douil13/PMC7263311.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7263311.1/PMC7263311.1.pdf)
- [douil13/aqw209_supp.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7263311.1/aqw209_supp.pdf)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3.

```sh
python -I audit.py douil13
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
