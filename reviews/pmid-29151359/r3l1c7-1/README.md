# FLAURA’s printed formula gives an upper limit above 21 million. The trial plan gives 0.57.

Osimertinib in Untreated EGFR-Mutated Advanced Non-Small-Cell Lung Cancer
[PMID 29151359](https://pubmed.ncbi.nlm.nih.gov/29151359/)

## The interval gives its own check

See the appendix, printed p. 9 (file p. 10), and the version 3 plan, printed p. 44 (registry file p. 45 or journal protocol file p. 465). I checked all three visually. Some PDF readers lose stacked fractions. Only the appendix puts the upper square root beside 1.96 without division.

Write h for the hazard ratio and L and H for the lower and upper limits. The appendix implies log(h/L) = 1.96 divided by √V, and log(H/h) = 1.96 times √V. Multiplying eliminates the unknown variance. The product must equal 3.8416. The displayed 0.46, 0.37 and 0.57 give 0.04668. Even separately maximizing both distances across rounding bins gives a ceiling below 0.057.

Taking the first two numbers literally illustrates the scale. The appendix produces about 21.2 million for H. The plan uses division twice, giving H = h²/L = 0.57189. This is a check of compatibility. No patient records or original analysis logs were available.

## A conservative landmark test

Figure 1A–C, the US registry and French assessment Table 2 give risk counts and Kaplan–Meier estimates. Use a common month 12 just after removals, ordinary unweighted survival and no exact tie at that landmark. Plan p. 39 gives 30.4375 days per month. Twelve months is 365.25 days on this scale, between integer study days. A different risk-table convention or a date rounded separately needs checking against the trial records.

With r still observed and event-free and d recorded events by that time, the lowest possible survival estimate at fixed r and d occurs if all censoring comes first. The remaining product telescopes to r/(r+d). With 107 controls still at risk and survival at most 0.4235 allowing rounding, at least 146 events had occurred. Even if every censored control was event-free, at most 131 of 277 were event-free. At least 178 of 279 were observed event-free on osimertinib. This bounds the observed cohort comparison, without estimating a new hazard ratio, a confidence limit or protection against assessment error.

## Responses have several definitions

All rates use the global randomized denominators unless a subset is named. Table 2 lists a death row under progression. S5 adds up without that row. EMA Table 24 shows the needed indentation, with five control deaths nested inside 14 progressions. That table also puts the confirmed rates in the first analysis block alongside a test matching the single-visit counts. Its second block explicitly identifies confirmed responses. The program compares the paper, the two registries, German dossier Tables 4-34 to 4-39, French Tables 2–3, Danish submission Table 17 and Japanese Table 21. The latter two and EMA Tables 21, 22 and 24 contain image cells read by hand. The UK sponsor submission, Table 103, gives a third pair of disease-control counts, 271 versus 255. The Austrian report repeats the six response rows. Its 88% among 63 is impossible under ordinary whole-percent rounding. In the Danish submission, first response and confirmed response are different rows. The registry pairs the former wording with numbers matching the latter. In Japan, the duration denominators match central response counts, while the event counts match the investigator groups. This does not identify a particular patient or analysis error.

The Python models omit patient covariates. Intervals are obtained by profiling the binomial likelihood over a common intercept at each fixed log odds ratio. Two-sided likelihood ratio tests use one degree of freedom. The treatment by baseline brain metastasis interaction is exploratory, without multiplicity protection. The sensitivity examples change one binary response, not the observed data. Safety tests are exploratory as well. The sponsor summarized safety descriptively.

The interval and power checks use the planning assumptions, with a conventional one-sided O’Brien–Fleming spending function doubled for the two-sided interim boundary. The exact EAST output was unavailable. The separate base R check can be run with Rscript --vanilla crosscheck.R. It starts from hand-entered aggregate counts.

For the indicator of a new lesion at first progression, compare EMA Tables 21–22. The minimum different labels in each arm is the absolute difference between its two marginal counts. This comparison uses all randomized patients and allows the assessments to refer to different dates. The reader discrepancy does not count false diagnoses. Table 103 in the UK submission gives integers compatible with rounding the products of whole percentages and arm totals. The Kaplan–Meier percentages in EMA Figure 21 and accompanying text need not equal a crude proportion. The way those integers were derived is unknown.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [soria18/article.pdf](https://web.archive.org/web/20200508003413/https://eprints.qut.edu.au/116095/1/__qut.edu.au_Documents_StaffHome_staffgroupB%24_bozzetto_Documents_2018000951.pdf)
- [soria18/NCT02296125-Prot_000.pdf](https://cdn.clinicaltrials.gov/large-docs/25/NCT02296125/Prot_000.pdf)
- [soria18/NCT02296125-SAP_001.pdf](https://cdn.clinicaltrials.gov/large-docs/25/NCT02296125/SAP_001.pdf)
- [soria18/nejmoa1713137_appendix.pdf](https://web.archive.org/web/20220121052720/http://www.nejm.org/doi/suppl/10.1056/NEJMoa1713137/suppl_file/nejmoa1713137_appendix.pdf)
- [soria18/nejmoa1713137_protocol.pdf](https://web.archive.org/web/20220119211124/https://www.nejm.org/doi/suppl/10.1056/NEJMoa1713137/suppl_file/nejmoa1713137_protocol.pdf)
- [soria18/D5160C00007-CSR-synopsis.pdf](https://portal.dimdi.de/data/ctr/O-2712488-1-0-FD1B5D-20181207110648.pdf)
- [soria18/D5160C00007-CSR-addendum.pdf](https://s3.amazonaws.com/ctr-med-7111/D5160C00007/a7df6075-7aaa-4e00-bdcf-10d09e9965bf/5e2fb6e3-858a-4236-98c9-eca32c7f3f3c/D5160C00007RedactedCSRaddendum-v1.pdf)
- [soria18/NCT02296125.json](https://clinicaltrials.gov/api/v2/studies/NCT02296125)
- [soria18/2014-002694-11-results.html](https://www.clinicaltrialsregister.eu/ctr-search/trial/2014-002694-11/results)
- [soria18/nejmoa1713137_disclosures.pdf](https://web.archive.org/web/20220121053135/http://www.nejm.org/doi/suppl/10.1056/NEJMoa1713137/suppl_file/nejmoa1713137_disclosures.pdf)
- [soria18/D5160C00007-FLAURA-Danish-assessment.pdf](https://medicinraadet.dk/media/gnhfec30/baggrund-for-medicinraadets-anbefaling-vedr-osimertinib-til-lungekraeft-vers-1-0_adlegacy.pdf)
- [soria18/german.pdf](https://www.g-ba.de/downloads/92-975-2506/2018-07-03_Modul4A_Osimertinib.pdf)
- [soria18/french.pdf](https://www.has-sante.fr/upload/docs/evamed/CT-18220_TAGRISSO_PIC_EI_AvisDef_CT18220.pdf)
- [soria18/D5160C00007-FLAURA-PMDA-2025.pdf](https://www.pmda.go.jp/drugs_reexam/2025/P20251218001/670227000_22800AMX00385000_B100_1.pdf)
- [soria18/abstract-31439584.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=31439584&retmode=xml)
- [soria18/abstract-31751012.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=31751012&retmode=xml)
- [soria18/abstract-43160340.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=43160340&retmode=xml)
- [soria18/abstract-29320658.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29320658&retmode=xml)
- [soria18/abstract-29595922.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29595922&retmode=xml)
- [soria18/abstract-29595923.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29595923&retmode=xml)
- [soria18/abstract-29595924.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29595924&retmode=xml)
- [soria18/batson.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5426468/fullTextXML)
- [soria18/abstract-30153097.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=30153097&retmode=xml)
- [soria18/EMA-2018-II-0019.pdf](https://www.ema.europa.eu/en/documents/variation-report/tagrisso-h-c-4124-ii-0019-epar-assessment-report-variation_en.pdf)
- [soria18/Austrian-assessment.pdf](https://eprints.aihta.at/1160/1/DSD_HSO_Nr.80.pdf)
- [soria18/NICE-TA654-committee-5.pdf](https://www.nice.org.uk/guidance/ta654/documents/committee-papers-5)
- [soria18/FDA-208065-s008-label.pdf](https://www.accessdata.fda.gov/drugsatfda_docs/label/2018/208065s008lbl.pdf)
- [soria18/FLAURA-CNS-study.pdf](https://lirias.kuleuven.be/retrieve/87f976ce-cb8c-48a5-b779-b60031371768)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3, beautifulsoup4 4.14.3.

```sh
python -I audit.py soria18
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
