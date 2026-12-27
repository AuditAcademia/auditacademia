# More tumors shrank on gefitinib. More stayed controlled on chemotherapy when stable disease counted.

Gefitinib or carboplatin-paclitaxel in pulmonary adenocarcinoma
[PMID 19692680](https://pubmed.ncbi.nlm.nih.gov/19692680/)

## What the same 1,217 outcomes say

Supplementary Table 3 counts complete and partial responses. That gives gefitinib an advantage of 262/609 minus 196/608, or 10.78 percentage points. Stable disease alone is 182/609 versus 286/608, a gap of −17.15 points. Add those two differences to get the disease-control difference of −6.37 points. The same table prints both outcomes correctly. They answer different questions and neither gives duration. The randomized progression-free endpoint remains primary.

For each outcome independently, assign 0 through 36 of the unevaluable patients on gefitinib and 0 through 56 on chemotherapy a favourable result. That makes 37 × 57 = 2,109 pairs of totals. Even 480/609 is below 482/608. Even 252/608 is below 262/609. These are bounds on the completed counts, separate from sampling uncertainty. Newcombe intervals combine Wilson limits. Two-sided Fisher tests, the difference between the two response differences and all time-window checks here are exploratory. There was no adjustment across these additional questions.

## How much progression-free time had accrued?

The original study explicitly notes the crossing and reports supportive tests. A pooled hazard ratio is a summary over follow-up. Converting 0.74 to 1/0.74 − 1, about 35% more time, needs an assumption the sponsor synopsis immediately qualifies. To check elapsed time directly, integrate the proportion alive without progression from assignment to a stated horizon. Subtract chemotherapy from gefitinib. A crossing at about six months stops the early deficit from increasing. It takes several more months for the positive area to offset it.

I used two readings of the same published plot. Neither gives the trial event file.

- The original is split between two public Japanese government archive PDFs. The script renders Figure 2, PDF page 18 of the first file (journal p. 953). It measures separations between the two traces in a hand-specified region. Panel A uses the direction described in the paper and the visually identified crossing. Three ink thresholds, three edge rules and three nearby crossing locations give 27 settings. The ranges describe reading sensitivity conditional on the axes, windows and orientation. They are not confidence intervals. I favour the plot's printed estimates for fixed-time probabilities.
- Independently of my pixel readings, Argyropoulos and Unruh published reconstructed times. Using their file codes, product-limit integration gives −0.51 month by month 6 and +0.41 by month 12. Its nominal 12-month interval includes zero. The interval treats the reconstructed times as observed and omits digitization uncertainty. The arms have 965 reconstructed events in total versus 950 actual. The zero of the integrated contrast near month 10 is descriptive. Splitting at six months conditions the later contrast on remaining at risk.

## Follow the labels and counts

The PLOS S1 and S2 captions give the reverse treatment labels from their S1 Text import and coding near lines 543–550. I read that listing and fitted my own unadjusted Cox model with Efron handling of ties. The script sums absolute deviations over the 14 printed risk counts for both possible assignments. The code mapping wins 7 to 441. It reproduces the later paper's 0.73. The caption mapping gives its reciprocal. Neither is a refit of the original adjusted model.

The FDA statistical review of gefitinib, PDF pp. 17–19 and 24, describes 92 events and placebo. Compare its Table 7 and Figure 2B of the original. The numbers and model description fit an earlier FDA review for a different drug. The earlier document has a poorly encoded text layer. I read the lanreotide pages visually, transcribed the counts, and checked them against the separate CLARINET registry. The script cannot verify the text on that image for you.

There is also an independent check on 92. In an ordinary unweighted Cox fit with one binary treatment indicator, each event contributes at most 1/4 to its information because p(1 − p) ≤ 1/4. Nuisance adjustment cannot increase the information beyond this bound. With D events the usual model-based standard error is at least 2/√D, so a two-sided 95% log-Wald interval has upper/lower ratio at least exp(4 × 1.96/√D). Even the widest rounding of 0.36 to 0.64 needs at least 173 events. This argument concerns that interval construction only. It cannot recover the original analysis.

## Limits

A later report in the same people, a reread of a scan and a second calculation from the same graph do not add independent participants. Separate randomized comparisons test the positive subgroup. The trial cannot assign a cause to the original tumour. The registry search is a dated snapshot and its totals can change. No downloaded analysis code was executed.

See also [the sponsor’s April 2009 announcement](https://www.astrazeneca.com/media-centre/press-releases/2009/IRESSA-Gefitinib-Recommended-for-Approval-23042009.html) for its explicit early and late qualifications.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [mok09/article.pdf](https://mhlw-grants.niph.go.jp/system/files/2009/093041/200924023A/200924023A0006.pdf)
- [mok09/nejm_mok_947sa1.pdf](https://web.archive.org/web/20150908204453/http://www.nejm.org/doi/suppl/10.1056/NEJMoa0810699/suppl_file/nejm_mok_947sa1.pdf)
- [mok09/200924023A0007.pdf](https://mhlw-grants.niph.go.jp/system/files/2009/093041/200924023A/200924023A0007.pdf)
- [mok09/NCT00322452.json](https://clinicaltrials.gov/api/v2/studies/NCT00322452)
- [mok09/ipass-sponsor.html](https://www.astrazenecaclinicaltrials.com/study/D791AC00007/)
- [mok09/CSR-D791AC00007.pdf](https://filehosting.pharmacm.com/DownloadService.ashx?client=CTR_MED_6111&studyid=413&filename=CSR-D791AC00007.pdf)
- [mok09/CSR-D791AC00007A.pdf](https://filehosting.pharmacm.com/DownloadService.ashx?client=CTR_MED_6111&studyid=413&filename=CSR-D791AC00007A.pdf)
- [mok09/fda-stat.pdf](https://web.archive.org/web/20250417170708/https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/206995Orig1s000StatR.pdf)
- [mok09/cross.pdf](https://web.archive.org/web/20241006071837/https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/206995Orig1s000CrossR.pdf)
- [mok09/lanreotide.pdf](https://web.archive.org/web/20250331165235/https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/022074Orig1s011.pdf)
- [mok09/clarinet.json](https://clinicaltrials.gov/api/v2/studies/NCT00353496)
- [mok09/ema.pdf](https://www.ema.europa.eu/system/files/documents/assessment-report/wc500036361_en.pdf)
- [mok09/nice-0.pdf](https://www.nice.org.uk/guidance/TA192/documents/lung-cancer-nonsmallcell-first-line-gefitinib-final-appraisal-determination-astrazeneca-additional-information-sent-in-response-to-the-appraisal-consultation-document2)
- [mok09/nice-1.pdf](https://www.nice.org.uk/guidance/ta192/documents/lung-cancer-nonsmallcell-first-line-gefitinib-acd-erg-report2)
- [mok09/gam.xml](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0123784&type=manuscript)
- [mok09/gam3.txt](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0123784.s003&type=supplementary)
- [mok09/gam4.txt](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0123784.s004&type=supplementary)
- [mok09/gam5.txt](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0123784.s005&type=supplementary)
- [mok09/trial-counts.json](https://clinicaltrials.gov/api/v2/studies?query.intr=gefitinib&query.cond=non+small+cell+lung+cancer&filter.overallStatus=COMPLETED&pageSize=1000&fields=NCTId%2CBriefTitle%2CHasResults%2CStudyType&countTotal=true)
- [mok09/abstract-21670455.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21670455&retmode=xml)
- [mok09/abstract-24361280.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=24361280&retmode=xml)
- [mok09/abstract-28212993.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=28212993&retmode=xml)
- [mok09/abstract-22011650.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=22011650&retmode=xml)
- [mok09/abstract-25014687.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=25014687&retmode=xml)
- [mok09/abstract-36076157.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=36076157&retmode=xml)
- [mok09/abstract-33734432.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=33734432&retmode=xml)
- [mok09/abstract-19692681.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19692681&retmode=xml)
- [mok09/abstract-20018971.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20018971&retmode=xml)
- [mok09/abstract-20050212.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20050212&retmode=xml)
- [mok09/abstract-20050213.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20050213&retmode=xml)
- [mok09/trial-1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15118073&retmode=xml)
- [mok09/trial-11.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15118125&retmode=xml)
- [mok09/trial-12.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20573926&retmode=xml)
- [mok09/trial-66.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20022809&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3.

```sh
python -I audit.py mok09
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
