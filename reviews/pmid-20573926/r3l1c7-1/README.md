# Severe fatigue was recorded in 3 patients versus 1. The reported P value fits all grades.

Gefitinib or chemotherapy for non-small-cell lung cancer with mutated EGFR
[PMID 20573926](https://pubmed.ncbi.nlm.nih.gov/20573926/)

## How to repeat the audit

The article crosses a file boundary in the public grant archive. Open the first file at PDF pages 18–20 and the second at 1–6. Use the printed pages 2380–2388. The updated report starts on page 4 of final.pdf. The first and last papers in each scan are unrelated.

**Safety.** Transcribed Table 3 entries are in the script under main. For the independent reading in crosscheck.R use the four grade columns in each arm of the printed table. The Python script extracts 39 rows from Supplementary Table 3. It checks both severe percentages for each row, fills the unlisted part of the arm with grade zero, and uses the printed highest-grade grouping. That assumes one maximum grade per person per row and complete ascertainment. Splitting off the one grade 5 event is another sensitivity check.

The Wilcoxon statistic uses pooled midranks, sampling variance adjusted for ties, half a rank-sum unit of continuity adjustment and a two-sided t reference with 226 degrees of freedom. A statistic is compatible if it rounds to the printed number or satisfies the printed inequality. A match to an inequality alone is weak evidence. The program also compares a normal reference, no continuity correction, collapsed grades, Fisher exact tests and four exact rank permutation tests. The latter sum the conditional probabilities with rank deviations at least as large in absolute value, including ties. The historical SAS settings are unknown. A heading error would suffice.

For the 11 or 38 individual severe events I apply Holm’s procedure as a sensitivity analysis. I exclude the row counting people with any severe toxicity. A person can occur on multiple specific rows. The aggregate must come from the last row, never from their sum.

**Follow the table.** The script reads the superseded eviQ HTML table and checks the printed grade counts, severe totals and P values. The Italian evidence tables on p. 16 are image-based. The transcription preserves their order and percentages. These are historical comparisons. Changes to a live page can break a replay. Check source hashes.

**Efficacy.** In Table 2 count each patient once. A test of five categories omits the subtotal. The sensitivity calculation assigns every unknown response against the original result. Neither treatment arm is assumed to have a constant event rate except in the approximate design calculation.

For an ordinary unweighted Kaplan–Meier estimate, let n start, E have observed events by data cutoff and e have an observed event by one year. Moving all n − E censors before or after those e events gives

    1 − e/E ≤ S(1 year) ≤ 1 − e/n

Allow 0.05 percentage points either way for rounding. At least E − e are known later events. At most n − e of the included patients can be event-free at one year. Also allow every excluded patient to take the unfavourable outcome for that arm’s comparison. These are conservative bounds on counts in the trial under the stated assumptions. They are neither confidence intervals nor an estimate of outcomes if switching had been prohibited.

The 2013 update, Table 1, supplies event counts for both cutoffs. The printed 11 early chemotherapy switches would exceed the 10 available censors at the original cutoff if all 11 entered that risk set and stayed censored. Two excluded patients later received the other treatment, according to Watanabe. That makes a population difference possible but does not confirm their switch dates. If the event count were instead 99, the conservative upper count rises from 18 to 19 of 115, still below 21.

**Separate calculation.** Run `Rscript --vanilla crosscheck.R` and compare with `crosscheck-results.txt`. It uses independent manual grade counts from the main paper and explicit ranks, checks both response scenarios and enumerates feasible event counts for both cutoffs. Small differences in printed digits with different versions of R need not change the conclusions.

For the original data a second time point sharpens the conservative floor by at least one. Exactly 21 event-free at one year would require 66 observed events by then, all 27 censored people already off observation by one year, and no further censoring. Conditional survival from one to two years would have to be a whole number divided by 21. The published rounded percentages require 21 × S(2)/S(1) to lie between 21 × 8.35/42.15 and 21 × 8.45/42.05. The interval contains no integer. This extra check assumes both percentages refer to the same ordinary product-limit curve. It does not estimate a treatment effect size.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [maemondo10/article.pdf](https://mhlw-grants.niph.go.jp/system/files/2010/103031/201020081A/201020081A0002.pdf)
- [maemondo10/nejm_maemondo_2380sa1.pdf](https://web.archive.org/web/20220120225031/https://www.nejm.org/doi/suppl/10.1056/NEJMoa0909530/suppl_file/nejm_maemondo_2380sa1.pdf)
- [maemondo10/201020081A0003.pdf](https://mhlw-grants.niph.go.jp/system/files/2010/103031/201020081A/201020081A0003.pdf)
- [maemondo10/nejmoa0909530_disclosures.pdf](https://web.archive.org/web/20220120203403/http://www.nejm.org/doi/suppl/10.1056/NEJMoa0909530/suppl_file/nejmoa0909530_disclosures.pdf)
- [maemondo10/UMIN-C000000376-entry.html](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000000432)
- [maemondo10/UMIN-C000000376-history.html](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_his_list.cgi?recptno=R000000432)
- [maemondo10/final.pdf](https://mhlw-grants.niph.go.jp/system/files/2012/123051/201221033B/201221033B0012.pdf)
- [maemondo10/abstract-22967997.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=22967997&retmode=xml)
- [maemondo10/uncommon.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4132025.1/PMC4132025.1.xml)
- [maemondo10/abstract-22581822.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=22581822&retmode=xml)
- [maemondo10/abstract-25877748.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=25877748&retmode=xml)
- [maemondo10/abstract-21681118.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21681118&retmode=xml)
- [maemondo10/abstract-33734432.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=33734432&retmode=xml)
- [maemondo10/abstract-20942679.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20942679&retmode=xml)
- [maemondo10/abstract-20949670.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20949670&retmode=xml)
- [maemondo10/eviq.html](https://www.eviq.org.au/medical-oncology/respiratory/non-small-cell-lung-cancer-advanced-metastatic/381-nsclc-metastatic-gefitinib-superseded)
- [maemondo10/italy.pdf](https://salute.regione.emilia-romagna.it/ssr/strumenti-e-informazioni/ptr/elaborati/115-raccomandazioni-gefitinib-rev2011/%40%40download/file/Doc%20PTR%20115%20gefitinib%201%20e%202%20linea%2011%20lug2011%20_%20rev%20aprile%202015.pdf)
- [maemondo10/fda-med.pdf](https://web.archive.org/web/20250418211001/https://www.accessdata.fda.gov/drugsatfda_docs/nda/2015/206995Orig1s000MedR.pdf)
- [maemondo10/ich.pdf](https://database.ich.org/sites/default/files/E2A_Guideline.pdf)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3, beautifulsoup4 4.14.3.

```sh
python -I audit.py maemondo10
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
