# Romond’s text reverses the four-year survival rates. The curves put trastuzumab ahead.

Trastuzumab plus adjuvant chemotherapy for operable HER2-positive breast cancer
[PMID 16236738](https://pubmed.ncbi.nlm.nih.gov/16236738/)

## Which group survived longer?

Read the two sentences on p. 1679 in order. The authors give three-year survival with trastuzumab first, then control. They give the four-year rates in the same stated order, 86.6% then 91.4%. That puts treatment behind by 4.8 percentage points. Figure 2B puts it ahead by exactly that much.

I measured the heights of the drawn paths where they cross the four-year guide. On the graph's own scale the upper path reads about 91.5% and the lower about 86.7%. The labels connect the upper curve to treatment. [New Zealand's assessment, Table 6](https://www.pharmac.govt.nz/assets/tar-75-trastuzumab-and-75b.pdf#page=11) gives treated patients 91.4%. At that time only 82 and 83 remained at risk. The authors' three-year gap of 2.5 points is compatible with separately rounded 94.3% and 91.7%.

The primary result is much less ambiguous. Add the five first-event rows, within each trial first. Treated women had 83 + 50 = 133 events. Controls had 171 + 90 = 261. The 7.59-point crude gap and the estimated three-year disease-free survival gain of 11.8 points answer different questions. The latter accounts for incomplete observation. The trial hazard ratio was 0.48. Rebuilding it exactly would require event dates and the numbers at risk by stratum.

## Which event counted first?

The body of the article attributes the imbalance in isolated first brain metastases to earlier failures elsewhere in controls. Here is what the reported counts actually identify.

| Events recorded | Assigned concurrent trastuzumab | Control |
| --- | ---: | ---: |
| B-31 isolated brain event first | 21 of 864 | 11 of 872 |
| N9831 isolated brain event first | 12 of 808 | 4 of 807 |
| Both trials, isolated first | 33 of 1,672 | 15 of 1,679 |
| B-31 including other brain involvement | 28 of 864 | 35 of 872 |

The combined crude comparison gives exploratory two-sided Fisher P = 0.00878. In B-31 the wider definition brings in 7 more treated cases and 24 more controls. We need the individual sequences, simultaneous sites, observation times and deaths to know why. The other trial lacks a comparable wider count here. If it had no additional cases, the combined totals would be 40 and 39. Two additional control cases and no additional treated cases would give 40 and 41 instead. Neither example is a patient reconstruction.

I also tested three apparent table discrepancies. Tables 2 and 3 give 90 versus 96 distant recurrences on treatment, 174 versus 193 on control. The appendix explicitly allows earlier events for the latter analysis. The 13 rows in Table 4 include contralateral breast cancer and sum correctly. All 29 Table 1 rows including the ineligibility row agree with the four columns and rounded percentages.

## One schedule comparison supplied another's controls

[Olson et al. 2013, Tables 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3660080/) report 125 of 4,921 versus 78 of 4,099 with central nervous system involvement at first recurrence. In [Perez et al. 2011, Figure 1 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3236650/) the same sequential arm appears twice. The comparison against chemotherapy alone gives 15 of 1,097. The comparison against concurrent treatment gives 19 of 954. Recruitment windows and follow-up restrictions differ. The latter comparison excludes patients enrolled while the concurrent arm was closed. Follow-up truncation applies to entrants in the last three months for one comparison and the last year for the other.

Olson uses the 21 of 1,087 controls from panel A and both treatment counts from panel B, 19 of 954 and 26 of 949. This mixes comparisons. The fixed-effect Mantel–Haenszel calculation reconstructs the reported 1.35 (1.02–1.78), P = 0.038. Conventional inverse variance on log risk ratios gives 1.34 (1.01–1.78), P = 0.041. The Methods mention inverse variance. Only the analysis commands would settle the exact implementation.

Holding the other three trials fixed, using just the matched N9831 sequential comparison gives 1.22 (0.90–1.63), P = 0.197. Substituting the concurrent comparison from the [joint report, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3164242/) gives 1.43 (1.07–1.91), P = 0.015. Merely exchanging the sequential row but retaining the mixed follow-up gives P = 0.082. Dropping B-31 gives P = 0.241. These are sensitivity tests. They change the schedule or follow-up, and they do not establish a schedule interaction.

There is another denominator issue. The 2013 table labels its final column as recurrences. Its B-31 entries count local, regional or distant recurrence. Its N9831 entries of 225, 174 and 139 are **all disease-free survival events** from the two panels, including other cancers and deaths. Using the mixed column in a DerSimonian–Laird calculation reproduces the reported 1.85 (1.24–2.76), P = 0.00256. That analysis selects participants on outcomes after assignment. It cannot identify the direct effect of treatment on brain disease.

## Later evidence preserves a distinction

[EBCTCG 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8324484/), supplementary PDF pp. 19 and 33, counts brain involvement at the first **distant** recurrence, including simultaneous sites and ignoring earlier local disease. It uses longer observation and more trials. The adjusted totals count two shared control groups twice for balance. Subtract 1,697 and 1,066 from 8,299 + 8,328 to recover 13,864 distinct women.

From reported log-rank totals, exp(−7.5/78.7) = 0.91 (0.73–1.13) for the brain endpoint versus 0.60 (0.55–0.65) outside it. Excluding B-31 and both N9831 rows leaves five trials. Their rounded contributions give 0.86 (0.64–1.15) and 0.63 (0.57–0.70). An outside-brain benefit remains clear. This endpoint cannot tell us who ever developed brain metastasis.

## What the enrollment and safety records change

- The 3,351 analyzed had follow-up among 3,676 in the eligible comparisons. 161 treated and 164 controls were pending. Of 9 and 31 who declined therapy, 1 and 12 had follow-up. Even if all pending controls stayed event-free, it would take 127 first events among the 161 pending treated women to reverse the crude ordering. This bound ignores time. Later regulatory populations include additional enrollment.
- For B-31 cardiac exclusion, p. 1674, the 2011 joint report p. 3368 and [2014 report p. 3745](https://pmc.ncbi.nlm.nih.gov/articles/PMC4226805/) specify hypertrophy on echocardiography. [The registry](https://clinicaltrials.gov/study/NCT00004067) and the April 2010 protocol §5.4.10 specify EKG. They are different tests. The original screening forms and version history could establish what applied. This is separate from monitoring ejection fraction.
- Of 1,159 starters in the discontinuation summary, 364 stopped early, 218 for a cardiac reason including asymptomatic changes. The serious three-year cardiac figures measure a narrower endpoint in an eligible group. B-31 gives 4.1% versus 0.8% and N9831 2.9% versus 0%.
- The primary threshold is 0.0001 on p. 1677 versus 0.001 two-sided in EMA's assessment. Later plans give 0.0005 one-sided. The observed P cleared both. A six-test Holm sensitivity on the secondary rows of Table 3 gives 0.045 for overall survival. This does not adjust for repeated looks.

## Which patients appear again?

In 2011 the 2,028 treated minus 1,739 alive without disease gives 289 by status. Table 2 has 290 people and 291 component entries. A person alive without disease could have had an earlier event, and concurrent first events could populate two categories. Controls give 489 all three ways. In 2014 the B-31 header says 2,101 while its arms give 1,047 + 1,055 = 2,102, consistent with the text. The earlier report had 1,046 controls.

The definitive analysis was triggered by reporting a 710th death. FDA lists 707 in June 2012, including 289 treated deaths. The September publication dataset has 704 including 286 treated deaths. The 418 control deaths agree. A separate B-31 flow diagram in [Cecchini et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4713289/) accounts for a population difference of exactly 17 without follow-up, 2,119 versus 2,102. It does not explain three fewer deaths. Reconciliation needs both dated analysis lists. The two estimated death hazard ratios, 0.64 and 0.63, are close.

The randomized treatment effect addresses women already diagnosed and selected by a test. These data cannot establish what initiated their tumours. A separately recruited [B-47 trial](https://pubmed.ncbi.nlm.nih.gov/31821109/) found no improvement on its invasive disease-free endpoint in its lower-expression, nonamplified population (HR 0.98, 95% CI 0.76–1.25). Neither comparison isolates a molecular mechanism.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [rom05/article.pdf](https://artefacts-discovery.researcher.life/full_text/DA-2/c9/c9759c41b11730f4b305e1093dd43847/full_text/57db887ff8dd8ee0cfbf1fedf7db824c.pdf)
- [rom05/nejm_romond_1673sa1.pdf](https://web.archive.org/web/20220121043058/http://www.nejm.org/doi/suppl/10.1056/NEJMoa052122/suppl_file/nejm_romond_1673sa1.pdf)
- [rom05/Perez-2014-Protocol1-N9831.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC4226805/supp_JCO.2014.55.5730_Protocol1_JCO.2014.55.5730.pdf)
- [rom05/Perez-2014-Protocol2-B31.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC4226805/supp_JCO.2014.55.5730_Protocol2_JCO.2014.55.5730.pdf)
- [rom05/NCT00004067.json](https://clinicaltrials.gov/api/v2/studies/NCT00004067)
- [rom05/NCT00005970.json](https://clinicaltrials.gov/api/v2/studies/NCT00005970)
- [rom05/PMC3164242-zlj3366.pdf](https://web.archive.org/web/20250117153813/https://pmc.ncbi.nlm.nih.gov/articles/PMC3164242/pdf/zlj3366.pdf)
- [rom05/PMC4226805-zlj3744.pdf](https://web.archive.org/web/20250206032650/https://pmc.ncbi.nlm.nih.gov/articles/PMC4226805/pdf/zlj3744.pdf)
- [rom05/NZ-PHARMAC-75.pdf](https://www.pharmac.govt.nz/assets/tar-75-trastuzumab-and-75b.pdf)
- [rom05/EMA-Herceptin-53.pdf](https://www.ema.europa.eu/en/documents/variation-report/herceptin-h-c-278-ii-0053-epar-assessment-report-variation_en.pdf)
- [rom05/arch-FDA-Herceptin-2014-cross.pdf](https://web.archive.org/web/20170301042224/http://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/103792Orig1s5311CrossR.pdf)
- [rom05/FDA-2014-s5311-MedR.pdf](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/103792Orig1s5311MedR.pdf)
- [rom05/FDA-Herceptin-PI-2024.pdf](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/103792s5354lbl.pdf)
- [rom05/EMA-Herceptin-PI.pdf](https://www.ema.europa.eu/en/documents/product-information/herceptin-epar-product-information_en.pdf)
- [rom05/NRG-BMI-PMC4713289-ia.pdf](https://web.archive.org/web/20241220044124/https://pmc.ncbi.nlm.nih.gov/articles/PMC4713289/pdf/nihms734571.pdf)
- [rom05/sequential.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=22042958&retmode=xml)
- [rom05/olson.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=23463626&retmode=xml)
- [rom05/PMC8324484.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8324484.1/PMC8324484.1.pdf)
- [rom05/PMC8324484-mmc1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8324484.1/mmc1.pdf)
- [rom05/b47.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=31821109&retmode=xml)
- [rom05/press.html](https://www.sciencedaily.com/releases/2005/04/050427134313.htm)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3.

```sh
python -I audit.py rom05
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
