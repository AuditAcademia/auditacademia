# IRIS estimated a 34.7% response in the comparison group. Its table records 22.1%.

Imatinib compared with interferon and low-dose cytarabine for newly diagnosed chronic-phase chronic myeloid leukemia
[PMID 12637609](https://pubmed.ncbi.nlm.nih.gov/12637609/)

## Two different questions about 553 people

In Table 4, 47 complete responses plus 75 partial responses give 122 of 553 people assigned combination treatment, or 22.1%. The imatinib group had 408 complete and 63 partial, giving 471 of 553, or 85.2%. Each of the 16 percentages in the table fixes one integer count. All 32 endpoints of the exact binomial intervals reproduce.

Figure 1 instead estimates response by 18 months. Follow-up on the initial treatment stops at crossover or withdrawal for reasons other than progression. Under this analysis the comparison estimate rises to 34.7% and the imatinib estimate to 87.1%. The paper explains both analyses. Their difference is not a rounding error. At the July 2002 cut, only 60 of 553 remained on combination treatment. Among 318 who switched, 41 and 53 had missed response milestones and 25 were reluctant to continue. Early exit could depend on future response even among people who had yet to respond.

We can still answer a sharp question without assuming random censoring. Among the 318 switchers, 177 responded on imatinib. Count every one as a new responder. Even then, only 122 + 177 = 299 comparison patients would have a recorded major response. None of the 11 switchers the other way had a recorded major response on combination therapy. The observed difference is at least (471 − 299)/553 = **31.1 points**. The two groups had different opportunities for response. This bound cannot estimate the effect of forcing patients to remain on their initial treatment.

## Did everyone receive the combination?

No. Cytarabine was due after interferon escalation and 159 assigned patients never received it. The comparator was an active treatment strategy with real difficulty completing it. Counting 159 additional successes, even if none had previously responded, would give only 281 on initial therapy. This is a separate sensitivity test. The overlap with switchers is unknown.

In Table 3 all 168 percentages yield unique integer counts using 551 and 533. Of 84 exploratory Fisher comparisons, adjusting by Holm within the table gives five all-grade excesses with imatinib and 25 with the other regimen. All 14 grade 3–4 differences passing that adjustment favour imatinib. For example, severe fatigue is 6 versus 130, while any superficial edema is 306 versus 49. The rows are selected by frequency, can overlap and reflect unequal observation times. They do not supply an overall count of people harmed.

## Changing the endpoint

The [protocol package](https://www.ebi.ac.uk/biostudies/files/S-EPMC5901965/NIHMS947077-supplement-Protocol.pdf) on PDF pp. 28 and 62 shows how time to treatment failure became progression on November 1, 2000, during enrollment. Originally every crossover counted as failure. Under amendment 2 some were censored. The amendment also removed failure to reach a six-month hematologic response as a reason to switch. Table 2 still records 41 such switches. The amendment required reconsent. Site implementation dates, individual consent and exceptions would distinguish these possibilities. Amendment 3 widened access again.

The January 2002 submission used a 12-month response analysis. The plan on PDF pp. 155 and 163 describes attribution of later responses to the original arm. The European assessment, p. 40, gives 82.6% versus 39.8% ignoring switches. The FDA statistical reviewer on pp. 11 and 18–19 says the interim progression test had no allocated significance level. The original design target of 385 events and the paper’s July 2002 display of 167 are different stages. The paper describes progression by assignment regardless of crossover, while its response curves censor switches. The early FDA findings should not be silently transferred to a later cut.

## Can the progression P value survive unknown event dates?

Use Figure 2, p. 1002. For one interval, start with a at risk, end with b, and let d events occur. Placing all censorings before the events gives the survival multiplier b/(b+d). Putting them last gives (a−d)/a. Multiplication gives the following 18-month bounds.

| Freedom from event | Imatinib | Comparison |
| --- | ---: | ---: |
| Composite | 91.67–92.22% | 72.72–74.42% |
| Accelerated phase or blast crisis | 96.49–96.77% | 91.30–91.92% |

For the conventional unstratified log-rank test, each event contributes at least the imatinib risk count at interval end divided by that count plus the control count at interval start to the expected imatinib total. Its null variance contributes at most 1/4 per event, also allowing ordinary ties. By 18 months the narrower comparison gives at least 29.412 expected against 17 observed among 56 events. Thus z is at least (29.412 − 17)/√14, giving two-sided P at most 0.00091. At 24 months the upper bound is 0.00062. A simple exact test of the counts alone at 18 months gives 0.00362 and ignores follow-up.

This assumes no new entry, compatible risk and event cutoffs and ordinary large-sample inference. It bounds tests on recorded outcomes. By 18 months the displayed counts leave 131 and 201 out of the risk sets without that event. Just 22 more unobserved imatinib events than comparison events by that horizon would tie the crude counts. Their occurrence is unknown.

## Two nearly equal counts with only ten people in common

In the earlier [FDA clinical review, Part 3](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2002/21-335S004_Gleevec_medr_P3.pdf#page=7) the committee identified 26 people with white-cell progression. An alternative rule flagged 27. Ten overlap, leaving 16 only on the first list and 17 only on the second. Other progression criteria may apply to some of the same people.

Table 35 lists 25 and 119 people with progression. The five component rows sum to 24 and 104. Giving some people several reasons cannot raise the number of distinct people above the summed reasons. Also 8, 33 and 38 out of 553 round to 1.4%, 6.0% and 6.9%, versus 1.8%, 5.9% and 6.8% printed. The 1.8% matches ten people with progression at any time in Table 34. The statistical review gives separate 24 versus 103 and 24 versus 117 analyses, both favouring imatinib. Reconstructing both conditional power projections gives 96.9% and 99.3% if future hazards are equal. This is a forecast under the reviewer’s assumptions.

## A decade later

The 2017 flow gives known alive, dead and unknown as 356, 86, 111 versus 288, 100, 165 at ten years. The estimated imatinib survival is 83.3%. Across all allocations of the unknown outcomes, the crude between-arm difference ranges from −17.5 to +32.4 points. Fourteen more deaths among unobserved imatinib patients than unobserved controls would tie the crude totals. An equal death fraction among unknowns would preserve the advantage. These are scenarios, not a correction to the hazard ratio. The 89 and 105 known deaths by trial end extend beyond ten years.

Table S6 lists 62 of 551 patients with neoplasm-related serious events. The paper calls them second neoplasms. Five entries are blast crisis and the notes include two with the original leukemia. The table itself warns that blast crisis represents progression. There are 79 patient-category entries for 62 people. Removing only those two disease categories leaves between 55 and 62 people depending on overlap. The number of distinct new primary tumours is unresolved.

## Treatment response and origin

Page 995 describes kinase activity as necessary and sufficient. References 8–11 are mouse experiments. The fourth explicitly raises additional changes. The drug has several listed targets. The same trial’s 2017 discussion suggests sole dependence in chronic phase and cites a 2012 review. IRIS enrolled patients who already had disease and tested no competing account of initiation.

There is evidence outside IRIS. An archived specimen case report detected the fusion years before presentation. A [2025 study of nine patients](https://www.nature.com/articles/s41586-025-08817-2) inferred rapid expansion several years before diagnosis and explicitly notes it cannot order changes along the shared branch. Earlier low-level transcript detections in healthy adults are a different measurement from a documented expanding clone. Neither literature justifies assigning every case a single sufficient initiating event from the randomized response.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [obr03/article.pdf](https://ucsf-idl-dataset.s3.amazonaws.com/j/g/l/b/jglb0342/jglb0342.pdf)
- [obr03/Hochhaus-2017-IRIS-appendix.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC5901965/NIHMS947077-supplement-Appendix.pdf)
- [obr03/Hochhaus-2017-IRIS-protocol.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC5901965/NIHMS947077-supplement-Protocol.pdf)
- [obr03/NCT00006343.json](https://clinicaltrials.gov/api/v2/studies/NCT00006343)
- [obr03/21-335S004_Gleevec_medr_P3.pdf](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2002/21-335S004_Gleevec_medr_P3.pdf)
- [obr03/arch-FDA-Gleevec-2002-stat.pdf](https://web.archive.org/web/20160324143706/http://www.accessdata.fda.gov/drugsatfda_docs/nda/2002/21-335S004_Gleevec_statr.pdf)
- [obr03/EMA-Glivec.pdf](https://www.ema.europa.eu/en/documents/scientific-discussion/glivec-epar-scientific-discussion_en.pdf)
- [obr03/EMA-Glivec-PI.pdf](https://www.ema.europa.eu/en/documents/product-information/glivec-epar-product-information_en.pdf)
- [obr03/abstract-12783372.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=12783372&retmode=xml)
- [obr03/abstract-16627756.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=16627756&retmode=xml)
- [obr03/druker-06.pdf](https://ucsf-idl-dataset.s3.amazonaws.com/f/g/l/b/fglb0342/fglb0342.pdf)
- [obr03/PMC2791923-0941669.pdf](https://web.archive.org/web/20250206060757/https://pmc.ncbi.nlm.nih.gov/articles/PMC2791923/pdf/0941669.pdf)
- [obr03/Hochhaus-2017.pdf](https://diposit.ub.edu/server/api/core/bitstreams/19f54e14-0154-486e-a375-3d8b2a247bd0/content)
- [obr03/abstract-21747082.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21747082&retmode=xml)
- [obr03/PMC4784255-article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4784255.1/PMC4784255.1.xml)
- [obr03/PMC4107422-article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4107422.1/PMC4107422.1.xml)
- [obr03/abstract-2406902.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2406902&retmode=xml)
- [obr03/abstract-2179728.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2179728&retmode=xml)
- [obr03/abstract-2204061.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2204061&retmode=xml)
- [obr03/abstract-1691092.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=1691092&retmode=xml)
- [obr03/abstract-7579406.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=7579406&retmode=xml)
- [obr03/PMC10977336-article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10977336.1/PMC10977336.1.xml)
- [obr03/PMC12018454-article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12018454.1/PMC12018454.1.xml)
- [obr03/abstract-40205062.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=40205062&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3.

```sh
python -I audit.py obr03
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
