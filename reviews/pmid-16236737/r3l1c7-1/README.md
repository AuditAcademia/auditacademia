# HERA reported benefit in every subgroup. The tumour grade comparison leaves out 260 women.

Trastuzumab after adjuvant chemotherapy in HER2-positive breast cancer
[PMID 16236737](https://pubmed.ncbi.nlm.nih.gov/16236737/)

## Where did 260 women go?

The discussion on p. 1670 says disease-free survival improved in all subgroups. Count the rows of Figure 3. All 32 estimates lean toward treatment. Eight intervals reach or cross a hazard ratio of one. The same participants appear repeatedly in different comparisons.

In the grade comparison, there are only two rows.

| Histological grade | Women | First events on treatment | First events on observation |
| --- | ---: | ---: | ---: |
| 3 | 2,027 | 93 | 136 |
| 2 | 1,100 | 26 | 70 |
| Outside these rows by subtraction | 260 | 8 | 14 |
| Entire comparison | 3,387 | 127 | 220 |

Table 1 accounts for all 260. There were 87 women with grade 1 disease, 151 with grade unassessed and 22 missing. The 22 events by subtraction cannot be assigned exclusively to grade 1. A later FDA analysis (PDF p. 265) gives a grade 1 hazard ratio of 1.17, interval 0.29–4.73, in a **different** set of 75 women. The interval allows large effects in either direction.

The European assessment, Table 9, prints 1,749 for unassessable grade. With 3,218 known grades in 3,386 people, this is impossible. Its p. 9 and FDA Tables 6 and 31 give 77 + 72 = 149, with another 19 grade entries missing. That accounts for everyone in the later comparison.

## The result that survives

The six first-event counts are 17 + 10 + 85 + 6 + 3 + 6 = 127 versus 37 + 13 + 154 + 7 + 6 + 3 = 220. The 347 events plus 128 in the longer-duration arm give the planned 475. The two-arm primary result crosses even the stricter interim boundary. The risk sets at two years are down to 268 and 224. Reading the curves at that time gives about 85.75% and 77.51%, close to 85.8% and 77.4%. The resulting 8.4-point published advantage differs from the crude 5.50-point gap over variable follow-up.

The 95% interval for the two-year difference on p. 1668 spans 2.1–14.8 points. Even allowing whole-number rounding of the arm limits, the widest half-width using independent symmetric normal intervals is √(3.5² + 4²) = 5.32, below 6.30. Subtracting opposite endpoints of two plausible unrounded marginal intervals can reproduce the span. That would be conservative under ordinary independent normal errors. The calculation method matters. This is a diagnostic with assumptions, not recovery of the original standard errors.

[NCT00045032, outcomes 3 and 4](https://clinicaltrials.gov/study/NCT00045032?tab=results) distinguishes the monitoring analysis from a cleaned comparison. The latter gives 85.80% versus 78.18%, a 7.62-point difference. Controls have one fewer reported event, 219 versus 220. Death counts also changed. The Japanese assessment also reports the cleaned percentages.

Could changing only one event to censoring at the same date account for the increase? Before two years at least 224 women have to remain at risk. If d fail out of r, relabelling one multiplies that survival step by (r − d + 1)/(r − d), at most 225/224 before the horizon. Moving from 77.4% to 78.18% takes at least 78.175/77.45 = 1.00936 after rounding. Even (225/224)² is only 1.00895. This argument assumes the stated survivors at the horizon remain after the changed event, including any tie, and everyone else's dates and risk sets stay fixed. Updates to dates or follow-up can change many factors. The registry also gives 73.60% for controls in the other duration comparison. These numbers should travel with their data versions.

## Three probabilities that look like Fisher tests

This discrepancy belongs to the [FDA clinical review, PDF p. 99, Table 32](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2008/103792Orig1s5175.pdf#page=99). It concerns left ventricular ejection fraction (LVEF) among women aged 65 and over in the later safety file.

| Cardiac outcome | Treated of 120 | Observed of 114 | Printed | Probability of this table | Upper tail | Two-sided Fisher |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Significant decline | 6 | 3 | 0.1771 | 0.1771 | 0.2757 | 0.5005 |
| Decline of at least 10 | 18 | 10 | 0.0557 | 0.0557 | 0.1024 | 0.1620 |
| LVEF below 50% | 11 | 4 | 0.0464 | 0.0464 | 0.0654 | 0.1085 |

For the last row the probability of exactly this allocation is C(120,11) × C(114,4) / C(234,15) = 0.046379. Fisher’s two-sided test adds the probabilities for treated counts 0–4 and 11–15. The comparison no longer clears 0.05. With these margins a rule rejecting on single-table probability below 0.05 would reject 10.85% of the time under the conditional null.

In younger women the second row has 579 events among 3,152 women. Even the **most probable** table has probability only 0.03668. The single-table rule would reject every possible allocation. All three younger rows nevertheless satisfy the printed threshold under valid two-sided tests. The older group is small, the regulator urges caution, and the age interactions on a log risk-ratio scale are inconclusive. No age-specific safety assurance follows.

## An elapsed-time term that cancels

[Cameron et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5465633/) report exploratory Cox models pooling both treatment durations. See [appendix, PDF pp. 12–13](https://www.ebi.ac.uk/biostudies/files/S-EPMC5465633/NIHMS861564-supplement-Supplementary.pdf#page=12). At each event time t, a simple indicator for at least 24 months since randomization has the same value for everyone in the risk set if follow-up time is the analysis clock and the boundary is common. Multiplying the case’s weight and every weight in the denominator by exp(b × indicator) changes no conditional probability. There is no information about b. Yet TD 2, 3 and 4 give finite coefficients and errors. TD 4 gives −1.2793, SE 0.8205, P = 0.12.

A 16-person synthetic example gives identical partial likelihoods for four choices of b. R leaves that coefficient undefined. A different clock, calendar anniversaries varying in days, interval coding or measurement times could break the cancellation. Release the start and stop times and model calls to resolve it.

Treatment still varies within risk sets. With R equal to one for hormone-receptor positive and L equal to one for late, the fitted treatment comparison is exp(−0.5268 + 0.0721R + 0.4307L). All four Table S5 results are compatible with rounding. The late-to-early multiplier of 1.538 is shared by construction because there is no three-way interaction. These are exploratory contrasts. This issue does not supply a revised primary hazard ratio.

## Which evidence belongs to which comparison?

In Figures S5 and S6 the labels say the comparator is observation. The displayed groups are the 1,553 two-year and 1,552 one-year patients who reached the landmark alive and disease-free. The later disease-free comparison is 413 versus 401 events, HR 1.02 (0.89–1.17). The observation arm enters neither side. Table S6’s four nodal categories leave one observation patient with one event unaccounted for against the full totals. The final first-site table itself reconciles.

Longer follow-up supports benefit with one year compared with assignment to observation, despite extensive crossover. The trial compares treatment strategies after diagnosis. Neither a response to a targeted drug nor the infection counts during follow-up establish what initiated the tumours.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [pic05/article.pdf](https://eclass.uoa.gr/modules/document/file.php/MATH301/OtherMaterial/HERA.pdf)
- [pic05/BO16348-HERA-report.pdf](https://portal.dimdi.de/data/ctr/O-2670028-1-0-EDAD74-20150515101302.pdf)
- [pic05/nejm_piccart_1659sa1-2.pdf](https://web.archive.org/web/20130603203829/http://www.nejm.org/doi/suppl/10.1056/NEJMoa052306/suppl_file/nejm_piccart_1659sa1-2.pdf)
- [pic05/Cameron-2017-HERA-appendix-protocol.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC5465633/NIHMS861564-supplement-Supplementary.pdf)
- [pic05/NCT00045032.json](https://clinicaltrials.gov/api/v2/studies/NCT00045032)
- [pic05/FDA-2008-s5175.pdf](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2008/103792Orig1s5175.pdf)
- [pic05/arch-EMA-Herceptin-26.pdf](https://web.archive.org/web/20190705194407/https://www.ema.europa.eu/en/documents/scientific-discussion-variation/herceptin-h-c-278-ii-0026-epar-scientific-discussion-variation_en.pdf)
- [pic05/pmda07.pdf](https://www.pmda.go.jp/drugs/2007/P200700066/45004500_21300AMY00128_A100_2.pdf)
- [pic05/scotland.pdf](https://scottishmedicines.org.uk/media/2435/trastuzumab_150mg_vial__herceptin__final_for_website.pdf)
- [pic05/NZ-PHARMAC-75.pdf](https://www.pharmac.govt.nz/assets/tar-75-trastuzumab-and-75b.pdf)
- [pic05/big-2006.pdf](https://www.ctg.queensu.ca/public/notices/notices/BIG_newsletter_spring_06.pdf)
- [pic05/roche-2005.pdf](https://assets.cwp.roche.com/f/126832/e4bddca80e/gb05e.pdf)
- [pic05/fu-07.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17208639&retmode=xml)
- [pic05/fu-13.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=23871490&retmode=xml)
- [pic05/cns2013.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=23414588&retmode=xml)
- [pic05/PMC5465633-nihms861564.pdf](https://web.archive.org/web/20250206161031/https://pmc.ncbi.nlm.nih.gov/articles/PMC5465633/pdf/nihms861564.pdf)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3.

```sh
python -I audit.py pic05
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
