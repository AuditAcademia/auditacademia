# Chen’s lymph-node counts reproduce both test statistics. Neither P value fits.

Prognostic impact of the Fusobacterium nucleatum status in colorectal cancers
[PMID 31574832](https://pubmed.ncbi.nlm.nih.gov/31574832/)

## Which comparison produced .001?

The last two rows of Table 1 describe counts per person. The number of positive nodes differs from the number of people with nodal disease. Ten of 25 high and 30 of 66 low or negative tumors have N1 or N2 stage. That is 40.0% versus 45.5%. The mean number of positive nodes moves in the other direction, 3.80 versus 1.74. Neither comparison settles whether more patients are affected.

| What was counted | Group totals, high and other | Reported t | Reported P | P at 89 df using reconstructed moments | Welch P |
| --- | --- | ---: | ---: | ---: | ---: |
| Nodes examined | 686 and 1,366 | 1.829 | .018 | .07079 | .20525 |
| Positive nodes | 95 and 115 | 1.710 | .001 | .09076 | .22366 |

For each n, the printed mean bounds the integer sum S. The sample SD bounds the sum of squares Q through Q = (n − 1)s² + S²/n. Each integer squared has the same parity as the original number. Q − S must therefore be even. Only one pair survives for each node row and group. The four Q values in table order are 34,080, 34,956, 1,887 and 1,011. In the high group Q/S = 19.86 for positive nodes. At least one patient supplied 20 or more of those 95 nodes.

Ordinary independent t tests reproduce the statistics to three decimals. Even without assuming these moments, a Student t distribution has heavier tails than the normal. Allow the largest t compatible with each printed value. Two-sided P still exceeds .0673 and .0871 respectively. Rounding or choosing another conventional number of degrees of freedom cannot give .018 or .001. A rank test might give a different answer. It would need a separate statistic and the original distribution.

**One possible explanation** is a mix-up with an adjacent test of spread. The [SPSS description](https://www.ibm.com/docs/en/spss-statistics/31.0.0?topic=tests-independent-samples-t-test) describes variance and mean tests in the same procedure. The paper names version 23. I used no SPSS project. My script constructs synthetic integer lists satisfying the summaries, positive counts ≤ examined counts and the N0, N1, N2 totals under a simple 0, 1–3, 4+ grouping. These are invented examples. Levene tests centered on the mean give .018024 and .000978. Other lists can have different variance-test results. Only the saved output could identify which test was reported.

## Count what survives

All four continuous rows pair a displayed t with a P below its two-sided normal limit. Nine of eleven categorical comparisons reproduce both the Pearson statistic and its probability. The exceptions are KRAS and MSI. KRAS gives .0155 and .901. For MSI the printed percentages imply 4.490 and .0341. The discussion names MSI-L/MSS without specifying the direction. Its share is lower in the high group, 4/25 versus 26/66. A nominal association holds under either complementary label.

The two pathology differences are large. Holm adjustment across all 15 Table 1 comparisons leaves the nerve and vascular findings under .05 with Pearson tests. Substituting two-sided Fisher tests for binary rows puts nerve invasion at .0585. This is a sensitivity analysis. The paper gives no dated family of tests. High-risk stage II eligibility itself depends in part on invasion. The comparison does not measure how much extra invasion an infection causes.

## The curve can give .038

Figure 3 is a raster plot. The script measures the blue and green vertical marks against the ticks and checks each time against a visual reading. It uses integer time bins, a common origin and no hidden censoring outside visible marks. The horizontal axis does not name a unit. Before the late censor marks, the steps fit 11 deaths in the high group and 17 in the other group. In the last blue drop near 67, survival changes from about .56 to .42. That fits one death among four or two among eight. At least five distinct blue censor times precede the step and two follow.

In green, 49 remain after the last drop. Write j for the multiplicity at the first censor mark near 54. The mark can represent 1 to 28 people because 21 later marks each need at least one. Twelve green marks occur from 55 to 66. Nine occur at 67 or later. The green risk set at 67 therefore ranges from 9 through 49 − j − 12. I count deaths before censors at tied times. The two blue possibilities and 406 green risk summaries give **812 combinations**. These are possibilities, without probability weights.

The usual log-rank statistic uses the squared sum of observed minus expected deaths divided by the sum of hypergeometric variances. The compatible P range is .0170–.0562 under the stated reading. Forty-three yield .038 to three decimals. Only one reproduces the printed χ² of 4.293. It has j = 1 and 4 high versus 20 other patients at risk at 67. P is .03827. Table 2 prints .014. The additional [R check](crosscheck.R) constructs one compatible history and uses survival::survdiff and coxph. It independently gives the same log-rank statistic and an unadjusted Efron HR of 2.137 (1.020–4.478). Other pixel readings, time ties or missing marks could change the reconstruction.

For adjusted estimates I check all nine rows against ordinary log-symmetric Wald intervals. For the two main results even the geometric centers fail. The nerve invasion interval excludes one although P is .051. Profile intervals or different tests would need to be identified. The reconstruction cannot recover adjustment variables, the proportional hazards assessment or the original cohort records.

## What later authors used

* Johnston Table 1 lists 55% detection. Doubling 25 to undo a presumed median split gives 50/91 or 54.95%. Chen explicitly reports 25/91 detected. Kim Table 1 lists 25 positives. A threshold with ties or a mislabeled detection count could reconcile this. No evidence identifies how Johnston calculated 55%.
* Huangfu Table 1 lists 35 and 66 with 120 months of follow-up, while S2B gives 14 KRAS mutants among 24 high patients. Chen lists 14 and 11, totaling 25. The 2017–19 surgical dates cannot support 120 months after surgery by the 2019 publication. Figure 2A gives Chen an HR of 1.69. The nine-study fixed overall HR of 1.395 becomes 1.389 after omission and 1.412–1.422 on conditional replacement. An unadjusted curve fit need not equal an adjusted estimate.
* Ranjbar Table 1 repeats both adjusted odds labels. Zhang Table 3 refers to a lymph-node association. Greco Table 12 uses .038. These references provide evidence of reuse. None supplies the missing statistical output.

Run `Rscript --vanilla crosscheck.R` in an R environment with the survival package and compare [the independent output](crosscheck-results.txt).

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [fnps11/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6775385.1/PMC6775385.1.pdf)
- [fnps11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6775385.1/PMC6775385.1.xml)
- [fnps11/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=25220842,23954158,26311717,22009990,22009989,25703934,24599709,27512904,27876571,25680274,26181352,28582482,29033369,25432777,27697996,26768652,14970275,24385213,30062471,28823057,28040692,25337750,26643016,26880610,25361982,23045248,27384156,19427194,23954159,27678333,28343267,27004000,15039352,22761885,10816455,29564037)
- [fnprog/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.xml)
- [nmeta/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9119808.1/PMC9119808.1.xml)
- [c19pub14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8601950.1/PMC8601950.1.xml)
- [c19pub16/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8025348.1/PMC8025348.1.xml)
- [c19pub18/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7812288.1/PMC7812288.1.xml)
- [subtype/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12035788.1/PMC12035788.1.xml)
- [mima/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4769120.1/PMC4769120.1.xml)
- [cc27/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5266409.1/PMC5266409.1.xml)
- [fnprog/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.pdf)
- [fnprog/jcav12p1583s1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/jcav12p1583s1.pdf)
- [li32/liw.html](https://bpgweb.azurewebsites.net/1007-9327/full/v22/i11/3227.htm)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1.

```sh
python -I audit.py fnps11 fnprog nmeta c19pub14 c19pub16 c19pub18 subtype mima li32 cc27
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
