# Kim’s abstract says 97.6% had stage I gastric lymphoma. The counts give 89.3%.

Long-Term Clinical Outcomes of Gastric MALT Lymphoma: A Nationwide Multicenter Study in Korea
[PMID 34722238](https://pubmed.ncbi.nlm.nih.gov/34722238/)

The [original paper](https://doi.org/10.3389/fonc.2021.681689) describes 1,038 patients with stage IE gastric MALT lymphoma among 1,163 in Korea. The abstract and Results call that 97.6%. Figure 1 accounts for every patient.

|Stage|Patients|Share|
|---|---:|---:|
|I|1,038|89.25%|
|II|56|4.82%|
|III or IV|69|5.93%|
|All|1,163|100%|

Even adding I and II gives 94.07%. To get 97.6% of 1,163 after rounding would take 1,135 patients. The majority still presented with early disease. The more consequential question is what the follow-up can tell us.

## Ten deaths and two clocks

The primary aim was ten-year overall survival. Table 3 gives the months from diagnosis to death as 12, 14, 21, 41, 44, 51, 51, 91, 95 and 137. Nine deaths fall within ten years. Results gives median follow-up of 102 months, range 1.5–211. Table 1 gives 38 months, interquartile range 23–62. Both summaries appear in the journal version.

Kaplan–Meier survival multiplies the chance of surviving each event time. When d people die among r still being followed, the multiplier is (r − d)/r. For a fixed list of deaths, ending observation of other people earlier can only lower the estimate or leave it unchanged. This lets us calculate a ceiling without knowing individual censoring dates.

* Give the first three deaths the largest possible risk sets. The resulting survival is 1,160/1,163.
* If the median follow-up is 38 months, at least 582 intervals end by the middle observation. At most 581 people remain at month 41. Six more deaths occur before ten years. Even keeping all other people observed, survival cannot exceed (1,160/1,163) × (575/581) = **98.71%**.
* If the upper quartile is 62 months, at least 872 intervals have ended by then under common sample quantile conventions. That leaves at most 291 people for months 91 and 95. The ceiling falls to (1,160/1,163) × (577/581) × (289/291) = **98.37%**.

I allowed another half month for rounding. The first quartile, minimum duration and actual early losses could lower the ceiling further. I assume ordinary unweighted survival, a common diagnosis origin, no late entry and that the table describes observation intervals ending at death or last follow-up. Each number below is an upper bound under those conditions. None is a substitute estimate of survival.

|Population|Published ten-year survival|Upper bound from Table 1 and Table 3|
|---|---:|---:|
|All|99.1%|98.375%|
|Stage I|99.3%|98.562%|
|Stage II|100%|100%|
|Stage III/IV|94.6%|94.246%|

Table 1 has an additional constraint. Its three subgroup medians are 39, 49 and 42 months. At most 519, 28 and 34 observations can fall below 38.5 months, giving 581 in total. The pooled median is observation 582. Under ordinary consistent rounding to whole months, the pooled 38 is too low. If the 62-month upper quartile describes raw durations, a reverse Kaplan–Meier calculation alone also cannot explain 102. Of at least 872 ended intervals, at least 862 must be losses or administrative ends even if all ten deaths are included. Reverse survival at that point is at most (1,163 − 862)/1,163, below one half.

## When 99.1% works

I tried to make the published numbers fit before calling them wrong. Keep all ten death times and Figure 1’s stage and infection counts. Use the 102-month median from the text instead of the duration row in Table 1. One synthetic example ends follow-up for one stage I patient at 1.5 months, 28 advanced cases at 31 months and 193 stage I cases at 32 months. Assign those early endings to the positive group. End observation of another 351 at month 102 and 580 at month 211. None of those endings is a death.

|Group|Published|Synthetic schedule|
|---|---:|---:|
|All|99.1%|99.104%|
|Stage I|99.3%|99.311%|
|Stage II|100%|100%|
|Stage III/IV|94.6%|94.612%|
|H. pylori positive|99.5%|99.539%|
|H. pylori negative|97.9%|97.917%|

The schedule is deliberately artificial. It shows that the six percentages are possible. It does not reconstruct the original censoring, model, comparisons or figures. Separate hospital-visit and mortality follow-up dates, or different data cuts, are possible explanations. The paper does not supply the linkage.

Simply subtracting ten deaths from 1,163 gives 99.14%. That numerical resemblance cannot identify the method. One death occurred after ten years, and the risk sets matter.

## Where the plotted line falls

The advanced-stage deaths are at 12, 21 and 51 months. In Figure 2B the advanced line is already below 100% around the first month. It drops again at about 25 and 35 months. Around 51 months it stays level.

I measured the embedded 945 × 612 image on PDF page five. The zero and 200 month ticks are near horizontal pixels 113 and 797. Full survival is near vertical pixel 35.4. The three visible levels of the red curve center near 43, 52 and 61. Minimizing squared error across two adjacent levels places the last two changes at columns 200 and 233 under all three color cutoffs. The listed dates would put drops near 154, 185 and 287. Even moving each calibration tick by two pixels leaves the visible drops near 25 and 35 months. The first vertical transition is hard to read at the axis, so I do not assign it an exact date.

The terminal red level is consistent with the displayed 94.6%. The problem is timing. Figure 3B’s darker treatment trace also changes around months 25, 35 and 46. Its colors overlap more, so I use that observation only as a reason to check the grouping and time origin.

## H. pylori, stage and the meaning of P = .022

Two people with stage II disease lack a recorded test. Figure 1 and Table 3 give the following observed death counts over all available time.

|Stage|Testing negative|Testing positive|
|---|---:|---:|
|I|3/239|4/799|
|II|0/16|0/38|
|III/IV|3/33|0/36|
|Known status|6/288|4/873|

The pooled two-sided Fisher P is .01853. Conditioning on both the number of deaths and test margins in each stage gives .06567. I convolved the stage-specific hypergeometric distributions and summed probabilities no larger than the probability of six deaths among negative cases. The upper tail alone is .04399. The convention matters. These are count checks. They ignore censoring and do not replace time-to-event analysis.

The adjusted infection hazard ratio is 0.297, with limits 0.080–1.102 and P = .070. The stage ratio is 6.197, with limits 1.466–26.184. Three of 69 advanced cases died compared with seven of 1,094 earlier cases. The direction of the recorded stage difference holds. All three advanced deaths occurred in infection-negative patients with initial chemotherapy. The study reports two deaths from septic shock after chemotherapy and no death assigned directly to lymphoma. These records cannot show that infection protected patients or that the treatment caused the deaths.

The text describes a model adjusted for treatment. Table 4 displays only infection and stage estimates in its multivariable columns. Treatment may have been entered and omitted from the display. The full output would resolve this.

### Which test returned .022?

The Methods name the log-rank test for curves and Cox regression for predictors. Table 4 gives a univariate infection hazard ratio of .228 with 95% limits .064–.811. Its usual Wald P is .0224. The Results also attach .022 to the survival comparison. I checked whether the same unweighted records could give .022 under both methods.

For a standard single-binary-predictor Cox fit with model-based Wald limits, the answer is no under the assumptions below. This is a consistency check on the test labeling. A reader should request the two outputs before attributing the number to a particular command.

1. Let h be the fitted hazard ratio. Allow h between .2275 and .2285 and the upper limit as high as .8115. The largest standard error is log(.8115/.2275)/1.959964. The inverse of its square gives minimum observed information **2.3752**. Nine binary event contributions supply at most 9/4 = 2.25. The usual fit therefore needs all ten deaths.
2. For each death let q be the fitted probability the event is in the positive group given the risk set. At the maximum, Σq = 4. Information is Σq(1 − q). It follows that Σ(q − .4)² is at most 2.4 − 2.3752, about .0248.
3. Under the null the corresponding positive fraction is f(q) = q/[h + (1 − h)q]. Write D(q) for the denominator. The tangent at .4 exceeds f(q) by exactly h(1 − h)(q − .4)²/[D(.4)² D(q)]. As D(q) ≥ h, summing this difference and using step 2 gives at least **7.38089 expected positive deaths** under the null, allowing for rounding.
4. For expected count E over ten events, ordinary log-rank variance is at most E(1 − E/10). The finite-population correction at a tie only reduces it. With four observed, the two-sided chi-square P is at most **.01504** for distinct times or a Breslow fit. If the log-rank test stops at ten years, drop the last event and allow its expected contribution to be one. The corresponding bound is .01310.
5. With Efron handling of the one possible tie at month 51 there is one death in each group. The second null fraction changes by (p − .5)/(n − 1) for n at risk and positive fraction p. At least three negatives are present, including those dying at 51, 91 and 95. Its maximum upward shift is 1/44. Allowing this takes the full-period P ceiling to **.01602**, still below .0215.

These bounds assume the same risk sets for the two comparisons, the Table 3 events, an ordinary unstratified binary predictor, no weights, a converged model, inverse-information standard errors and a two-sided asymptotic log-rank test. Different records, robust errors, other tie procedures, rounding beyond that shown or quoting only the Cox P could explain the discrepancy. The different test label would not change the observed direction.

## What can be recovered about the chromosome test?

Only 288 of 1,163 had t(11;18) results. Ten were positive. The table gives 7, 0 and 3 positives by stage, with percentages of 3%, 0% and 8.8%. It omits test denominators by stage. Assuming at least one tested patient per stage, rounding 3% to the whole percent and 8.8% to one decimal, there are 53 possible allocations of tests.

Only **235, 19 and 34** reproduce the displayed P = .228 under either the probability-ordered three-group exact test or the Pearson test. That allocation gives exact P = .22781 and Pearson P = .15265. The implied testing fractions are 22.6%, 33.9% and 49.3%. This is an inference from printed margins. The true counts need confirmation. The 3.5% refers to tests performed. The other 875 results are unknown.

For the fusion survival row, a hazard ratio of .46 with an upper 95% limit of 9,346.707 gives a conventional Wald P between .8765 and .8796 after allowing for rounding. The table prints .840. The implied lower limit rounds to zero. Either way, this interval is too wide to quantify a useful survival effect. A test with a different definition would need its label and output.

## Treatment groups and later claims

Table 2 adds exactly to every stage denominator. In advanced disease, eradication followed by chemotherapy appears in 16/69 (23.2%) and eradication followed by radiotherapy in 9/69 (13.0%). The Results put the percentages in the opposite order. Any eradication totals 40/69, matching the Discussion’s 58%.

The only-eradication row has 779 patients. Table 3 lists five deaths by ten years after initial eradication. If all five remained in the only-eradication group, survival could be at most 774/779 = 99.36%. To display 99.5% with five deaths would require at least 910 patients. Table 3 identifies initial treatment only. A later switch could put one or more of the five in another group.

I checked 15 citing texts and the 33 cited PubMed records. Four later uses are especially informative.

* [Abboud et al. 2024](https://doi.org/10.3390/cancers16112024), reference 32, repeat 97.6% as the early-stage fraction in 1,163. Neither I alone nor I plus II gives that percentage.
* [Sim et al. 2024](https://doi.org/10.5230/jgc.2024.24.e36), references 3 and 4, assign Korea’s 99.1% to stage IE. The original paper gives 99.1% for all stages and 99.3% for stage IE.
* [Kim and Kim 2024](https://doi.org/10.4166/kjg.2024.108), PDF page five, discuss 94.6% in advanced patients receiving anticancer treatment. The natural chemotherapy reading of the Korean wording needs a different denominator. Table 2 lists 42 receiving any chemotherapy. All three advanced deaths followed initial chemotherapy. If those categories are exhaustive, ten-year survival among the 42 is at most 39/42 = 92.86%. Even including anyone receiving radiation gives 54 people and at most 51/54 = 94.44%. Including eradication alone broadens the population again. The original estimate covers all 69, including one under observation. The other joint citation, [Sato et al.](https://pubmed.ncbi.nlm.nih.gov/11016705/), describes four cases.
* [Ahn 2026](https://doi.org/10.3904/kjim.2024.143), reference 2, correctly associates 99.1% with all 1,163. [Hong et al.](https://doi.org/10.3390/cancers17050750) also quote overall survival. These citations do not resolve the follow-up discrepancy.

The original Discussion cites [Jeong et al.](https://doi.org/10.3346/jkms.2020.35.e294) for 97.9% at unknown stage. The registry table measures **five-year relative survival** across MALT lymphoma sites. Its unknown-stage row gives 97.9% overall, 99.5% in men and 96.6% in women. The same three rounded numbers occur in Kim’s infection and treatment comparisons. The registry groups and endpoint differ. Numerical agreement alone establishes neither validation nor transfer of those figures.

A separate [R implementation](crosscheck.R) uses the survival package to check the ceilings, the example cohort, the exact stage tests and the log-rank bounds. Run `Rscript --vanilla crosscheck.R` and compare [the recorded results](crosscheck-results.txt).

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [lykim/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8551628.1/PMC8551628.1.pdf)
- [lykim/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8551628.1/PMC8551628.1.xml)
- [kmreg/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7490202.1/PMC7490202.1.xml)
- [km26/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13063670.1/PMC13063670.1.xml)
- [kmreview/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12800460.1/PMC12800460.1.xml)
- [kmpan/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13382551.1/PMC13382551.1.xml)
- [kmseer/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12198866.1/PMC12198866.1.xml)
- [kmcolon/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11899670.1/PMC11899670.1.xml)
- [kmkg/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12285466.1/PMC12285466.1.xml)
- [kmrt/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12016822.1/PMC12016822.1.xml)
- [kmout/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11471325.1/PMC11471325.1.xml)
- [kmblack/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11171182.1/PMC11171182.1.xml)
- [kmsingle/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11967530.1/PMC11967530.1.xml)
- [kmextra/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10902346.1/PMC10902346.1.xml)
- [kmob/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12318795.1/PMC12318795.1.xml)
- [kmexp/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9954119.1/PMC9954119.1.xml)
- [lyclin/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10417821.1/PMC10417821.1.xml)
- [lymeta/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12020693.1/PMC12020693.1.xml)
- [lykim/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=6193858,8102719,24417667,12733145,17156403,18647965,27495029,17639089,19193705,7835608,11902529,19631287,15937928,17170018,20440857,21317175,24078657,31347731,27403306,26980727,12101209,8075046,27707777,11953328,11054376,7619750,29345022,32001553,27857022,29301732,31912792,28720586,32924338)
- [lykim/forwardpairs.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=11016705,21890816)
- [kmkg/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12285466.1/PMC12285466.1.pdf)
- [lykim/korea.json](https://clinicaltrials.gov/api/v2/studies?query.cond=Gastric%20MALT%20lymphoma&query.locn=Korea&format=json&countTotal=true&pageSize=200)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1.

```sh
python -I audit.py lykim kmreg km26 kmreview kmpan kmseer kmcolon kmkg kmrt kmout kmblack kmsingle kmextra kmob kmexp lyclin lymeta
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
