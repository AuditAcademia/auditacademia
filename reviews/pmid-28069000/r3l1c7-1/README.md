# The table counts 23 deaths. The survival graph suggests 31.

[Niu et al., Molecular Cancer (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5223434/) · [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5223434/#Tab1) · [Figure 1b](https://pmc.ncbi.nlm.nih.gov/articles/PMC5223434/#Fig1)

**Could the table have been prepared earlier? Yes.** Patients joined over nearly five years. The graph uses months since each person started. A calendar date cuts across that graph at a different month for each patient. The paper never dates the two analyses. Eight is a difference between summaries. There is no evidence here that eight deaths were invented or removed.

**What would change?** The graph still shows shorter survival with more TUG1, an RNA measured in tumors. Seven reviews used these same patients. Removing them left all seven overall statistical conclusions intact. Three subgroup results became less certain, two under reconstructed study assignments. None establishes whether TUG1 adds useful information beyond disease stage.

## Rebuilding the graph

| TUG1 | Patients | Deaths in table | Downward steps | Deaths implied by heights | Difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| Low | 17 | 9 | 12 | 16 | +7 |
| High | 16 | 14 | 11 | 15 | +1 |

In a standard Kaplan–Meier curve, every drop needs at least one death. Ending observation of someone still alive changes later risk sets without lowering the curve. Even excluding the low curve's final drop leaves eleven drops, more than nine deaths. Counting one death per step would miss deaths tied at the same time.

We read the months and heights from the embedded plot on page 3, checked the ink and enumerated integer deaths and intervening censors. For d deaths among r people still observed, multiply survival by (r − d)/r. With baseline entry, ordinary unweighted curves, the read steps and terminal drops to zero, every compatible history within one through seven vertical pixels gave 16 and 15 events. We also report a ten-pixel sensitivity in [tolerance.tsv](tolerance.tsv). These checks assume the plotted steps and starting counts are correct. They cannot recover patient identities.

Censor marks near months 10 and 11 yield the [risk sets](logrank.tsv). The log-rank test gives P = 0.029435, matching 0.029. The high and low medians are about 9 and 14 months. Fitting a standard unadjusted Cox model to these rounded times gives a hazard ratio of 2.17 (95% interval 1.04–4.54) with Breslow ties and 2.21 (1.06–4.62) with Efron ties. A hazard ratio compares event rates among people still at risk. It is different from the ratio of percentages dead.

## Testing dates instead of guessing

* **One cutoff measured from each person's entry fails.** The ninth low death is at month 14 and the tenth at 15. At 14 months there are only 12 high deaths. The fourteenth high death is at 19 months, when 13 low deaths have already occurred. See [every elapsed month](elapsed.tsv).
* **Two calendar dates work.** [One invented example](synthetic.tsv) places all 33 entries between January 2009 and November 2013, matching the tissue collection window. By March 2014, nine low and fourteen high patients have died. During April–September another seven low and one high die. Two patients remain alive at the September cutoff with 10 and 11 months of follow-up. This reproduces every reconstructed event month with no loss to follow-up. The dates illustrate feasibility only.
* **What would rule this out?** If entry coincided with tissue collection, the tenth low death must have occurred by about February 2015 even if all ten entered as late as November 2013. A table complete through a substantially later date could not have just nine low deaths under those assumptions. A common data freeze with the same patients, endpoint and complete follow-up would also rule out a date explanation. The paper does not specify time zero. Ask for both freeze dates, dates relative to entry, vital status, censoring reasons and the patient-to-group key. Do not publish identifying records.

Table 1 gives 14/16 versus 9/17 deaths, a gap of 34.6 percentage points. Fisher's smaller tail gives 0.03593. Two-sided Fisher gives 0.05703. Four rows match a single tail and smoking matches two tails. The Methods mention Pearson, the footnote Fisher. See [all five tests](table1.tsv). These tests ignore time and cannot settle the log-rank result.

Extensive disease was much more common in the high group (12/16 versus 5/17). The paper mentions adjusted Cox analyses but supplies no coefficient or adjustment set. [Two invented allocations](stage.tsv) preserve both expression curves and both stage totals. Assigning extensive disease to the earliest follow-up endings within each group gives a stage-stratified hazard ratio of 1.52 (0.69–3.35). Spreading those same labels across follow-up gives 2.56 (1.06–6.19). These are examples of missing information, not estimates or bounds on the true effect.

## Seven reviews drew on the same 33 patients

Rounded study entries from each forest plot are used separately. The last two columns show our estimates including and excluding the Niu row, with 95% intervals. A range containing 1 permits no difference. The overall conclusions about statistical significance are unchanged.

| Source and locator | Niu hazard ratio (95% interval) | All studies | Without Niu |
| --- | --- | --- | --- |
| [Liu 2017, Figs. 2–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5564827/#F2) | 1.65 (1.02–2.68) | 2.06 (1.22–3.45) | 2.15 (1.16–3.98) |
| [Wang 2017, Fig. 2a and Table 1](https://journals.sagepub.com/doi/10.1177/1010428317714361) | 1.83 (1.28–2.60) | 1.63 (1.30–2.06) | 1.61 (1.26–2.05) |
| [Ma 2017, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5617519/#F2) | 1.61 (0.52–4.99) | 1.18 (0.84–1.65) | 1.16 (0.81–1.64) |
| [Li 2017, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5630361/#F2) | 2.32 (1.05–5.43) | 1.28 (0.96–1.69) | 1.22 (0.92–1.63) |
| [Zhou 2017, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5725038/#F2) | 2.17 (1.04–4.54) | 1.37 (1.07–1.76) | 1.32 (1.02–1.70) |
| [Huang 2021, Figs. 2 and 4c](https://pmc.ncbi.nlm.nih.gov/articles/PMC7943310/#fig2) | 1.61 (0.52–4.99) | 1.70 (1.49–1.95) | 1.70 (1.48–1.96) |
| [Xu 2021, Fig. 3, Tables 1–3](https://www.lchc.cn/CN/Y2021/V36/I8/685) | 1.43 (0.61–3.36) | 3.33 (2.65–4.19) | 3.47 (2.79–4.32) |

The first six combine TUG1 results across cancers. Xu combines **different RNA markers** in small cell lung cancer. Select the journal's 图/表 tab, then [Figure 3](https://www.lchc.cn/fileup/1004-583X/FIGURE/2021-36-8/Images/1004-583X-36-8-685/img_3.png). Xu also includes reference 16 in a separate seven-study survival-status odds ratio. The six remaining counts and weights were unavailable there. Assuming a common inverse-variance fit with Niu's crude table odds ratio 6.22, removing that contribution gives about 5.95 versus 5.96. This is a scenario only. The source labels the model random. The precise status rerun is unresolved.

### What changed when the study came out

* Ma's seven-study “other cancers” result changes from 1.41 (1.006–1.982), P = 0.046, to 1.40 (0.981–2.010), P = 0.064. Six of seven single omissions lose significance. Substituting the plotted estimate instead gives 1.47 (1.05–2.07).
* Wang's inferred univariable subgroup goes from 1.86 (1.02–3.39) to 1.86 (0.85–4.08). The inferred lower-quality subgroup goes from 1.72 (1.08–2.73) to 1.71 (0.98–2.99). Five and four of seven omissions respectively cross the threshold. Both remain significant under fixed effects. The two groups overlap, so these are dependent tests.
* Wang's small cell estimate has no study left. Liu's two-study respiratory estimate of 0.93 (0.30–2.82) leaves one non-small-cell study, reported as 0.53 (0.42–0.94). It no longer estimates a combined respiratory effect. Liu's country plot already omits Niu and shows 2.15 overall, unlike Figure 2. Its Table 1 points to reference 20 for Niu, while the actual paper is reference 27.
* Li's respiratory estimate changes sides of 1 (1.04 to 0.70). Both intervals include 1. Huang's respiratory estimate stays below 1 (0.50 to 0.45). The remaining lung studies involve a different lung cancer subtype.

[All 27 analyses](changes.tsv) · [Individual omissions and replacement tests](pooled.tsv) · [Fixed-effect sensitivity](alternatives.tsv) · [Inferred membership](inferred.tsv)

These are tests of sensitivity, with no adjustment for the number of subgroups. For each of Wang's two inferred groups and Li's survival-curve group, the script enumerates every subset of the stated size. Only one per group matches the published estimate and both limits within 0.025 and I² within 0.55 percentage points. The matches also predict Wang's stated group sizes of 522 and 502 using the sample counts in Table 1. Original assignments would supersede these reconstructions. Huang's Table 1 gives 36 overall-survival rows below 100 totaling 2,256 patients. Table 2 says 37 with the same total. We use the listed rows. Li's under-100 result uses a fixed fit in print, reproduced in alternatives.tsv. The common random-effects sensitivity also holds. This is a survival audit, not a recalculation of every endpoint in every citing paper.

### Why two intervals need explanation

Zhou's plotted log ratio and standard error agree closely with our unadjusted reconstruction. Ma labels its estimate multivariate. Huang prints identical limits and labels its source a survival curve. Matching numbers do not show who derived them.

For a conventional unweighted binary-group Cox partial likelihood, each event term subtracts the log of a risk-set sum. Its contribution to observed information is p(1−p), where p is the weighted proportion in one group. That is at most 1/4. With D deaths, model-based standard error on the log scale is at least 2/√D. The same bound holds with Breslow and Efron ties. Estimating nuisance coefficients cannot increase that information.

Even giving all 33 people an event, the floor is 0.348. Using log(upper/lower)/3.92, Liu implies 0.246 and Wang 0.181. The bounds still fail after allowing for rounding and Wang's Table 1 upper limit of 2.61. Thus these cannot be ordinary 95% model-based Wald intervals for that binary Cox comparison. Other scales, algorithms, weighting, extraction approximations or transcription could explain them. We need the extraction sheets to tell. Replacing Niu's row with our reconstructed estimate leaves all seven overall decisions intact and still leaves Wang's inferred univariable result uncertain. See [precision.tsv](precision.tsv).

## A separate image check

[Additional file 2, S2A](https://pmc-oa-opendata.s3.amazonaws.com/PMC5223434.1/12943_2016_575_MOESM2_ESM.tif) shows the same H446 field in two groups at zero hours, rotated about 180°. We independently found 242 matching image features, at 211 unique control locations. The other 65 pairs had at most two candidate matches apiece. Green-channel squared correlation after scaling rises from 0.027 to 0.862 with a half-turn. Red guides differ. A misplaced representative image could leave the measurements intact. Original paired fields and areas are needed. The [2024 correction](https://doi.org/10.1186/s12943-024-02026-7) concerns colony panels. This image issue supplied no survival numbers and is no reason by itself to exclude Niu.

## Coverage and reproduction

On 30 December 2026 we searched PubMed cited-by, Europe PMC, iCite, OpenAlex, OpenCitations and Semantic Scholar, then searched for TUG1 prognosis and small cell lung cancer RNA meta-analyses in English and Chinese. See [query log](queries.json) and [430 screening entries](screen.tsv). Index entries may overlap. Inclusion required a visible Niu study row in an overall survival analysis. Niu also appears under different citation numbers. [Li et al. 2018, Clinical Laboratory](https://pubmed.ncbi.nlm.nih.gov/30549987/) is a candidate whose study rows could not be verified. [Zhong](https://pmc.ncbi.nlm.nih.gov/articles/PMC5704816/) and [Fan](https://pmc.ncbi.nlm.nih.gov/articles/PMC5669969/) did not show an eligible Niu row. The seven verified uses are a lower bound. No private data were used.

Run with Python 3, NumPy, SciPy, OpenCV, PyMuPDF, requests and statsmodels in a fresh working directory containing these files. Supply the original journal PDF and S2 TIFF locally. The first two scripts check input hashes and can alternatively retrieve the public files from PMC. No study code is executed.

~~~sh
python -B survival_check.py paper.pdf
python -B image_check.py S2.tif
python -B calendar_check.py
python -B stage_scenarios.py
python -B downstream.py
python -B crosscheck.py
python -B sensitivity.py
~~~

The downstream script uses the printed ratios and interval widths, or Zhou's log ratios and standard errors. It recomputes inverse-variance weights and DerSimonian–Laird heterogeneity for each omission. Source rows are in the script and [huang.tsv](huang.tsv). Display rounding, asymmetric source intervals and subgroup attribution limit precision. All seven overall estimates and both endpoints agree with print within 0.011. The statistics package independently checks the calculations on the same inputs. Sources, scope and limitations are listed in [review.json](review.json).
