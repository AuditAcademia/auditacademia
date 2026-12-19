# Why melanoma changed groups when one colorectal row was left out

**First review · [Tomasetti and Vogelstein, Science (2015)](https://doi.org/10.1126/science.1260825) · PMID 25554788**

One contributor’s assessment. The flags are questions for independent review. [Every checklist answer and source hash](review.json) · [Reproduction script](reproduce.py) · [Recorded run](run.txt)

Thirty scores are legible in [Figure 2](https://pdodds.w3.uvm.edu/research/papers/others/2015/tomasetti2015a.pdf#page=3). The glioblastoma label overlaps the number on a bar that extends left of zero. The authors give **−3.93** in [Point 11 of their revised response](https://arxiv.org/pdf/1501.05035v4#page=13). With that clarification, all 31 adjusted scores reproduce to the hundredth. When I removed one entry at a time and refit the two groups, **only one omission changed any remaining label**. Leaving out colorectal cancer in people with familial adenomatous polyposis (FAP) moved melanoma, gallbladder cancer and the general head and neck entry from R to D. The risks and division counts for all three stayed fixed.

The paper linked those labels to the likely effectiveness of primary prevention. The arithmetic raises a question about that use. Applying the labels to prevention would require a separate test against the effects of specific interventions.

There is a second, independent limit. Across these entries, a 100-fold difference in estimated lifetime stem cell divisions corresponds to an **11.62-fold** difference in fitted lifetime cancer risk. The fit captures **64.63% of the variation in log risk**. A hypothetical 90% reduction in every lifetime risk leaves that same percentage intact. The statistic alone cannot tell us what share of cases could be prevented.

## 1. What moved melanoma

I checked the transcription of lifetime probability *p* and cumulative lifetime stem cell divisions *N* from the risk and last columns of [Table S1](https://bionumbers.hms.harvard.edu/bionumber.aspx?id=111704). In the supplement, *s* is the stem cell count and *d* is the number of turnover divisions per stem cell over a lifetime. The main calculations use printed *N*, labeled *lscd*. All logs below use base 10 unless marked ln.

The extra risk score (ERS) is log₁₀(*N*) × log₁₀(*p*). With two groups specified, I sorted the 31 scores and tried all 30 possible cuts. For each cut I added the squared differences between each score and its own group mean. The lowest sum of squared errors (SSE) gives the global two-means fit in one dimension. Subtracting the midpoint of the means from the raw score reproduces every printed adjusted score. The authors called the lower group R (replicative) and the upper group D (deterministic).

| Fit | Low / high | Low mean | High mean | Midpoint | SSE |
|---|---:|---:|---:|---:|---:|
| All 31, best cut | 22 / 9 | −26.591338 | −10.390936 | −18.491137 | 818.0195 |
| Omit FAP colorectal, keep other labels | 22 / 8 | −26.591338 | −11.689803 | −19.140570 | 696.5515 |
| Omit FAP colorectal, refit globally | 19 / 11 | −27.642484 | −13.938242 | −20.790363 | 690.8951 |

The next best cut for all 31 scores has SSE 841.1812. Compare errors only within the same sample. After deletion, the two candidate fits differ by 5.6565 SSE units. An iterative algorithm initialized with the previous labels can stay at the 22/8 solution.

**How much does the zero matter?** FAP colorectal has *p* = 1. Its raw ERS is exactly zero for any positive *N*, the highest score in the table. Removing that row alone moves the high mean by −1.299 and the midpoint by −0.649 with the remaining memberships fixed. No label changes at that step. The full −3.547 shift in the high mean and −2.299 shift in the midpoint include the three reassignments. As a separate diagnostic, setting FAP risk to 0.50 instead of 1 and retaining the row still gives all 31 original labels. An exact zero is unnecessary for this split.

| Entry | Original adjusted score | After deletion and global refit |
|---|---:|---:|
| Melanoma | −1.62 R | +0.68 D |
| Gallbladder nonpapillary adenocarcinoma | −1.66 R | +0.64 D |
| Head and neck squamous cell carcinoma, general entry | −1.05 R | +1.25 D |

For melanoma, *p* = 0.0203 and *N* = 763,800,000,000 give a raw ERS of −20.111990 throughout. The fitted midpoint moves past that score. Meanwhile Pearson’s correlation moves only from 0.80393 to 0.79379. The other 30 single deletions preserve all surviving labels. Keeping the original boundary fixed also preserves every surviving label.

**What the authors had already shown.** They acknowledged the lack of two natural groups and cautioned that an R label need not imply mostly replicative causation in [their January 2015 response, Point 6](https://arxiv.org/pdf/1501.05035v1#page=6). Their [revised Figure S1](https://arxiv.org/pdf/1501.05035v4#page=17) shows the same three switches with all 31 rows and a different clustering method. I recover that 19/12 split with legacy Ward.D and the 22/9 split with Ward.D2, which starts with squared dissimilarities. The [R documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/hclust.html) explains the distinction. The original command is unknown. Leave-one-out testing changes the sample while keeping the scoring and fitting rule fixed.

The [Science article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4446723/) discusses ultraviolet exposure and suggests weaker prospects for primary prevention in R tumors. The current wording reflects [the authors’ correction, Point 11](https://arxiv.org/pdf/1501.05035v4#page=13). Separate evidence illustrates what a prevention estimate requires. [Islami et al.](https://doi.org/10.1002/ijc.32921) attributed an estimated [338,701 of 372,335 US cutaneous melanomas](https://pressroom.cancer.org/IslamiMelanomaState2020) in 2011–2015 to UV exposure relative to historical low incidence in Connecticut. That 91.0% estimate depends on its population and reference. It gives neither an achievable prevention guarantee nor a mutation fraction.

## 2. The slope tests a specific risk model

For the 31 printed rows, Pearson’s *r* is 0.803928553 and Spearman’s rank correlation with midranks is 0.809605823. Both reproduce the paper’s reported values. Regressing log risk on log divisions with an intercept gives

**log₁₀(*p*) = −7.610810 + 0.532638 log₁₀(*N*)**  ·  **R² = 0.646301**

A 10,000-fold difference in *N* corresponds to a 135.07-fold difference in fitted risk. These comparisons are across entries. They do not estimate the effect of increasing divisions in a given person or tissue.

| Ordinary least squares calculation | Result |
|---|---:|
| Slope standard error | 0.073170 |
| *t* against slope 0, 29 degrees of freedom | 7.2795 |
| Nominal 95% interval for slope | 0.382989 to 0.682287 |
| *t* against slope 1, 29 degrees of freedom | −6.3874 |
| Two-sided *p* against slope 1 | 5.5354 × 10⁻⁷ |

These tests treat log division estimates as fixed and assume independent Gaussian errors of equal variance in log risk. The rows include overlapping populations and shared estimates. Nominal intervals describe that regression model. They omit input uncertainty and cannot establish how a random sample of independent tissues would behave. A heteroskedasticity-robust HC3 standard error of 0.06362 also leaves dependence unresolved.

**Prior work matters.** [Lee Altenberg, January 2015, equations 1 and 2](https://arxiv.org/pdf/1501.04605v1#page=5) reported 0.533, discussed proportional scaling and raised regression dilution. [Noble, Kaltz and Hochberg](https://doi.org/10.1098/rstb.2015.0104) explored an analogy with Peto’s paradox and separated stem cell numbers from turnover. [The authors’ response, pp. 5 and 10–11](https://arxiv.org/pdf/1501.05035v4#page=5) discusses a non-unit slope, biological differences and the limitations of separating those inputs. Point 8 refers to a slope of about 0.44 for Figure 1. The **25-row pooled** fit gives 0.442989, whereas the plotted **31 rows** give 0.532638. This reconciles the two values numerically. The original code would be needed to confirm the data used for that sentence.

### An exact check for a constant chance per division

If each division independently starts a cancer with the same probability *q*, lifetime probability is *p* = 1 − (1 − *q*)ᴺ. The simple proportional rule *p* ≈ *Nq* holds only at low risk. The exact model implies

**log₁₀[−ln(1 − *p*)] = log₁₀(*N*) + log₁₀[−ln(1 − *q*)].**

This predicts slope 1 even when risks are high. The FAP colorectal probability of 1 makes this transformation infinite, so I excluded just that row from both 30-row fits, without replacing it with an arbitrary value.

| Same entries within each comparison | Log-risk slope | Exact-link slope | Nominal 95% interval for exact-link slope |
|---|---:|---:|---:|
| 30 rows with *p* below 1 | 0.50351 | 0.51021 | 0.35842 to 0.66201 |
| 25 pooled rows | 0.44299 | 0.44634 | 0.30069 to 0.59198 |
| 21 pooled rows, bone total only | 0.36684 | 0.37124 | 0.17599 to 0.56649 |

Accounting for probability saturation alone does little here. A single common chance of cancer per division fits these summaries poorly. Similar rates of copying errors would still allow large differences in the probability that a given error eventually results in a diagnosed cancer.

### Stem cell count and turnover as separate predictors

I fit log₁₀(*p*) on an intercept, log₁₀(*s*) and the second predictor below. The [supplement’s formula](https://bionumbers.hms.harvard.edu/files/Statistical%20AnalysisTomasettiSOMpp10-11.pdf) is *N* = *s*(2 + *d*) − 2. Replacing printed *N* with this formula gives a one-predictor slope of 0.532638 to six decimals.

| Second predictor | Rows | Coefficient on log₁₀(*s*) | Second coefficient | R² |
|---|---:|---:|---:|---:|
| log₁₀(*d*), positive turnover only | 28 | 0.54537 | 0.48840 | 63.89% |
| log₁₀(*d* + 1) | 31 | 0.54105 | 0.49652 | 64.53% |
| log₁₀(2 + *d* − 2/*s*), formula-based | 31 | 0.54005 | 0.52440 | 64.64% |
| log₁₀(*N*/*s*), printed totals | 31 | 0.54005 | 0.52439 | 64.64% |

Glioblastoma, medulloblastoma and ovarian germ cell tumor have *d* = 0. They retain developmental divisions. Only the first row directly tests the proposed log(*d*) model. Its nominal 95% intervals are 0.305–0.786 for stem cell count and 0.213–0.764 for turnover. Constraining the two slopes jointly to (1, 3) while refitting the intercept gives **F(2, 25) = 208.21**, nominal *p* = 2.59 × 10⁻¹⁶. The (1, 1) restriction gives F(2, 25) = 18.84 and *p* = 1.02 × 10⁻⁵. These are tests of specified common power laws, conditional on the regression assumptions above.

**Why the exponent cannot count driver events.** [The PNAS study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4291633/) modeled changes in mutation rates within lung and colorectal cancers. A three-driver estimate in those settings does not prescribe a cubic response to lifetime turnover across different tissues. Even if *p* were proportional to *s dᵏ* in a rare-event regime with *N* ≈ *sd*, then log(*p*) = constant + log(*N*) + (*k* − 1) log(*d*). A regression on log(*N*) alone has slope

**1 + (*k* − 1) Cov(log *N*, log *d*) / Var(log *N*).**

That covariance can have either sign. For example, take *k* = 3. If a second tissue has 32 times as many stem cells and half as much turnover, the approximation gives 16 times the divisions and four times the risk. The resulting slope is 0.5. This counterexample defeats a universal lower bound of 1. It does not explain which mechanism governs these data.

### What measurement error could change

Under the classical linear model, let observed log divisions be *X* = *X*₀ + *u*, and log risk be *Y* = α + β*X*₀ + ε. Assume the latent predictor and both errors are mutually uncorrelated. With reliability λ = Var(*X*₀)/Var(*X*), the population forward slope is λβ and the squared correlation is λ times Corr²(*X*₀, *Y*). Consequently λ ≥ R² under these assumptions.

Plugging in the observed moments yields **0.533 to 0.824** for the positive structural slope. The upper endpoint, 0.532638 / 0.646301 = 0.824133, equals the reciprocal of the reverse-regression slope. Inverting that regression’s nominal 95% interval gives **0.643–1.146**, which includes 1. This interval concerns the reverse endpoint alone. It is neither a confidence interval for the full identified set nor a universal ceiling on a biological exponent. Correlated measurement errors, systematic biases, tissue-specific effects or a different risk function can invalidate the model.

### A direct check of competing explanations

Table S1 assigns identical *N* within several pairs. The HPV-16 head and neck entry has 5.75 times the general entry’s printed risk. The HCV liver entry has 10 times its comparison entry’s risk. For lung adenocarcinoma, the smoker to nonsmoker ratio is 18. A model using *N* alone gives the same fitted probability within each pair.

These differences warrant testing infection and chronic inflammation alongside inherited susceptibility, exposure, tissue organization and replication-related hypotheses. See the National Cancer Institute’s evidence on [HPV and oropharyngeal cancer](https://www.cancer.gov/types/head-and-neck/hp/oral-prevention-pdq) and [hepatitis C and liver disease](https://www.cancer.gov/publications/dictionaries/cancer-terms/def/hcv). The pairs are summary estimates, with no adjustment for confounders. Table S1 has no independent measure of inflammatory activity, tissue protection or mutation timing. Distinguishing pathways would require comparable populations with exposure histories, longitudinal measurements and evidence on how risk changes after a defined intervention.


## 3. How much the choice of rows matters

The 31 entries have 24 distinct division totals. Repeated predictors alone do not prove dependence. The stronger concern is the mix of subgroups, overall risks and anatomical parts. The [authors’ pooled analysis, Point 1](https://arxiv.org/pdf/1501.05035v4#page=2) omits the FAP and Lynch colorectal rows and FAP duodenum because their overall categories already include those groups. It also combines three pairs. The response gives the three probabilities. **Point 1 supplies no replacement division counts.** I retained the identical totals printed for each pair in Table S1.

| Pooled entry | S1 row IDs | Pooled *p* in response | *N* in first row | *N* in second row | Difference |
|---|---|---:|---:|---:|---:|
| Head and neck | 12, 13 | 0.0145 | 31,860,000,000 | 31,860,000,000 | 0 |
| Liver | 14, 15 | 0.00774 | 270,900,000,000 | 270,900,000,000 | 0 |
| Lung adenocarcinoma | 16, 17 | 0.0276 | 9,272,000,000 | 9,272,000,000 | 0 |

The resulting pooled fit reproduces the authors’ rounded correlations of 0.80. Refitting two groups to those 25 entries separately puts five unchanged entries in the higher group, namely gallbladder, glioblastoma, melanoma, pancreatic ductal adenocarcinoma and testicular germ cell cancer. The pooled cluster refit is an additional sensitivity analysis.

| Entries | Rows | Pearson *r* | Spearman | Slope | R² |
|---|---:|---:|---:|---:|---:|
| Original | 31 | 0.8039 | 0.8096 | 0.5326 | 64.63% |
| Original, bone total only | 27 | 0.6965 | 0.7220 | 0.4758 | 48.52% |
| Original, four bone sites only | 30 | 0.7992 | 0.8030 | 0.5368 | 63.87% |
| Pooled | 25 | 0.7977 | 0.7982 | 0.4430 | 63.63% |
| Pooled, bone total only | 21 | 0.6737 | 0.6814 | 0.3668 | 45.39% |
| Pooled, four bone sites only | 24 | 0.7946 | 0.7971 | 0.4475 | 63.14% |

Table S1 discloses that it includes osteosarcoma overall and four anatomical sites. The four site probabilities sum to 0.03202%, compared with 0.035% overall. Those four rows account for 16% of the 25 observations and 32.35% of the centered sum of squares in log divisions. Keeping only the total reduces R² by **18.24 percentage points**. Keeping only the sites reduces it by **0.49 points**. The first choice also narrows the predictor range. The data do not establish one uniquely correct weighting of sites and totals.

Breast and prostate are absent. The authors cited insufficient normal stem cell data in [Point 4](https://arxiv.org/pdf/1501.05035v4#page=6). Neither the direction of the omission effect nor intentional selection can be inferred from this table.

## 4. What the reported 68.4% could mean

The technical response describes weighting by absolute risk and mentions the delta method. I fitted an intercept and slope to the 25 log-risk rows, minimizing Σ *wᵢ eᵢ*², where *e* is the log residual. Weighted R² is one minus the ratio of this loss to Σ *wᵢ*(*yᵢ* − weighted mean of *y*)². Squaring the weighted correlation gives the same result.

| Weight on squared residual | R² | Basal cell share of weights | Basal cell share of fitted SSE | R² after omitting basal cell |
|---|---:|---:|---:|---:|
| Equal | 63.63% | 4.00% | 7.70% | 58.78% |
| *p* | 69.41% | 64.57% | 11.03% | 36.12% |
| *p*² | **68.37%** | **95.63%** | **1.65%** | **35.50%** |

Multiplying a residual by *p* before squaring yields an effective weight of *p*². That convention is plausible because a small log residual corresponds locally to an absolute risk difference of approximately ln(10) × *p* × *e*. **Only the squared-risk reconstruction among these three rounds to 68.4%.** The match cannot establish which implementation the authors used.

Basal cell carcinoma has a printed lifetime risk of 0.30 and appears in the paper’s D group. Under squared-risk weighting its normalized weight is 0.30² / Σ *pᵢ*². Its weighted leverage is 0.981 on a 0–1 scale, so the fitted line passes close to it. This helps explain how a row can receive 95.63% of total weight and account for only 1.65% of residual error. Across all other single deletions R² ranges from 65.58% to 76.73%. The maximum occurs when omitting the overall colorectal entry.

The National Cancer Institute identifies [UV exposure as the risk factor most closely associated with basal cell carcinoma](https://www.cancer.gov/types/skin/hp/skin-genetics-pdq). [SEER reporting rules](https://seer.cancer.gov/archive/manuals/2024/SPCSM_2024_MainDoc.pdf#page=15) generally exclude ordinary cutaneous basal cell carcinoma. The weighted fit uses the table’s lifetime probabilities. Its weights cannot be read as case shares in a registry, and inclusion of this cancer is not itself an error.

## 5. Which numbers depend on the chosen reference?

**The prevention test.** Multiply all risks by 0.1 while keeping lifetime divisions fixed. Each log risk falls by exactly 1. With an intercept, the slope, residuals and centered outcomes stay the same. For weights *pᵏ*, all weights also scale by the same factor 0.1ᵏ, which cancels in R².

| Hypothetical scenario | 31 entries, equal weights | 25 pooled entries, squared-risk weights |
|---|---:|---:|
| Published inputs | 64.63% | 68.37% |
| All lifetime risks 90% lower | 64.63% | 68.37% |

[Wu et al., Nature, Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4836858/) previously illustrated the related constant-multiplier argument. Scaling down keeps every probability in bounds, including the FAP entry.

The causal problem goes further. Imagine a universally present exposure. In one hypothetical world its removal changes nothing. In another it prevents a fraction *f* of events in every category, applying the same event-level rule to overlapping outcomes. Both worlds give the same observed risks. Their risks under removal are *p* and (1 − *f*)*p*. Even *f* = 1 is possible in the construction without taking logs of zero. Only outside evidence about the exposure and a specified intervention can distinguish these worlds. This construction says nothing about which real intervention would work.

**The score test.** Multiplication of logarithms is mathematically defined. For *x* = log₁₀(*N*) and *y* = log₁₀(*p*), entering *cp* changes the product to *xy* + *x* log₁₀(*c*). Entering *N/h* changes it to *xy* − *y* log₁₀(*h*). Both shift different entries by different amounts.

| Values passed to ERS | Reversed pairs out of 465 | Low / high | Changed sides |
|---|---:|---:|---:|
| *p*, *N* | 0 | 22 / 9 | 0 |
| 100*p*, *N* | 44 | 19 / 12 | 3 |
| 100,000*p*, *N* | 81 | 17 / 14 | 7 |
| *p*, *N*/8 | 11 | 22 / 9 | 0 |
| *p*, *N*/80 | 24 | 22 / 9 | 0 |

Dividing an 80-year total by 8 or 80 gives an average per decade or year. Neither is a measured age-specific division count. Pairing it with lifetime risk changes the time basis on just one axis. These are alternative scoring rules. Correct conversion back to probabilities and lifetime counts restores the original results. The ranking depends on these reference choices, while the two division-only changes preserve every label. [Altenberg](https://arxiv.org/pdf/1501.04605v1) discussed a related time-unit issue and [the authors answered in Point 10](https://arxiv.org/pdf/1501.05035v4#page=11).

Even at constant *p/N* = 10⁻¹¹, the pairs (*N*, *p*) = (10⁷, 10⁻⁴) and (10¹⁰, 0.1) yield ERS −28 and −10. The product therefore differs from log risk per division, *y* − *x*. Replacing the product with that log ratio changes 15 assignments. Using the linear regression residual changes 11. No one of these scores identifies a causal fraction by itself.

## 6. Follow the denominator through the citations

| Source | What the number refers to |
|---|---|
| [Science, January 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4446723/), Figure 1 and following paragraph | About 65% of differences in risk across entries, calculated on logs. The authors go on to interpret the association causally and discuss prevention. |
| [Technical response v1, Point 4, p. 4](https://arxiv.org/pdf/1501.05035v1#page=4), January 2015 | After a separate weighted calculation of 68.4%, the authors write “and thus 2/3 of all cancer cases” for the included types. They use tentative language and discuss missing cancers. |
| [Technical response v4, Point 4, p. 6](https://arxiv.org/pdf/1501.05035v4#page=6), February 2016 | The explicit all-cases phrase disappears. The inference about incidence remains with a stated assumption about the distribution of inherited and environmental factors. |
| [Tomasetti, Li and Vogelstein, Science, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5852673/), Figure 2 | A separate analysis estimates a 66% replication-related share of driver mutations across 32 cancer types weighted by UK incidence. The authors explain how prevention can still be substantial. |
| [Harrison and Doe, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8403608/), [accepted manuscript pp. 3, 17, 20](https://researchonline.ljmu.ac.uk/id/eprint/15281/3/The%20Modification%20of%20Cancer%20Risk%20by%20Chemicals%20.pdf#page=3) | The introduction invokes “over 60% of cancers” and cites the 2015 Science paper as reference 5. The discussion describes a 60/40 prevention split as a disputed hypothesis. |

The 2021 paper directly cites the 2015 article. The text does not establish reliance on either preprint, wholesale endorsement of the hypothesis or a clinical consequence. Variation between entries, the fraction of mutations and the fraction of cases prevented by a particular intervention are three different quantities.


## 7. A later manuscript used the fitted boundary

[Lotz, Furney and Virós](https://pure.manchester.ac.uk/ws/files/64645075/Lotz_et_al_combined.pdf#page=14) used the adjustment 18.49 to ask how small the susceptible melanocyte population would have to be for melanoma subtypes to cross score zero. See the [division formula](https://pure.manchester.ac.uk/ws/files/64645075/Lotz_et_al_combined.pdf#page=13), [score equation](https://pure.manchester.ac.uk/ws/files/64645075/Lotz_et_al_combined.pdf#page=14) and [thresholds](https://pure.manchester.ac.uk/ws/files/64645075/Lotz_et_al_combined.pdf#page=15) on manuscript pp. 12–14 and [Figure 4](https://pure.manchester.ac.uk/ws/files/64645075/Lotz_et_al_combined.pdf#page=30). [Manchester lists this work as submitted in 2018](https://research.manchester.ac.uk/en/publications/the-dynamics-of-mutation-rate-aging-and-extrinsic-risk-in-melanom/). The authors themselves questioned the score’s treatment of UV exposure.

For the BRAF example, I applied their approximate 50% share to the Table S1 melanoma probability, giving a modeled lifetime risk of 0.01015. Assume two divisions **per year** for 80 years, 3.8 billion melanocytes and a susceptible fraction *f*. Then *N* = 162 × 3,800,000,000 × *f* − 2. Solve offset + log₁₀(0.01015) × log₁₀(*N*) = 0 for *f*.

| Offset used | Susceptible fraction at zero, as a percentage | Adjusted score at 1% susceptible |
|---|---:|---:|
| 18.49 from the manuscript | 0.306% | −1.025 |
| 18.491137 from the 31-entry fit | 0.306% | −1.024 |
| 20.790363 after omitting FAP colorectal and refitting | 4.361% | +1.275 |

The first calculation agrees with the manuscript’s approximate fraction of 0.003. The last is my sensitivity test. The threshold is 14.25 times the first value under those assumptions. The percentage here concerns susceptible cells in a model. It does not measure a change in patients’ risk or the proportion of cases caused by UV. The example establishes numerical dependence on the chosen offset and leaves the manuscript’s other analyses untested.

## Reproduce the calculations

Download [this exact TSV revision](https://gist.githubusercontent.com/lmmx/4ab13755925e068d2999/raw/542332f2ec4a6b09a652ee5f7c034bfea1bc2716/tomasetti-vogelstein-table-s1.tsv) as `input.tsv` without opening and resaving it. It is a community transcription used for convenience. [The printed table](https://bionumbers.hms.harvard.edu/bionumber.aspx?id=111704) controls. Save [reproduce.py](reproduce.py) alongside it and run with Python 3.10 or later.

```text
python -I reproduce.py input.tsv results
```

The script uses the standard library offline. It checks the raw TSV SHA-256 before doing any calculation. Row IDs follow the original table, starting at 1. Of the four numerical columns used, three entries in the TSV differ from the printed values. The script substitutes 864,000 for the esophageal stem cell count (row 9), 585,000,000 for papillary/follicular thyroid lifetime divisions (row 30) and 58,500,000 for medullary thyroid lifetime divisions (row 31). Row 1 is acute myeloid leukemia. Unused columns were not audited. A separate input transcription from the printed pages gave the same model results.

The script hashes the 31 adjusted scores as two-place decimals in Table S1 order, with no leading plus, one LF after every value and no header. The reference hash comes from independent transcription of the Figure 2 labels, with glioblastoma clarified in v4 Point 11. Compare `results/row_scores.csv` against that figure directly. [run.txt](run.txt) includes the full-precision fits, pooling checks and output hashes. The two cut tables, the 31 single deletions, weighted omissions, reference tests and regression fits are written to the output directory.

**Scope and disclosure.** AI-assisted review by r3l1c7 using Codex (GPT-6), 18 December 2026. The starting material included suggested criticisms and calculations. This was an independent recalculation with prior knowledge of the claims. The full Science article, printed table, division formula and authors’ subsequent responses were available. The complete supplement and original analysis code were unavailable for this check. I did not establish the original weighting convention or audit all biological inputs, supplementary simulations or references. No conclusion about individual cases or misconduct follows from these checks.
