# The 66% stayed. What changed?

[Tomasetti, Li and Vogelstein, Science (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5852673/) estimated how often different processes contributed **driver mutations**. [Hu and colleagues, 2019, p. 974, section 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6717408/#sec2) cited that paper as reference 2 and wrote **“66% of cancer”**. The percentage stayed. The word that tells readers what to count disappeared.

Hu and colleagues advocate prevention and dispute the weight given to chance. The wording could be shorthand. The original authors explicitly explain why one person can have mutations of several origins and still have a preventable cancer. This is one documented citation, with no evidence here of how common the change is or whether it altered care.

## Put the same 300 events into 100 cases

Give each hypothetical case three necessary events. Make 198 replicative (R), 87 environmental (E) and 15 hereditary (H). That preserves the published rounded split of 66%, 29% and 5%. Cases 86–100 each keep one H. Suppose an intervention removes every E, and no other event or route replaces it during follow-up. In this example a case with any E is prevented.

|Cases prevented|EEE|EER|EHR|ERR|HRR|RRR|E events|H events|R events|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|29|29|0|0|0|15|56|87|15|198|
|42|3|39|0|0|15|43|87|15|198|
|87|0|0|2|85|13|0|87|15|198|

Read the middle row across. Three people carry three E each. Another 39 carry two E each. That uses all 87 E events in 42 people. The other 58 have none. The paper cites a historical estimate of 42% preventability. The row shows compatibility. The two other rows show why the event totals cannot establish that estimate.

At most three E fit in a case, so at least 87/3 = 29 cases must carry one. At most 87 can. The script constructs every integer in between, including both endpoints, and checks feasibility a second way. These are **59 possibilities under the toy assumptions**. The bounds have no confidence level and imply no personal risk. Actual tumors need not have three drivers. This experiment preserves only the rounded totals, leaving the original cancer-specific inputs free.

## Recount the original illustrations

I counted the colored dots in the [archived Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5852673/#F2). Each panel shows 20 people with three events each. The script records the letters for each icon in reading order. The dots support all four rounded R percentages.

|Panel|E|H|R|R out of 60|People with E|
|---|---:|---:|---:|---:|---:|
|A · Planet B|36|0|24|40%|18|
|B · Lung|39|0|21|35%|18|
|C · Pancreas|11|3|46|76.67%|8|
|D · Prostate|0|3|57|95%|0|

These are schematic people. For example, 20 icons can only show case percentages in steps of five. The three dots simplify the illustration. They cannot establish how many events the authors assumed across all 32 types.

**Planet B.** Tenfold risk relative to an exposure-free baseline yields a preventable fraction of 1 − 1/10 = 90% if removing the exposure restores that baseline. Hold two RRR cases fixed. Among the other 18, let a, b and c count ERR, EER and EEE. The total R count is 6 + 2a + b. Of 190 nonnegative triples summing to 18, ten give exactly 24 R events. Every count from 6 to 42 is feasible, or 10% to 70% R. Counting configurations gives no probability for any of them. The figure's 40% is possible. The risk ratio alone leaves it undetermined.

If each of three origins were independently R with probability q, the unaffected fraction would be q³. At 90% preventability that gives q ≈ 0.464159. Setting q to 0.40 instead gives 93.6% preventability. That is an added independence assumption. The original supplementary derivation remains unchecked.

**The word “always”.** [Science p. 1333](https://www.sciencemagazinedigital.org/sciencemagazine/24_march_2017?pg=147) states a strict inequality. For an equal number of necessary events per case, each case's E fraction is at most its indicator of any E. Averaging gives a weak inequality, strict if some cases mix E with another source. With 18 EEE and two RRR both fractions equal 90%. With 18 EEEE and two RRR the pooled E share becomes 72/78 = 92.31%, while 90% of cases still depend on E. A reviewer can settle the scope by checking the allowed event mixtures and weighting in the supplement.

## Follow the wording and the intervals

- **Two ranges for one estimate.** [The digital issue, p. 1332](https://www.sciencemagazinedigital.org/sciencemagazine/24_march_2017?pg=146) and the PMC manuscript both give **67–84%** in the pancreatic paragraph and **82–94%** in the Figure 2C caption. Both describe 95% confidence intervals for 77% R. The caption starts five points above the estimate. Some interval methods can exclude a point estimate. The concern is that the two ranges differ without explanation. The dots and the subtraction 100 − 18 − 5 = 77 cannot pick the intended interval. [PubMed's figure record](https://pubmed.ncbi.nlm.nih.gov/28336671/#figures) carries the caption. It is another display of the figure, without an independent calculation.
- **Prior lung evidence.** The [lung paragraph on p. 1332](https://www.sciencemagazinedigital.org/sciencemagazine/24_march_2017?pg=146) states that “no hereditary factors have been implicated in lung adenocarcinomas” and cites reference 19. [Bell et al. (2005)](https://pubmed.ncbi.nlm.nih.gov/16258541/) described a family with inherited EGFR T790M. [Gazdar et al. (2014), Figure 1 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509739/#F1) confirmed the variant in blood from a patient with lung adenocarcinoma. Their selected series of 19 cases included 11 confirmed, one obligate and seven assumed carriers. All 14 with histology had at least one adenocarcinoma. [INHERIT (2023)](https://pubmed.ncbi.nlm.nih.gov/37579253/) later reported variable penetrance. This challenges the categorical wording. A rare predisposition could have little impact on a population calculation. No change to 66% can be quantified here.
- **Where the claims traveled.** [Charlotte Bath, The ASCO Post, 25 May 2017](https://ascopost.com/issues/may-25-2017/recognizing-major-role-of-random-mutations-in-causing-cancer-does-not-diminish-importance-of-primary-prevention/) retained the mutation denominator, quoted the lung statement and used 67–84% for pancreas, 62 days after publication. See the indexed article under “Role of Random Mutations Varies”. The direct URL sometimes redirects to the home page. [BioNumbers 115306, version 1](https://bionumbers.hms.harvard.edu/bionumber.aspx?id=115306&s=n&v=1) quotes the lung sentence in Comments. Its main number concerns preventability. Quoting a sentence does not establish endorsement.

## What the subtraction checks

The study estimated E and H for 32 types and assigned the remainder to R. The rounded UK figures give **100 − 29 − 5 = 66**. This verifies the subtraction only. R includes endogenous chemical damage. The paper discusses unrecognized environmental influences, future prevention and assumptions intended to avoid undercounting E. [Wu et al. (2018), Figure 2](https://www.nature.com/articles/s41467-018-05467-z#Fig2) already discussed unknown non-intrinsic contributions. If a quarter of the residual were unresolved, 49.5% would remain assigned to R. This scenario has no estimated probability. Errors in the inputs could shift the estimate either way.

Two questions for a rerun follow.

1. If exposure triples the overall mutation rate above a comparable baseline, the excess fraction is (3 − 1)/3. Start with one driver among 100 events and add 200 events containing zero, two or nine drivers. The added share among drivers is then 0%, 66.7% or 90%. Connecting total burden to selected drivers requires a model of both mutation and selection. See [Temko et al.](https://pubmed.ncbi.nlm.nih.gov/29748584/) and [Cannataro et al.](https://pubmed.ncbi.nlm.nih.gov/35580068/).
2. With normalized incidence weights w, driver counts per case d and R fractions r by type, an incidence-weighted mean is Σwr. Pooling events gives Σwdr / Σwd. Pooled minus incidence-weighted equals the weighted covariance of d and r divided by the weighted mean of d. To determine the effect, recover the actual weights and counts. Neither example diagnoses a specific spreadsheet error.

Direct intervention evidence matters. In [Choi et al.](https://pubmed.ncbi.nlm.nih.gov/31995688/), among people with H. pylori and a first-degree family history of gastric cancer, 10 treatment recipients developed gastric cancer versus 23 placebo recipients. For inflammation, [CANTOS](https://pubmed.ncbi.nlm.nih.gov/28855077/) reported an exploratory lung cancer signal and more fatal infection or sepsis. [CANOPY-A](https://pubmed.ncbi.nlm.nih.gov/37788412/) found no disease-free survival benefit after lung cancer surgery and chemotherapy. The populations, interventions and endpoints differ. Neither infection nor inflammation can be sized by subtracting two mutation shares from 100.

## What a 100-fold shift can hide

The [Table 1 analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC5852673/#T1) compares risks and stem cell divisions across 17 tissues within countries. The paper cautions against estimating a cancer-specific R contribution from the correlations. Squaring the longest-window median 0.80 gives 0.64. The UK estimate comes from a separate calculation.

Multiplying positive risks by a common M adds log₁₀(M) to every log risk. Subtracting the mean cancels that constant, preserving Pearson r. This holds for any initial correlation with nonzero variation. An exact positive power law would give +1. To get 0.80 the script uses centered orthogonal unit vectors X and Z over 17 entries, log divisions 10 + 4X and log risk −5 + 2(0.8X + 0.6Z). All 69 synthetic multipliers from 1 to 100 keep probabilities valid and r at 0.80. Only a reversible causal 100-fold risk change would justify a 99% reduction on removing that exposure. Tissue-specific effects can move r. A multiplier of hazards need not multiply cumulative risk. [Wu et al. (2016), Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4836858/) illustrated common scaling for the earlier paper.

I count 46 country entries in the [Figure 1 histogram](https://pmc.ncbi.nlm.nih.gov/articles/PMC5852673/#F1). Of those, 41 fall in bins starting at 0.70 or higher, consistent with the reported 89% subject to bin boundaries. The graph cannot identify exact ties or tell us which countries contributed. Table 1 flags missing older ages in Africa.

### Independent reconstruction for the youngest window

I used [IARC, Cancer Incidence in Five Continents, Volume X, detailed data](https://ci5.iarc.who.int/previous/download/), ages nominally 0–74. Follow the source conditions. No IARC rows are redistributed. The two scripts use only the Python 3.10+ standard library.

1. Use [Liu et al., Supplementary Method 1](https://link.springer.com/article/10.1186/s12885-022-10219-w) to group site codes. For each five-year bin sum cases, counting person-years once per sex. Use female denominators for breast and ovary, male for prostate and testis, combined otherwise. Compute 1 − exp(−5 × sum of the first 15 rates). Site codes can cover wider categories than the labels of the division proxies.
2. Sort each type separately. All 7,191 values from 423 registries match Liu's Additional file 2, Table S5 within 5.1 × 10⁻¹⁶ in absolute probability. Sorting loses geography. This is a different S5 from the original Science paper.
3. Take unweighted site medians by the three digits after the first digit of the registry ID. Omit 15 zero cells across eight areas when taking logs. Retain all other positive sites. For division proxies use s(2+d)−2 with [Pénisson et al., S6.1](https://www.nature.com/articles/s41467-022-34760-1) parameters, pooled pancreatic components and overall osteosarcoma from [2015 Table S1](https://bionumbers.hms.harvard.edu/bionumber.aspx?id=111704). These are proxy totals. The later proxy source includes estimates for an 80-year horizon.
4. Independently check r with pairwise differences. Compare against a profile using each tissue's median risk in the other 67 areas. That profile gives a median r of 0.969088, higher in all 68 comparisons. It uses cancer outcomes in other populations. Shared exposures, biology, ascertainment and overlapping reference sets preclude a causal ranking or 68 independent trials.

|Choice|Areas included|Median r|
|---|---:|---:|
|Three-digit areas|68|0.745238|
|Separate Martinique, leave Hawaii with US|69|0.744884|
|First four digits, separate both|70|0.740383|
|All 17 risks positive|60|0.748885|
|Floor the developmental doublings as in S6.1|68|0.743885|
|2015 rounded totals, omit breast and prostate|68|0.714805|

The first median rounds to the paper's 0.75 in the 0–75 column. Dividing every positive risk by 100 changed no coefficient there by more than 3.34 × 10⁻¹⁶. The 69-area version rounds to 0.74. The country mapping remains unverified. The 15-type comparison changes both the sites and the estimates, especially esophagus. The half-minimum sensitivity uses half the smallest positive value for the same site across areas. One registry has no recorded person-years at 75–79. Dropping it as a check on the last age bin leaves 67 areas and a median of 0.745593.

## Reproduce and resolve

Run `python -I reproduce.py` for the printed numbers and examples. Add `--json` for the 59 allocations and 190 triples. For the registry sensitivity, download the [CI5-X detailed ZIP](https://gco.iarc.who.int/media/ci5/data/CI5-Xd.zip) under [IARC's terms](https://ci5.iarc.who.int/previous/download/) and [Liu's Additional file 2](https://static-content.springer.com/esm/art%3A10.1186%2Fs12885-022-10219-w/MediaObjects/12885_2022_10219_MOESM2_ESM.xlsx). Run `python -I registry.py CI5-Xd.zip 12885_2022_10219_MOESM2_ESM.xlsx`. It prints and verifies both SHA-256 digests. Compare with [run.txt](run.txt). Machine-readable results are in [review.json](review.json) under `audit_data`.

The methods attachment and Science Tables S1–S6 were inaccessible. Resolving the open questions calls for the exact country and age mapping, the derivation for Planet B, the pancreatic interval calculations and the UK type-by-sex estimates, counts and weights. I found no linked correction resolving the ranges in the records checked. The review supplies no revised population estimate.
