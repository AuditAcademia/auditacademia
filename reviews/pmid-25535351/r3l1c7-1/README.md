# The paper said incidence. The source counted deaths.

[Tomasetti, Marchionni, Nowak, Parmigiani and Vogelstein](https://doi.org/10.1073/pnas.1421839112), PNAS 112, 118–123. Online 22 December 2014, issue dated 6 January 2015. [Methods note on identifiability](IDENTIFIABILITY.md) · [Reproduction code](reproduce.py) · [Numerical output](run.txt) · [All checks and machine-readable results](review.json).

**Three fits best under the original comparisons in this reconstruction.** What those comparisons measure matters. All three numbers on the lung graph can be recovered from a mortality table. One choice of age supplies all three colorectal numbers. A separate arithmetic discrepancy concerns the four-driver prediction. None of those observations supplies a replacement count for patients.

## 1. Rebuild Figure 3 from reference 23

On pp. 119 and 121 the paper describes a 16.2-fold increase in lung adenocarcinoma incidence among smokers. Its statistical methods name [Jha et al., Table 2, p. 346](https://www.nejm.org/doi/pdf/10.1056/NEJMsa1211128#page=6) ([accessible copy](https://2024.cnpt.es/assets/docs/noticias/81.pdf#page=6)). Read the heading and the lung cancer row.

|Adjusted hazard ratio for lung cancer death, ages 25–79|Women|Men|Equal-weight mean|PNAS Figure 3|
|---|---:|---:|---:|---:|
|Point estimate|17.8|14.6|16.2|16.2|
|Lower 99% limit|11.4|9.1|10.25|10.25|
|Upper 99% limit|27.8|23.4|25.6|25.6|

The source counts 267 lung cancer deaths among current smokers and 61 among never-smokers for women, 348 and 44 for men. Those counts alone cannot reconstruct adjusted hazard ratios. The averages above use the published ratios and limits.

Three distinctions need a bridge. Death depends on diagnosis, survival, timing and competing events. The source combines lung histologies. Its exposure is current smoking, whereas the sequencing comparison groups current and former smokers regardless of duration (244 vs 37 never-smokers). A lethal disease can have similar incidence and mortality contrasts under additional assumptions. This paper does not demonstrate the agreement for these groups. Averaging endpoints is reproducible. Coverage as a combined 99% interval requires a specified estimand and uncertainty calculation.

Two other citations on p. 119 reinforce the need for an endpoint check.

- [Peto et al., Figure 3, reference 18](https://www.bmj.com/content/321/7257/323#F3) shows cumulative risk of lung cancer death by age and smoking cessation. It cannot on its own validate an age-invariant ratio of new adenocarcinoma diagnoses.
- [Doll et al., Table 1, reference 22](https://www.nature.com/articles/6602359/tables/1) lists standardized lung cancer mortality per 100,000 per year in British doctors. Dividing 68.8 and 415.2 by 16.9 gives 4.07 for former cigarette smokers and 24.57 for those smoking at least 25 per day. Those reproduce the approximate fourfold and 25-fold statements using deaths across lung cancers.

## 2. Change the comparator and hold the tumor proxy fixed

[Freedman et al., NIH-AARP, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2601691/#T3) reports new adenocarcinomas. I summed the four displayed former and current cigarette rows within each sex. The reference group had never smoked cigarettes, pipes or cigars. The study used a lifetime cigarette threshold, unlike the PNAS definition. The displayed rows do not exhaust the histology totals.

|Group|Former and current cases / person-years|Never cases / person-years|Crude rate ratio (approx. 95% interval)|Current alone vs never|
|---|---:|---:|---:|---:|
|Men|1,493 / 1,387,984|63 / 498,237|8.51 (6.61–10.95)|16.55|
|Women|886 / 740,276|102 / 597,856|7.02 (5.72–8.61)|12.15|

For men, (1493/1387984)/(63/498237) = 8.50689. The approximate log rate ratio standard error is √(1/events₁ + 1/events₀) under independent Poisson counts. These are crude contrasts constructed from displayed rows. The original age mix, adjustments and selection differ. The current-only comparison within this cohort helps isolate the role of exposure grouping. It leaves age and other confounding open.

## 3. Rebuild Figure 4 from reference 14

[Dowty et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3887142/#T2) reports age-specific incidence hazard ratios for inherited MLH1 variant carriers relative to population rates. Apply the same averaging rule at every listed age.

|Age|Men (95% limits)|Women (95% limits)|Mean (averaged limits)|
|---|---:|---:|---:|
|40 or younger|183 (102–328)|45.4 (19.4–106)|114.2 (60.7–217)|
|50|84.3 (30.9–230)|74.1 (29.3–187)|79.2 (30.1–208.5)|
|60 or older|7.8 (1.5–41.5)|37.0 (12.7–108)|22.4 (7.1–74.75)|

The first row exactly matches Figure 4. PNAS calls the result age-adjusted on p. 120 and explains on p. 121 why competing risks make older ages difficult. The youngest row still needs a justification for the tumor sample. The age-specific background changes too. A declining relative hazard need not mean declining absolute risk.

Figure 4 also compares different ways of defining the group. The tumor contrast uses silenced versus normal MLH1 expression. Dowty classifies people by inherited variants. [The cited TCGA paper](https://www.nature.com/articles/nature11252) documents MLH1 methylation in 19 of 30 hypermutated tumors with complete data. [GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1211/) explains how acquired promoter methylation can silence MLH1 in sporadic tumors. Equivalence of the two contrasts requires evidence.

## 4. Check the plotted predictions against the text

Page 123 specifies equal fitness increments for both figures. The resulting exponent is 1 plus the sum of reciprocals through 1/(n−1). For four drivers this gives **3.23^(17/6) = 27.7166**. Applying it to 2.58 and 4.05 gives 14.66–52.62. Page 120 instead prints **33.7 (17.17–66.43)**. Cubing all three inputs reproduces all three printed values after rounding.

|Lung driver count|Growth rule|Figure 3 measured|Results text|
|---|---:|---:|---:|
|2|10.43|10.42|10.4|
|3|18.75|18.74|18.75|
|4|27.72|27.67|33.7|

All twelve blue estimates in Figures 3 and 4 fall within 0.23 native pixels of the growth predictions using color-weighted centers. The printed 33.7 would sit about 25 pixels above the four-driver mark. The graph agrees with the growth rule. The original program is needed to establish which exponent generated the reported fit statistic.

**A second arithmetic check.** On p. 120 the paper says 89% of lung adenocarcinoma patients have nonlocalized disease, split between 22% regional and 57% metastatic. The components add to **79%**. [NCI SEER, 1975–2010 review, Table 15.12](https://seer.cancer.gov/archive/csr/1975_2010/results_merged/sect_15_lung_bronchus.pdf#page=12) shows 15% localized, 22% regional, 57% distant and 6% unstaged among 269,536 invasive lung and bronchus cancers in 2003–2009. Excluding unstaged cases gives approximately 79/94 = 84%. That broad table cannot establish a corrected adenocarcinoma percentage. This affects the argument about advanced disease, separate from the two ratios.

## 5. Which count fits best?

PNAS compares the transformed bootstrap distribution with a distribution for the epidemiological comparison. The Kolmogorov–Smirnov distance D is the maximum vertical separation between their cumulative distribution functions. A smaller D ranks candidates. Even the smallest D can be large.

I used the printed proxy median and limits as the 50th, 2.5th and 97.5th percentiles. Transform a standard normal deviate on the log scale with separate slopes on each side of zero so the three quantiles match. Raise that positive variable to the growth exponent. For the comparator I used three alternatives.

1. A normal centered at the point, with SD equal to interval width divided by twice the appropriate normal critical value.
2. The same SD with the center at the interval midpoint. This matches both endpoints. The implied centers are 17.925 and 138.85.
3. A positive distribution matching the three log quantiles as above, using 99% for Jha and 95% for the others. The two normals can give some probability to negative ratios.

|Reference|Normal at point|Normal at midpoint|Log quantiles|
|---|---:|---:|---:|
|PNAS lung|3|3|3|
|NIH-AARP former + current, men|2|2|2|
|NIH-AARP former + current, women|2|2|2|
|NIH-AARP current only, men|3|3|3|
|NIH-AARP current only, women|2|2|2|
|MLH1 age ≤40|3|3|3|
|MLH1 age 50|2|3|2|
|MLH1 age ≥60|1|2|2|

Among two, three and four drivers the midpoint reconstruction gives lung D = 0.805, 0.204, 0.677 versus 0.80, 0.21, 0.69 printed. For colorectal cancer it gives 0.918, 0.406, 0.973 versus 0.91, 0.42, 0.98. The script checks all six plotted counts. It evaluates CDFs on a 20,000-step prediction quantile grid. Monotonicity bounds the distance missed between knots by 0.00005. That numerical tolerance says nothing about uncertainty in the distribution assumptions.

There is a useful diagnostic. If 6.89 is a lower 2.5% quantile, the corresponding three-driver quantile is 6.89^2.5 = 124.61. If 114.2 is the comparator median, the CDF gap between those numbers must reach at least 0.50 − 0.025 = 0.475. This exceeds 0.42. A midpoint-centered normal could explain the difference. The precise interval method and the empirical draws matter. This conditional check does not prove an error in the original program.

## 6. What can tumor mutations divided by age measure?

[The methods note](IDENTIFIABILITY.md) shows two different histories with identical annualized counts, why a mixed-path ratio can depend on age, and two/four-driver mixtures matching each central ratio without any three-driver path. The authors acknowledge mixtures, epigenetic steps, later drivers and conditional bounds. [Armitage and Doll (1954), p. 9](https://sites.math.rutgers.edu/~jcg219/courses/spring2019/math495/resources/math/armitage_doll_original.pdf#page=9) also explained how fewer stages could generate the same age pattern. The historical analysis did not require finding six or seven coding mutations in every exome.

- [Miller et al.](https://pubmed.ncbi.nlm.nih.gov/18006932/) found higher bronchial proliferation markers in current smokers. The marker did not distinguish lung cancer or COPD status after adjustment. [Yoshida et al.](https://pubmed.ncbi.nlm.nih.gov/31996850/) observed heterogeneous burdens in normal bronchial cells. Neither directly measures this cohort’s lifetime division histories or the precise LUAD cell of origin.
- [Lee et al.](https://www.nature.com/articles/s41467-022-29920-2) studied 152 crypts from ten people with Lynch syndrome. Most normal tissue had broadly ordinary mutation rates. A rare apparently normal crypt showed mismatch repair deficiency. Timing of repair loss matters.
- [Takahashi et al.](https://pubmed.ncbi.nlm.nih.gov/20129250/) found inflammation-linked promotion in mice. [CANTOS](https://pubmed.ncbi.nlm.nih.gov/28855077/) reported an exploratory human lung cancer signal and increased fatal infection or sepsis. [CANOPY-A](https://pubmed.ncbi.nlm.nih.gov/37788412/) found no disease-free survival benefit in a different postoperative setting. These results do not measure a smoking promotion multiplier.
- [Pleguezuelos-Manzano et al.](https://pubmed.ncbi.nlm.nih.gov/32106218/) linked a bacterial exposure to a mutational pattern also detected in colorectal tumors. A microbial contribution can act through mutation. These observations do not determine the fraction explained by microbes, inflammation or specific driver events in the PNAS samples.

## 7. Where the graph traveled

The lung plot, red line, incidence label and paper title appear in University of Illinois [BIOE 505, fall 2019, PDF p. 9](https://courses.grainger.illinois.edu/bioe505/fa2019/Lecture_10_negative_binomial_distribution_cancer.pdf#page=9) and [BIOE 310, fall 2026, PDF p. 93](https://courses.grainger.illinois.edu/bioe310/fa2026/BIOE310_Lectures_1_to_13_small-pages-2.pdf#page=93). These are two appearances of substantially the same slide. They establish slide reuse only. [Nussinov et al. (2019), reference 177](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1006658#ref177) explicitly call three a modeling estimate and discuss alternatives. The [2017 Science caption](https://pmc.ncbi.nlm.nih.gov/articles/PMC5852673/#F2) uses three events to simplify the illustration. No evidence here links the four-driver discrepancy to its 66% calculation.

## Reproduction and limits

Run `python -I reproduce.py` with Python 3.10 or later and compare with [run.txt](run.txt). Use `--json` for the numerical fields in [review.json](review.json). The program uses only embedded transcriptions and the standard library.

For an independent chart check, decode the two original RGB images on PDF page 4 without resizing (679 × 474 and 679 × 446). From the top left, count rows and columns from zero. For each y-axis tick use the mean darkness across columns 78–86 or 114–121, respectively. Take the darkness-weighted center within two rows of each tick and fit value against row by least squares. Use the blue mark x centers 110, 218, 327, 436, 545, 654 and 144, 246, 349, 451, 553, 656. In each 17-pixel window take rows with at least six pixels where blue exceeds both other channels by over 100. Round the mean row half upward. In that row ±2 use offsets ±3, ±4, ±5, weighting by positive blue excess over the larger of red and green. This avoids the vertical bar. For the red line weight by positive red minus green minus 70 at column 150 within two rows of 310 and 321. The four-driver crossbar in Figure 3 centers at row 261.5 by threshold alone at 50, 75, 100, 125 and 150. Small changes in image decoding affect subpixel precision.

I could not recover the authors’ selected patient list, resampling code, 10,000 bootstrap values or exact comparison distributions. Table 1 gives 5.72/1.54 = 3.71 while the paper reports 3.23 for the resampled ratio. The two operations can differ. Releasing those inputs would allow an exact rerun. No patient files, course slides or source PDFs are redistributed.
