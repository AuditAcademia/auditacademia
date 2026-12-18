# Can you get 5.62 from these ten dots?

Armitage and Doll, [British Journal of Cancer 8, 1–12 (1954)](https://doi.org/10.1038/bjc.1954.1). On [page 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC2007940.1/PMC2007940.1.pdf#page=4), find the lower left plot and the male rectum row directly below it. Both refer to code 154. Table I gives **5.62**. I went back to the two national volumes cited on p. 12 and got **6.1255**. The independent scan reading gives **6.1290** using both plotted coordinates.

This remains an open discrepancy. Recovering the authors’ calculation could resolve it. A value near 6.13 would actually move this example **closer** to their proposed slope of six.

[All 168 readings](points.csv) · [17 panel comparisons](slopes.csv) · [Numerical report](run.txt) · [68 review answers and source hashes](review.json)

## From the original registrations to the slope

Open Tables Part I, Medical from the Registrar General for [1950](https://archive.org/details/sid14149340) and [1951](https://archive.org/details/sid14162450), published in 1952 and 1953. In each, note 5 specifies home population for these rates. Read the male home column of Table 1 on printed p. 2 (PDF p. 12, sideways). Read the male 154 column in the lower half of Table 17 on p. 139 (PDF p. 149). Counts and populations below come from those historical books.

|Age|Deaths 1950|Deaths 1951|Home population 1950, thousands|1951, thousands|Pooled rate per million|
|---|---:|---:|---:|---:|---:|
|25–29|7|3|1673|1603|3.0525|
|30–34|15|15|1515|1531|9.8490|
|35–39|27|40|1693|1627|20.1807|
|40–44|72|75|1688|1683|43.6072|
|45–49|111|116|1529|1568|73.2967|
|50–54|193|176|1293|1326|140.8935|
|55–59|330|283|1088|1095|280.8062|
|60–64|461|440|950|950|474.2105|
|65–69|608|633|784|779|793.9859|
|70–74|795|707|596|587|1269.6534|

For each row take 1000 times the combined deaths divided by the two population entries added together. Use x = log₁₀(midpoint age) with ages 27.5 through 72.5, and y = log₁₀(rate). Fit a free intercept and slope. With overbars denoting means,

    b = Σ(xᵢ − x̄)(yᵢ − ȳ) / Σ(xᵢ − x̄)².

Converting the rate unit changes the intercept alone. In a spreadsheet, filter [points.csv](points.csv) to Rectum M. With its ten rows under the original header, use `=SLOPE(F2:F11,E2:E11)` for the scan and `=SLOPE(F2:F11,G2:G11)` for the age-midpoint reading.

|Reconstruction|Slope|
|---|---:|
|Table I|5.620|
|Original national tables, pooled|6.126|
|National tables, 1950 and 1951 separately|6.042 and 6.319|
|National tables, omit each group in turn|6.068–6.208|
|Scan, both coordinates, adjusted for axis tilt|6.129|
|Scan, same y with midpoint ages|6.198|
|WHO Mortality Database, pooled|6.127|
|WHO population weights / death-count weights / Poisson count model|6.074 / 6.432 / 6.450|

Pooling both sexes in the printed sources gives 5.60995. This exploratory near match changes the population and rounds to 5.61. It gives no evidence that the authors pooled sexes. For an exact power curve, doubling age multiplies the rate by about 49 using 5.62 or 70 using the plotted estimate. These are comparisons of population curves.

## Could rounding or the drawing explain it?

The paper says it chose a slope of six for the guides (p. 3). The nine Table I regressions are separate. I read all 17 panels, measuring 168 visible points. The separate midpoint fits span 3.845 to 9.896. Each of the nine midpoint fits is above the printed coefficient. That common direction argues for caution about scan precision.

I also tested a plausible manual calculation after seeing the results. Round pooled rates per million to whole units, retain positive rounded rates, then round both logs to hundredths before regression. The last column matches five published values to two decimals, including both pancreas rows. This is one possible historical convention. The worksheet is missing.

|Panel|Table I|Scan x and y|National, visible ages|National, rounded inputs|
|---|---:|---:|---:|---:|
|Oesophagus M|6.26|6.274|6.414|6.258|
|Stomach M|5.91|6.002|5.893|5.887|
|Stomach F|5.27|5.407|5.276|5.279|
|Pancreas M|5.76|5.793|5.671|5.762|
|Pancreas F|6.48|6.396|6.742|6.480|
|Colon M|5.18|5.167|5.206|5.175|
|Colon F|4.97|5.061|5.059|5.064|
|Rectum M|5.62|6.129|6.126|6.090|
|Rectum F|5.03|5.014|5.060|5.034|

Female pancreas has one death at 25–29 across the two volumes, about 0.302 per million. Its logarithm is below the plotted range. Including that positive rate gives **7.128**, using nine visible ages gives **6.742**, and the rounding procedure gives **6.480**. Male prostate has zero deaths at 25–29. Both show nine dots. The authors warn about small counts. For female stomach the two endpoint counts imply relative Poisson errors of 18% and 2%, agreeing with p. 2.

### Moving every point at once

The [scan reader](read_scan.py) uses the native 4024 × 5700 images. In each plot it measures six horizontal and four vertical tick positions, estimates the tilt of the two axes separately and applies linear calibrations. Pixel origins are at top left. A distance transform identifies ink at least nine pixels inside a mark. Component centroids locate dots with maximum interior distance at least 12.5 pixels. [All coordinates and axis samples](marks.json) are retained. Ignoring tilt gives 6.066 for male rectum. A separate set of ten readings supplied with the question gives 6.142 and 6.212. Differences in calibration matter.

At fixed age midpoints the largest possible decrease per pixel of vertical movement is the sum of absolute centered x values divided by their sum of squares and by 234.805 pixels per decade. That is 0.02742 per pixel. Reaching 5.62 needs at least 21.06 pixels. The largest measured dot core radius is 14.318 pixels.

**What if both coordinates move?** Keep calibration fixed. Allow each center to move anywhere within a disk of radius 14.318 native pixels, even if every move favors the printed answer. A conservative slope floor is **5.656**, above the upper rounding boundary 5.625. Here is the calculation in [reproduce.py](reproduce.py).

- Center the measured log vectors x and y. For target b = 5.625, the numerator of the fitted slope minus b times its denominator is F = x·(y−bx) = 0.090758.
- Let A and B be the two rows of the pixel-to-log linear map, R the radius and n the number of dots. The maximum adverse linear contribution is R Σ‖(yᵢ−2bxᵢ)A + xᵢB‖ = 0.078817 by Cauchy–Schwarz.
- Centering cannot increase a vector’s length. For X = √n R‖A‖ and Y = √n R‖B‖ the adverse quadratic contribution is bounded by X(Y+bX) = 0.0057735. The remainder exceeds 0.00616. Divide it by the upper bound (‖x‖+X)² on the new denominator and add b.
- The geometry matters. Allowing that radius separately along each calibrated axis permits larger diagonal moves. A box of that size admits 5.518. The disk calculation cannot rule out different calibration, drafting error or a separate historical calculation. None of these ranges is a confidence interval.

## What happened after age 74?

In the national tables, nine rates rose and eight fell from 80–84 to 85+. Yet **15 of 17** open groups fell below the prediction at age 85 from the visible-age power fit. The two exceptions are the colon panels, with the male ratio very close to one. For women with pancreatic cancer I used the nine visible groups. For female lung the right edge of the scan clips part of code 163, so I recovered 162+163 from the 160–165 subtotal less 160, 161, 164 and 165. [register.py](register.py) gives the arithmetic. The estimates are descriptive. The open interval has no observed midpoint.

The [WHO Mortality Database](https://www.who.int/data/data-collection-tools/who-mortality-database/) provides a second route to the same registrations. For 4310, 1950–1951, list 07A, ten panels match the original codes. All 260 corresponding death counts at ages 25 and up agree with my national table transcriptions. The 1951 population estimates differ. This matters for small changes. The male rectum rate rises 0.8% in the printed tables and falls 1.1% with WHO denominators. WHO code A047 includes small intestine and A053 covers more uterine sites. Pancreas, bladder and ovary lack separate codes here. Neither sex clears the paper’s annual threshold for A058 leukaemia in both years.

In the ten WHO matches, five rates rose and five fell. All ten fell below the free-power projection at 85, nine using Poisson fits with a population offset, and nine starting at 35 or 45. An age profile mixes cohorts. Even in the original window the last two male lung dots imply a decline of about 14% against a predicted 54% rise for the guide. The authors discuss changing smoking histories and caution against extrapolation.

### Two age bands left out of fitting

Fit positive WHO age-group rates over 25–74 in natural log units. Only the first prostate bin has zero deaths. Predict 75–79 and 80–84, giving 20 errors. Score by root mean squared log error and the median of exp(absolute log error). The last column restricts the evaluation to the five matches in Table I. Lower scores are better.

|Model|Parameters|Log RMSE|Median factor|Table I log RMSE|
|---|---:|---:|---:|---:|
|Sixth power|1|1.254|2.79|0.387|
|Free power|2|0.708|1.53|0.296|
|Exponential|2|1.230|2.46|0.912|
|Palmer IM-I|1|1.502|3.60|1.524|
|Palmer IM-II|2|0.690|1.61|0.299|
|Armitage and Doll 1957 Eq. 5|3|0.372|1.36|0.301|
|Weibull with gamma frailty|3|0.330|1.22|0.175|

The [1957 model](https://pmc.ncbi.nlm.nih.gov/articles/PMC2073730/) takes the form A(1−exp(−B(exp(kt)−1))). With a gamma multiplier of mean one and variance v on individual hazard Ctᵇ, the marginal hazard is Ctᵇ/(1+(t/L)ᵇ⁺¹) with Lᵇ⁺¹=(b+1)/(vC). This illustrates population heterogeneity. The immune curves use Palmer Table 1 with annual parameter 0.044. [history.py](history.py) gives all bounds, starts and scoring. These are exploratory choices made with the examples in view. Different flexibility, few bands, competing risks and cohort effects limit biological interpretation. The 1957 improvement over a power law disappears in the five Table I panels.

WHO supplied the original WHO Mortality Database information only. All analyses, interpretations and conclusions are the reviewer’s own. WHO specifies noncommercial use. Obtain the underlying files directly from WHO.

## Which claims traveled?

- The [2004 BJC reprint, p. 1986](https://pmc-oa-opendata.s3.amazonaws.com/PMC2410148.1/PMC2410148.1.pdf#page=4) retains 5.62. [Rick Durrett’s Wald Lecture 2, slide 9](https://sites.math.duke.edu/~rtd/Talks/Wald2b.pdf#page=9) places it beside the graph. The indexed publisher passage for [Korchevskiy and Korchevskiy (2022)](https://www.sciencedirect.com/science/article/abs/pii/S2468111322000056) also lists it. I verified the passage and bibliographic link only. These appearances span 68 years. Their order does not establish a copying chain, a fresh regression or numerical dependence.
- On pp. 2 and 9 the authors leave the nature of the changes open and explain why seven stages cannot be proved. [Weiss (2004)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2409792/) reports Doll’s explanation involving inflammatory promotion. The [2015 PNAS abstract](https://pubmed.ncbi.nlm.nih.gov/25535351/) groups Nordling and Armitage and Doll under a mutation-specific interpretation. I found no evidence that 5.62 entered the [three-driver estimate](https://auditacademia.org/r/tomasetti-2015-b/).
- Under the appendix’s rare-event approximation, k−1 ordered transition times have volume tᵏ⁻¹/(k−1)!. Giving the last transition a rate proportional to tᑫ gives exponent k−1+q. The pairs (7,0), (4,3) and (2,5) all give six. A Weibull hazard with shape seven also gives Ct⁶ for scale (7/C)^(1/7). These are mathematical examples. The clinical illustration on p. 8 gives case-control ratios 0, 0.67, 0.96 and 1. The appendix gives 1−(1−T/53)⁶ at the four assumed times, reproducing 0.30, 0.77, 0.98 and 1. The control selection and assumed timing matter.
- [Inflammatory bowel disease](https://pubmed.ncbi.nlm.nih.gov/38916226/) is associated with higher colorectal cancer incidence in a later cohort. A [bacterial exposure](https://pubmed.ncbi.nlm.nih.gov/32106218/) has been linked to a mutational signature also found in colorectal tumors. Microbial and mutational explanations can overlap. The historical mortality curves measure neither exposure nor specific molecular events.
- [Palmer et al. (2018)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5828591/) studied US incidence. In Dataset S1, Cancers rows 2–102, 57 immune model II fits (column H) and 48 power fits (M) exceed R² = 0.95. **45 clear both**. The categories overlap. Colon and rectum combined give 0.99323 and 0.99693. The power exponent 4.587 suggests 5.587 steps under the elementary interpretation. The separate combined fit gives 1.2 for the power component, interpreted as 2.2 drivers. Both simple increasing models miss a late dip, as the authors explain. Their reference 15 reports three drivers. Its point ratios yield effective powers 2.305 and 2.375. The growth model maps three drivers to 2.5. Numerical proximity cannot establish where Palmer’s 2.3 came from.

## Repeat the checks

From this folder, run `python -I reproduce.py` and `python -I register.py` with Python 3.10 or later. Both work offline with the standard library. The extra checks use PyMuPDF 1.25.1, OpenCV 4.12.0, NumPy 1.26.4, SciPy 1.15.3 and openpyxl 3.1.5 in the tested environment.

- `python -I read_scan.py article.pdf` emits the marks from the original PMC scan. Very small differences in distance estimates can depend on the platform.
- `python -I history.py mortality.zip population.zip dataset.xlsx` uses WHO ICD-7 and population archives plus [Palmer Dataset S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5828591.1/pnas.1714478115.sd01.xlsx). Use fields 11–23. Annex 1 shows formats 01 and 02 agree at the adult ages here. The Poisson fit retains zero counts.
- Append `--json` to the three numerical scripts to compare results with the audit data in review.json. The raw archives, workbook and PDFs remain with their providers.
