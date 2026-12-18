# One column, 101 discrepancies

[Palmer et al., PNAS 115, 1883–1888 (2018)](https://doi.org/10.1073/pnas.1714478115) asked whether declining immune function could explain how cancer incidence rises with age. Their simplest model, IM-I, doubles roughly every 16 years. They fitted its scale separately to each series. A second model, IM-II, also lets the shape change.

**How often does that simple exponential fit exceptionally well?** In [Dataset S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5828591.1/pnas.1714478115.sd01.xlsx), 45 of the 101 cancer rows have IM-I R² above 0.95. Scoring the same fits against the variation in log incidence leaves **four**. They are soft tissue including heart, brain and other nervous system, brain, and lymphoma. The two brain categories overlap.

The headline comparison survives. It uses different columns. These are counts of labels, some nested within others.

|Fit|R² above 0.95|Median R²|
|---|---:|---:|
|IM-I as deposited, D|45|0.93644|
|IM-I reconstructed|4|0.68815|
|IM-II, H|57|0.95596|
|Power law, M|48|0.94720|

The two more flexible models both exceed 0.95 in 45 rows, a separate count that happens to equal the first number in the table. Twelve clear the threshold for IM-II alone, three for the power law alone, and 41 for neither. IM-II wins 52 of 101 direct comparisons.

## Which quantity is varying?

Take the colon and rectum series in row 17. Compare two denominators for the same residual sum of squares, 106.35638. Here y is log incidence, m is its mean, and x is log age in years. All logs are natural.

|Denominator|Sum of squares|1 minus residual divided by total|
|---|---:|---:|
|Σ(y − m)²|295.88929|+0.64055|
|Σ(x − m)²|42.48703|−1.50327|

The second row matches D17. **Substituting log age for log incidence in the first term reproduces all 101 deposited scores** to within 0.000000006. No row agrees with the conventional calculation to within 0.001. A negative R² alone would establish little. The across-row numerical agreement is the evidence.

Changing the reporting unit from cases per 100,000 person-years to cases per million adds log(10) to every log rate and its fitted value. The residuals and centered outcomes stay the same. The age-based denominator changes, moving D17 to +0.46927 and the count from 45 to 26. Conventional scoring still gives four.

The [archived R function, line 149](https://github.com/Albluca/ImmuneModelSEER/blob/5666266b429e6a0e664220b01734126135010ad5/SuppT1.R#L149) uses the conventional denominator. D contains saved numbers. I cannot identify the version, calculation or export step that produced them. An archived run with the exact input and intermediate table would settle that question. This finding concerns the **Cancers** sheet. The nine infection rows have internally consistent implied sample sizes.

## Two ways to check

1. **From the workbook.** For Gaussian least squares with N observations, k regression parameters and an estimated residual variance, AIC = N[1 + log(2π) + log(RSS/N)] + 2(k+1). The common log outcome and equal parameter counts for IM-II and the power law give N = (G−L) / log[(1−H)/(1−M)]. All 101 results lie within 0.000001 of integers. Recover IM-I residual sums from C with k = 1. Independently recover total variation from G and H or L and M with k = 2. These routes agree. Column D never enters the reconstruction of the usual score.
2. **From the plots.** [Figure S11](https://pmc-oa-opendata.s3.amazonaws.com/PMC5828591.1/pnas.1714478115.sfig11.pdf) supplies 101 vector plots. I read the blue dot centers, checked their ages against the ticks, treated baseline dots as excluded and rounded the recovered positive rates to tenths. For the three single-tick panels I used the drawn IM-I slope to calibrate the vertical scale. Thus these three checks share information with a model line. Across all panels the largest absolute error against the reconstructed IM-I scores is under 0.000015. Errors against H and M are under 0.000019. This check uses the published graphs, not individual SEER data.

For the alternative denominator, recover m as K + J × mean(log age) using the power-law normal equation. Column B offers a second check via log(B) + 0.044 × mean(age). The age list comes from the plotted marks. For all 44 rows with N = 68 it is simply 16 through 83 inclusive. See [results.csv](results.csv) for every denominator and [ages.csv](ages.csv) for omissions.

## What did the fit select?

[SuppT1.R](https://github.com/Albluca/ImmuneModelSEER/blob/5666266b429e6a0e664220b01734126135010ad5/SuppT1.R#L525-L545) selects the White race category and starts at 16. [CombinedModel.R](https://github.com/Albluca/ImmuneModelSEER/blob/5666266b429e6a0e664220b01734126135010ad5/CombinedModel.R#L550-L573) starts at 18. The Fig. 3 caption says above 18. The supplement gives 66 points for common cancers. Repeating the fits on the graphs gives the following counts above 0.95.

|Ages|IM-I|IM-II|Power law|Both IM-II and power law|
|---|---:|---:|---:|---:|
|16–83|4|57|48|45|
|18–83|3|57|50|47|
|19–83|4|58|50|48|

**The colorectal result depends on the parameter range.** In Eq. 5 fit log incidence to a constant plus γ log(age) minus log of the absolute value of exp(B exp(−α age)) − 1. For negative B the numerator has the same negative sign as the denominator. For each B, fitting the intercept and γ is an ordinary regression. The authors interpret γ + 1 as a driver count.

At ages 18–83 and α = 0.044, the positive solution near B = 8.49 gives 2.207 and R² = 0.996846. This recovers the reported 2.2. At B = −1000, within the range illustrated in [Fig. S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC5828591.1/pnas.1714478115.sfig08.pdf), the curve is practically a power law. It gives 5.619 and a slightly higher R² of 0.997121. This single feasible counterexample challenges the unrestricted best-fit language. It does not make 5.619 a biological count. At α = 0.033, an alternative the supplement discusses, the comparison reverses. The authors explicitly acknowledge many good fits.

**What about the cited 2.3?** [Reference 15](https://doi.org/10.1073/pnas.1421839112) selects three drivers. Its point estimates give log(114.2)/log(7.81) = 2.305 for colorectal cancer and log(16.2)/log(3.23) = 2.375 for lung. Those are effective powers. The paper’s growth adjustment maps three drivers to 1 + 1 + 1/2 = 2.5. The provenance of Palmer’s 2.3 remains open. See the [earlier audit](https://auditacademia.org/r/tomasetti-2015-b/).

[Dataset S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC5828591.1/pnas.1714478115.sd02.xlsx) asks a different question across tissues. On the 22 rows with positive lifetime divisions d, fitting lifetime risk as c × stem cell number × dⁿ gives n = 0.913 on the original scale and 0.128 on logs. The S6 caption reports both scales. Omitting colorectal alone raises the first estimate to 1.225. Such sensitivity limits the interpretation of 0.91 as evidence for exactly one event.

## Smaller checks

- The five-year survival correlation with pivot age reproduces at −0.580. The correlation with B is −0.302 for all 101 rows. The [B > −400 filter](https://github.com/Albluca/ImmuneModelSEER/blob/5666266b429e6a0e664220b01734126135010ad5/SuppT1.R#L787-L791) removes only Testis and recovers −0.685. The S7 caption does not mention this restriction.
- I count 72 of 87 male exponents higher than female, versus 70 in the text. The 84 defined pivot ages have median 56.56 years. The supplement gives 49.9. Its median power of 3.51 compares with 3.567 in the workbook. The reason for these differences is unresolved.
- In [SI Theory, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5828591.1/pnas.201714478SI.pdf), the displayed pivot expression gives 54.37 years at α = 0.044, versus the printed 53.2. Normalize both curves to one at the pivot and write u = α(t−τ). Expanding (e−1)/[exp(exp(−u))−1] and [1+(e−2)u/(e−1)]^(e/(e−2)) gives matching linear and quadratic terms. Their cubic coefficients differ by e(3−e)/[6(e−1)²] ≈ 0.04323. The curves can still look very similar.

## What traveled?

[Mortazavi](https://pmc.ncbi.nlm.nih.gov/articles/PMC5949006/) questioned late-age behavior. The original paper and the [reply](https://pmc.ncbi.nlm.nih.gov/articles/PMC5949008/) acknowledge that rising curves cannot capture a late decline. [Katzir et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7963340/) compare a senescence model with IM-II. [Borgqvist et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9399699/), including Palmer, reconsider three cancer series using symmetries. They favor the power law for colon, an immune model for myeloma and neither uniquely for chronic myeloid leukemia. I found no evidence these conclusions used the disputed column D scores.

An aggregate age curve cannot tell us which process supplied each part of its slope. [Inflammatory bowel disease](https://pubmed.ncbi.nlm.nih.gov/38916226/) is associated with higher colorectal cancer incidence. [Bacterial exposure](https://pubmed.ncbi.nlm.nih.gov/32106218/) can leave a characteristic mutational pattern. Microbes, inflammation and mutations can interact. A useful test would measure exposures, tissue inflammation, immune function and molecular changes before diagnosis, then compare their additional predictive value at the same ages in another population.

## Reproduce

Download the linked S1 and S2 workbooks and Fig. S11 into this directory using their published filenames. All calculations run offline. The scripts report input hashes to standard error. The workbooks, graphs and third-party code stay with their providers.

- Run `python -I -X utf8 audit.py pnas.1714478115.sd01.xlsx pnas.1714478115.sd02.xlsx` with Python 3.10 or later and the standard library. Add `--csv` for the row results.
- Run `python -I -X utf8 figure.py pnas.1714478115.sfig11.pdf` for the separate graph check. Add `--ages` to regenerate the age masks. I used PyMuPDF 1.25.1, NumPy 1.26.4 and SciPy 1.15.3.
- Compare with [run.txt](run.txt). Minor differences from extracting and optimizing rounded coordinates are expected. The raw SEER export and final workbook production history were unavailable.
