# The caption that cannot draw its own curve

Audit Academia · Cases 47–51 · [Knudson, PNAS 68, 820–823 (1971)](https://doi.org/10.1073/pnas.68.4.820) · [Four-page scan](https://courses.washington.edu/gs466/readings/knudson.pdf)

**At 50 months the caption predicts 79.43%, the dashed curve reads about 9.6% and the count is 8%.** A one-digit change in the exponent of ten nearly recovers the drawing. A 2007 textbook repeats the small coefficient alongside a redraw. Neither the intended value nor the origin of the discrepancy is confirmed.

The clinical observation survives. Children with both eyes affected were diagnosed earlier on average. Whether an age curve counts mutations is a separate question. We can give two different processes exactly the same timing distribution over the full observed window.

## 47 · One age, three answers

Turn to page 823. The vertical axis measures the fraction S(t) of eventual cases diagnosed **strictly after** month t. Everyone in this series received a diagnosis. The graph supplies neither mortality nor a population risk of cancer.

|Unilateral series at month 50|Fraction remaining|
|---|---:|
|Printed log₁₀ S = −4 × 10⁻⁵ t²|79.43%|
|Read the same coefficient with ln|90.48%|
|1971 Figure 1, dashed ink|9.61%|
|2007 Figure 8.1, vector drawing|9.55%|
|Table 1b, cases 37 and 40 aged 73 and 52|2/25 = 8%|
|Candidate log₁₀ S = −4 × 10⁻⁴ t²|10%|
|New likelihood fit to the 25 ages|13.26%|

**Calculator check.** Squaring 50 gives 2,500. Multiplying by 0.00004 gives 0.1, hence 10⁻⁰·¹ = 0.794328. Changing 0.00004 to 0.0004 gives 10⁻¹ = 0.1. The printed model's median is 86.75 months, past even the last observation at 73.

**Which log?** The body uses ln with a general rate constant. The numerical solid line in the caption gives log S = −t/30. At month 30 the base-10 reading gives 10% and the natural-log reading 36.79%. We measured 10.03% in each drawing. Neither choice reconciles the dashed caption.

**How close?** The original page is a skewed scan. We calibrated from the upper left, upper right and lower left corners on a 0–60 month, 0–2 negative-log₁₀ scale. The 17 isolated dash components selected between 40.29 and 59.07 months have median implied coefficient 0.0004068. Dropping the two endpoints leaves 15 with median 0.0004076. A dash joined to a marker is excluded by the component rule. Interpolate between adjacent centers on log paper. Shifting all centers by ±5 pixels along both axes gives 9.32–9.90% at 50, a sensitivity check rather than a confidence interval. In the book we used the 60-month tick and evaluated the cubic Bézier path at month 50 by bisection. The drawings support about 9.6%. Extra digits document the extraction only.

**Why is the refit different?** With S = exp(−at²) the density is 2at exp(−at²). Maximizing the likelihood gives a = n/Σt² = 25/30,938 = 0.000808068, or 0.000350939 in base 10. This estimates a coefficient from the ages. Recovering what someone drew answers another question. A factor of ten in a coefficient says nothing about a tenfold change in cancer risk.

## 48 · Where is the 47-month circle?

Table 1b gives 22 distinct unilateral ages. Combine ties, then exclude the last zero because a log axis cannot display it. Each drawing has 20 circles for 21 possible positive steps. All 17 positive bilateral steps have squares. Matching symbols in order to distinct ages by least squared horizontal distance leaves month 47 unmatched in both figures. The largest horizontal discrepancy is 0.57 month for a square in the book.

|Month|Table 1b after this month|1971 circles|2007 circles|
|---|---:|---:|---:|
|46|5/25 = 20%|19.8%|19.7%|
|47|4/25 = 16%|No separate circle|No separate circle|
|48|3/25 = 12%|11.9%|12.0%|
|50|2/25 = 8%|7.9%|7.9%|
|52|1/25 = 4%|4.0%|4.0%|

Row 28 gives 47 months. The 48-month point agrees with keeping that patient. The caption never promises to mark every step. There is no evidence here of a deleted patient.

### Rebuilding the hospital series

Knudson reviewed all retinoblastoma admissions at M. D. Anderson Hospital in 1944–1969. See [case rows](cases.csv) and [all 74 monthly counts and predictions](Knudson_Survival.csv). B means bilateral and U unilateral. Blank eye counts mean unavailable.

|Quantity|B|U|
|---|---:|---:|
|Cases|23|25|
|Total months|333|796|
|Mean months|14.48|31.84|
|Mean printed on p. 823|15|32|
|Median months|11|31|
|After 24 months|3/23|17/25|
|After 30 months|2/23|13/25|
|After 50 months|1/23|2/25|

The bilateral mean 14.478 falls just below 14.5. Treat 15 as a rough summary. Original dates could settle the difference. Across all 30,957,699,535,776 allocations of 23 rows, 5,730,830,421 give an absolute mean difference at least as large as 17.36 months. The two-sided permutation p is 0.0001851. The recursion counts subsets by size and sum, retaining multiplicity at ties. It assumes exchangeability under the null. Referral, screening and observation history could all affect diagnosis age.

## 49 · Can diagnosis age count mutations?

These are new exploratory likelihood fits starting at birth, conditional on inclusion, treating each patient's age once. Figure 1 gives no optimization rule. Within a group, smaller AICc favors a model after allowing for parameter count. We use −2 log L + 2k + 2k(k+1)/(n−k−1) throughout. Fixed shapes estimate one scale. Free shapes and lognormal estimate two parameters. [Full results](fits.csv) give the scales and likelihoods.

|Model|B AICc|U AICc|B KS p|U KS p|
|---|---:|---:|---:|---:|
|Exponential|171.13|225.21|0.468|0.00128|
|Weibull shape 2|187.53|207.12|0.00085|0.610|
|Erlang 2|171.59|212.49|0.316|0.090|
|Erlang 3|179.87|208.26|—|—|
|Erlang 4|191.17|207.32|0.00256|0.604|
|Free Weibull|172.75|208.93|—|—|
|Free gamma|172.06|209.69|—|—|
|Lognormal|169.61|212.37|—|—|

W, G and L in the file mean Weibull, gamma and lognormal. For each tested group and shape, 100,000 continuous samples were drawn with the scale refitted every time. We used a two-sided Kolmogorov–Smirnov statistic and added one to numerator and denominator. Dashes indicate untested fits. Integer months, multiple comparisons and small samples limit the interpretation. Large p-values cannot identify a mechanism.

The unilateral quadratic beats Erlang 2 by 5.37 AICc units but leads Erlang 4 by just 0.20. Treat each month as the interval [t,t+1), using S(t)−S(t+1), and Erlang 4 leads by 0.065. Neither fit establishes four mutations. Free Weibull shapes and approximate 95% profile intervals are 1.15 (0.83–1.53) and 2.25 (1.62–2.98). The intervals describe shape alone.

### Why several processes fit

Two independent equal-rate exponential waits in a single lineage give (1+kt)exp(−kt). The same law describes one biological event followed by an equal-rate detection delay. In N independent such lineages the log survival of the first completion is N[ln(1+kt)−kt]. With k = √(2a/N) it tends to −at² at fixed t. This makes the quadratic possible as a limit without establishing that mechanism in these patients.

**Exact ambiguity on a finite window.** Fix S(t) = exp(−at²), H = 100 months and λ = 2aH. Let X be a single exponential event time of rate λ. Independently let delay D have survival (1−t/H)S(t) on [0,H] and zero afterwards. This decreases from one to zero. It is the survival of the minimum of a uniform wait on [0,H] and an independent time with survival S.

Write F = 1−S and f = 2atS. The delay CDF is F + f/λ on this interval. For T = X + D and 0 ≤ t ≤ H,

    P(T ≤ t) = exp(−λt) ∫₀ᵗ exp(λu) [λF(u) + f(u)] du
             = exp(−λt) [exp(λu) F(u)]₀ᵗ
             = F(t).

The density agrees throughout the interior, including all observations and their monthly intervals. With a = 25/30,938 the first wait averages 6.1876 months. Numerical convolution every half month for that a and 0.0004 ln(10) gave maximum absolute error below 10⁻¹⁵ in this run. The constructed delay borrows the target shape and differs in the tail beyond H. It supplies a counterexample to identification from timing alone. It does not account for transmission, both eyes, multiplicity or molecular findings. Independent growth and screening measurements could constrain D. Later models considered [retinal growth](https://pubmed.ncbi.nlm.nih.gov/1061095/), [cell divisions](https://pmc.ncbi.nlm.nih.gov/articles/PMC392572/) and [tumor growth and lag](https://pmc.ncbi.nlm.nih.gov/articles/PMC12202645/).

## 50 · One tumor, one affected eye and the denominator

Independent equal placement of a Poisson(m) number of tumors gives independent Poisson(m/2) counts in the two eyes. Put z = exp(−m/2).

|Among all carriers|Probability|m = 3|
|---|---|---:|
|Unaffected|z²|4.98%|
|Exactly one tumor|m z²|14.94%|
|One eye affected, any count|2z(1−z)|34.67%|
|Multiple tumors in one eye only|2z(1−z)−m z²|19.73%|
|Both eyes affected|(1−z)²|60.35%|

Rows one, three and five partition carriers and closely reproduce Table 3. Among **affected carriers**, 36.49% are unilateral. The reverse probability needs another denominator. Pages 820 and 823 distinguish 10–15% of all cases both hereditary and unilateral from 15–20% of unilateral cases thought hereditary. A [Dutch study](https://pubmed.ncbi.nlm.nih.gov/24688104/) detected germline RB1 variants in 10% of nonfamilial unilateral cases under different testing and selection conditions.

Fix a fraction p of unilateral diagnoses to follow the bilateral exponential age law with mean 14.48 months. Fit a free Weibull density to the remaining component by maximizing the log likelihood of the mixture over all 25 observations.

|Assumed p|Remaining shape|Scale in months|Log likelihood|
|---|---:|---:|---:|
|0%|2.25|35.96|−102.19|
|10%|2.42|37.21|−102.71|
|15%|2.51|37.79|−103.02|
|20%|2.59|38.32|−103.38|
|25%|2.67|38.79|−103.78|

This is a sensitivity analysis. The bilateral law is a proxy and could be wrong for hereditary unilateral disease. No genotype is assigned here.

**Three tumors per carrier?** Counts of one to five occur in 7, 3, 2, 1 and 1 of the 14 countable eyes. A Poisson(m/2) conditioned on a positive count gives m = 3.19 (approximate 95% profile interval 1.87–4.93). Adding Stallard's 52 eyes as summarized in Table 4 gives 2.56 (1.96–3.26). Three is compatible with both. We assumed a representative affected eye and, for pooling, comparable ascertainment and a common mean. Large tumors limited enumeration. We could not check Stallard's individual records.

**Which time unit?** On pp. 821–822 the somatic first-event relation gives μs = 0.60 × 0.00005 / 6 = 0.000005 over the stated first-year window. With selection 0.5 the germline expression yields 0.00000526 per generation. Dividing the latter by 25–30 years gives about 2 × 10⁻⁷ per year. Applying that conversion to a one-year probability would need another assumption. Separately, 3 / 4,000,000 / 4 gives 1.875 × 10⁻⁷ for the second event under the paper's cell, allele and time assumptions. Clarifying time at risk would help assess the claim of equal annual rates.

## 51 · Independent tests of mechanism

- [Cavenee et al. (1983)](https://pubmed.ncbi.nlm.nih.gov/6633649/) compared constitutional and tumor genotypes. Chromosome 13 changes could produce homozygosity for a mutant allele, supporting a recessive cellular mechanism independently of Figure 1.
- [Rushlow et al. (2013)](https://pubmed.ncbi.nlm.nih.gov/23498719/) reported 29 of 1,068 unilateral tumors without detected RB1 mutations. Of those, 15 showed high-level MYCN amplification, or 1.40% of the initial series. They found functional RB1 protein. The expanded clinical comparison used 17 children with this profile versus 79 with biallelic RB1 mutations, with median ages 4.5 and 24 months. The 17 belongs to a different analysis.
- [Whole-genome sequencing (2014)](https://pubmed.ncbi.nlm.nih.gov/24509483/) of ten tumors lacking RB1 point mutations or small insertions/deletions identified three with chromothripsis at RB1 and one with amplified MYCN and apparently unaltered RB1. A negative targeted screen can miss structural changes. The rare pattern qualifies blanket claims of RB1 loss without proving that one alteration suffices.
- [A review of HPV detection](https://pmc.ncbi.nlm.nih.gov/articles/PMC8529131/) found inconsistent results, ranging from 0% to 69%. [Histology](https://pubmed.ncbi.nlm.nih.gov/9090022/) showed leukocytes near vessels in established tumors. Inflammation could follow tumor development. Establishing an initiating role would require temporally informative exposure evidence and appropriate controls. The 1971 table has neither. These findings leave the independent molecular evidence for a common RB1 pathway intact.

## Trace reuse

1. **Coefficient and graphic.** [Frank, Dynamics of Cancer (2007), printed pp. 144–145](https://stevefrank.org/cancer/cancerbook.pdf#page=159) repeats 4 × 10⁻⁵ while describing a reasonable fit and explicitly credits Knudson for the redraw. He also discusses developmental limitations. [NCBI Bookshelf](https://www.ncbi.nlm.nih.gov/books/NBK6802/) hosts the same chapter. Count this once.
2. **Graphic only.** The 47-month gap is also visible in Durrett's [Cancer Causes Stable Laws, slide 5](https://sites.math.duke.edu/~rtd/Talks/MBIopening.pdf#page=5) and [Spatial Moran model, slide 4](https://sites.math.duke.edu/~rtd/Talks/SpMoran_ASU.pdf#page=4), and [Chernoff (2021), Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8694077/). These are visual checks. They establish circulation of the drawing only.
3. **A different number, 54 years later.** [Toki et al. (2025), Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12202645/#Tab1) compares 48% bilateral and 52% unilateral from Knudson with model predictions including 40% bilateral. The paper explains the combined unilateral entry. The 48% is arithmetically correct for 23/48. Knudson attributes its excess over the cited 25–30% population estimate to referral. Those benchmarks answer different questions. We did not establish the basis of the ±30 and ±32 figures or find evidence of reliance on the dashed coefficient.

**What would settle this?** Check the original plotting values or production records for the exponent and log base on p. 823 and the point at (47, 0.16). Check the 2007 equation against its redraw. No author-confirmed correction was located in the records checked. We found no basis to claim downstream clinical consequences. No author or journal was contacted.

## Reproduce offline

Use Python 3.10+ from this directory. The standard-library command is **python -I audit.py**. It rebuilds the two case and survival files and [marker coordinates](markers.csv) from the manual transcription and [extracted marks](marks.json), including the exact permutation calculation. It also prints Table 3 comparisons. See [captured output](run.txt). Input text hashes use LF line endings.

For statistical extensions run **python -I fit.py** with NumPy 1.26.4 and SciPy 1.15.3. Fixed seed 5279523. For optional independent re-extraction use PyMuPDF 1.25.1, OpenCV 4.12.0 and NumPy, then run **python -I measure.py knudson.pdf cancerbook.pdf**. Capture stdout as UTF-8 or ASCII JSON. The source URLs and binary SHA-256 values are in [the manifest](review.json). The extractor expects those exact page images and vector paths. The supplied and Washington scans are byte-identical. Neither source PDF is distributed here.
