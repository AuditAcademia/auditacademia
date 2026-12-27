# The 1987 HER2 study counted 189 tumours. Survival came from 86 patients.

Human breast cancer: correlation of relapse and survival with amplification of the HER-2/neu oncogene
[PMID 3798106](https://pubmed.ncbi.nlm.nih.gov/3798106/)

## Which number belongs to which group?

The total of **189** answers how often amplification occurred in these specimens. Survival data came from 86 patients with positive axillary nodes. The most separated plots compare 11 with 52, leaving out 23. The report explicitly describes these choices. They change which question a reader can answer.

| Printed comparison | Cases | Recurrence P | Overall survival P |
|---|---:|---:|---:|
| Degree of amplification, univariate, Table 4 | 86 | <.0001 | .0011 |
| Adjusted model, Table 4 | 86 in the study group | .001 | .02 |
| More than five copies versus a single copy, p. 180 | 63 | .015 | .06 |

The authors identify the cohort, but give no model-specific row file. The last row is a separate contrast with a different denominator. The paper does not give a separate P value unambiguously assigned to the binary contrast in A and B.

## Where the increase is concentrated

I transcribed the three tables independently, including unknown rows. All 60 cells of the combined table reconcile. In the first survey the row for one to three nodes contains 20 single-copy and two amplified samples. That makes 2/22. The denominator of 20 used in the text is the single-copy count.

| Node-positive cases | Initial survey | Followed series | Difference in percentage points |
|---|---:|---:|---:|
| All amplified | 10/47 | 34/86 | +18.26 |
| Lowest amplification bin | 2/47 | 23/86 | +22.49 |
| Upper two bins | 8/47 | 11/86 | −4.23 |

The direction of the first row is driven by the second. Patient selection, tumour content, assay differences and real case variation are unresolved. The upper-bin difference has two-sided Fisher P = .606. I would not infer an actual decline. Equal weighting of the two positive-node strata leaves a marked difference in the total.

I checked all 15 Pearson tests using the grouping in the footnotes and excluding rows marked unknown. Fourteen agree at the displayed precision. Table 1 tumour size yields .825008 versus .82. Table 2 ER gives .05247, which prints as .05. The original omnibus node association in Table 3 is reproducible. Comparing the two upper bins with everything else instead gives P = .480. That is a different exploratory question. These partitions overlap, so I have not treated them as independent discoveries.

## What scale did the models use?

For a two-sided normal Wald check I divided each coefficient by its standard error. The adjusted marker results reproduce to the printed digits. A binary interpretation of the slopes fails a separate scale check.

For a conventional unweighted Cox model each event contributes a risk-set variance to the diagonal information for the marker. If values span R, every such variance is at most R²/4. This follows by bounding the squared distance from the midpoint of the range. Adjustment for nuisance variables cannot increase the effective information. With d events, SE ≥ 2/(R√d). Rearranging with the largest SE allowed by rounding gives R ≥ 9.5596 for death and R ≥ 7.9450 for relapse, approximately.

The check assumes usual model-based errors, ordinary risk sets and conventional no-tie, Breslow or Efron calculations. It does not apply unchanged to arbitrary weights or alternative variance estimators. It rules out interpreting the reported coefficients as simple indicators or consecutive 0–3 scores on this scale. Wider numerical scores or direct copy estimates could work. Only the original coding sheet and fits would resolve that. No survival model was refitted here.

## Why I would check the original drawing

The script reads the scan on page 179. I chose a relatively flat region near 21 months for all four panels, then checked two further plateaus in B and D. These are post hoc checks of the drawing. No censoring times are invented. With the same 52-person comparison group the upper D curve lies closest to the upper B curve at each of the three times. If the lower B line represents the 34 throughout, its two drops should together cover at least 2/34 of the vertical scale. For ordinary Kaplan–Meier estimation with a common starting cohort, the probability decrement per event begins at 1/N and can only increase as censoring removes people from the risk set.

On the native raster these drops span 6.5–7 pixels. The 34-person minimum is 9.85 pixels. Allowing two pixels of displacement at each endpoint can cover the gap. The test is conditional on curve identity, axis calibration and drawing precision. A redrawn line or an ambiguous crossing could matter. This does not establish a wrong event count, changed P value or reversed effect.

## Parallel and later accounts

US 4,968,603 reproduces all five adjusted coefficient pairs. Its Table I uses a 2.5 cm size boundary with the same counts as the paper’s 2 cm split. Table III's unknown-node cells add to 21 against 22. The paper's row adds to 22. Column 8 also gives 198 in a rearrangement sentence, alongside a denominator of 189 elsewhere. I checked the patent scan, whose last-page certificate concerns inventorship. The application predates publication. This is a parallel record of the study.

The 1989 study, p. 709, prints 101 of 345 as 27%. The ratio gives 29.28%. For overall survival the printed HER2 pair yields a two-sided normal Wald P = .00270 versus .045, and the node pair gives .00839 versus below .0001. Rounding cannot explain either. The Table 1 legend does not uniquely specify which significance test produced each entry. Other tests or different fits could give different P values. All four values are below .05. Uncertainty about the ranking remains.

The 1989 account, Romond, HERA, BCIRG and EMILIA cite the 1987 report. None of the four treatment reports uses the 86 cases as its randomized outcome comparison. For the earlier between-study comparison I used the linked abstracts only where noted. Citing a paper says nothing by itself about whether its data entered a later calculation.

## Independent check

Run `Rscript --vanilla crosscheck.R` with base R. I separately entered the three-column tables and used R's conditional exact test for sparse node comparisons. Compare [its output](crosscheck-results.txt). The last three pairs of confidence limits are conditional odds-ratio intervals for initial versus followed series. The Python script uses only the two specified Science scans as file inputs. Other sources document the interpretation or the manual transcriptions.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [slamon87/article.pdf](https://ptabdata.blob.core.windows.net/files/2017/IPR2017-01373/v47_Exhibit%201045.pdf)
- [slamon87/patent.pdf](https://patentimages.storage.googleapis.com/df/9a/ee/02e617c0839d1b/US4968603.pdf)
- [slamon87/abstract-17842433.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17842433&retmode=xml)
- [slamon87/study-60.pdf](https://ptabdata.blob.core.windows.net/files/2017/IPR2017-01121/v54_Ex._2011__Slamon_1989.PDF)
- [slamon87/abstract-2566377.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2566377&retmode=xml)
- [slamon87/abstract-1973070.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=1973070&retmode=xml)
- [slamon87/abstract-1988136.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=1988136&retmode=xml)
- [slamon87/abstract-3226722.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=3226722&retmode=xml)
- [slamon87/abstract-11248153.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=11248153&retmode=xml)
- [slamon87/study-19.pdf](https://artefacts-discovery.researcher.life/full_text/DA-2/c9/c9759c41b11730f4b305e1093dd43847/full_text/57db887ff8dd8ee0cfbf1fedf7db824c.pdf)
- [slamon87/study-20.pdf](https://eclass.uoa.gr/modules/document/file.php/MATH301/OtherMaterial/HERA.pdf)
- [slamon87/study-52.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3268553.1/PMC3268553.1.xml)
- [slamon87/study-56.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5125250.1/PMC5125250.1.xml)
- [slamon87/abstract-27566580.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=27566580&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3.

```sh
python -I audit.py slamon87
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
