# Scott et al. — screen, tissue and discrimination checks

These checks use the [original article and supplementary materials](https://doi.org/10.1016/j.ccr.2011.05.025). The appended [erratum](https://doi.org/10.1016/j.ccr.2011.08.005) concerns a funding acknowledgement. The scripts produce derived summaries without copying the papers or spreadsheets. They do not estimate patient-level effects from unreported data.

## Reproduction

Run the following in a fresh environment with Python 3.10 or later. Supply the article PDF with the full journal pagination, the supplemental PDF and the three original Excel files in order. The example uses generic local names. All calculations after file decoding use the Python standard library.

```sh
python -m pip install xlrd==2.0.2 pypdf==6.5.0 Pillow==12.0.0
python audit_tables.py article.pdf mmc1.pdf mmc2.xls mmc3.xls mmc4.xls --out results
python audit_figure7.py article.pdf --out results
python test_figure7.py
```

The reference input hashes appear in `table_audit.json`. The PDF readers assume the original image dimensions, pages and layout. Recompressed or reflowed editions may need different coordinates. Coordinates start at zero at the upper left of each embedded image. Image readings are approximate. Extra decimal places preserve intermediate calculations.

The separate test enumerates 46,656 possible six-person histories at two tolerance levels. It checks the intermediate bounds and compares the upper limit with directly counted concordance whenever a comparable pair exists. This software check cannot verify the patient data or the assumptions about censoring.

## Which counts reproduce?

The article reports 16,434 eligible mouse probe sets, 1,597 after differential expression filtering and 360 human candidates after ortholog matching and integration with human expression or copy-number data (pp. 93–95, supplement pp. 8–9). Probe sets and genes are different units. Table S2 omits the per-gene evidence channel, original probe mapping, test statistic and effect sizes. Its membership alone cannot verify those upstream operations or establish a recurrent mutation.

| Source | Check |
|---|---|
| Table S2 A6:B70 and A78:B372 | 65 down/deleted and 295 up/amplified, no shared printed IDs |
| Table S3 A7:B205 and C7:C51 | 199 genes screened and 45 listed hits. The separate count of 230 clones has no row-level crosswalk here. |
| Table S4 A3:B140, gene header rows only | 18 unique IDs, all in the 45 and in Table 1 (p. 96) |
| Table 1 and Figure 2B | 11 WM115 values at or above 2.0, including ASF1B printed at 2.0. Strictly above 2 gives 10 on printed precision. Seven entries read “ns” and lack values. |
| Table 1 clinicopathology | Seven of 11 assessed, six marked positive, four lacking antibodies. Possible total positive counts span 6–10 of 11 if unmeasured outcomes vary freely. |

`table_checks.csv` gives one-based worksheet rows and derived classifications for each Table 1 marker. ACP5 traces to S2 row 80, S3 row 7 and S4 row 31. Of the 199 screened genes, 198 match the 295 by printed ID and 173 by exact symbol. Matching [retired MRGPRF 219928](https://www.ncbi.nlm.nih.gov/gene/219928/?report=expression) to [116535](https://portals.broadinstitute.org/gpp/public/gene/details?geneId=116535) reconciles S3 A141 with S2 A249. Twenty-six shared IDs have different labels. For example, S3 A64:B64 pairs [79971, now WLS](https://www.ncbi.nlm.nih.gov/gene/79971), with [MIER1, now 57708](https://www.ncbi.nlm.nih.gov/gene/57708). S2 A365:B365 has WLS. The row lies outside the 45 hits. These tables cannot identify the physical clone.

S3 B22/C22 use [KLHDC8A and its alias FLJ10748](https://v18.proteinatlas.org/ENSG00000162873-KLHDC8A/cell). B34/C34 differ as NDCC80/NDC80, with [ID 10403](https://www.ncbi.nlm.nih.gov/datasets/gene/10403/). S4 A3 has ASF1 where Table 1 has ASF1B, both ID 55723. Exact symbols alone recover 17 of 18 S4 rows from S3 hits.

## What do the figures add?

- **Figure S2A.** Nine random lists can only resolve an empirical rank probability down to 1/10, assuming a prespecified statistic and exchangeable draws. The plotted pathway scores are separate quantities. The four displayed categories were selected, and the two list sizes and categories differ. This panel provides no direct test of the change in enrichment.
- **Figure S2B.** In image Im7, columns 74–861 exclude the axis. Counting contiguous dark runs on rows 84, 90 and 100 at gray cutoffs 90, 130 and 170 gives 238 bar positions each time. Moving the two-SD arrow from column 527 by three pixels either way leaves 100–102 positions to its right. The figure includes controls. A single sorted plot cannot establish the overlap of two screens, their control variance or the identities of the 45 hits.
- **Figure 2C.** The original 897 by 1,111 image gives 29.1 pixels per fold between the 0 and 10 ticks. The script detects bar positions at row 1,010 and reads the first majority-blue row inside each bar. The control measures 0.98. SPAG5 starts at row 912, about 3.66 versus 3.2 printed. Each of the other 16 numeric differences is under 0.09. HOXA1 is censored as too numerous to count. The discrepancy leaves the twofold decision unchanged.
- **Transfer between cell systems.** Among the 18 already selected, compare HMEL468 values for each pair with one WM115 positive and one WM115 “ns”. The positive ranks higher in 30/70 numeric pairs or 37/77 if HOXA1 ranks highest. Substituting the plotted SPAG5 value gives 31/70 or 38/77. Ties count half. These dependent comparisons describe ordering within a selected set. They cannot measure sensitivity, specificity or reversal in the broader screen.

## Tissue evidence and selection

Table 1 footnotes b–c permit either primary or metastatic tissue above nevi for “transformation” and compare metastases with primaries for “progression.” Figure S3 assigns the two ACP5 values to metastases versus nevi (.001) and metastases versus primaries (.026). Both reuse the metastatic group. Neither result establishes a primary-versus-nevus difference. Figure S3 shows two HSF1 comparisons with nevi (.0048 and .0026), while Table 1 displays .003. Table 1 names Fisher’s test between means, Figure S3 names mixed-model ANOVA and supplement pp. 11–13 describe ANOVA and tissue exclusions. The nominal 20 cores per group do not establish analyzable counts. Individual scores, contrast definitions and model output are needed for a refit.

The following are alternative multiplicity checks at .05. They assume valid input p values. The script uses .001 as an upper bound for “<.001” and 1 as a placeholder for “ns” to keep each comparison in the count. No placeholder is reported as a measured p value.

1. Across seven progression contrasts, the three printed positives all have Holm-adjusted p around .182. Across 14 displayed cells, Holm retains four transformation cells and no progression cells.
2. Allowing three pairwise contrasts per marker gives a 21-test Bonferroni threshold of .00238. ACP5, HOXA1 and VSIG4 transformation cells pass. Even .0026 for HSF1 falls above this threshold.
3. For both claims together, double the transformation p to allow either comparison with nevi, cap at 1 and take the larger of this and the progression p. Holm across seven such joint claims gives .182 for ACP5. This intersection–union check requires no independence between contrasts. It does not adjust for every earlier or later analytical choice.

Table S4 “GOTERM_BP_FAT” entries use the literal term “cell cycle” for seven of 18 genes. C25 links VSIG4 to inflammation, C32 links ACP5 to immune and cytokine responses and C57 links HSF1 to bacterial and lipopolysaccharide responses. These were targeted, exploratory term lookups. Proliferation, tissue composition and inflammatory responses remain alternative explanations for parts of the association. Annotations provide no evidence that microbes were present or that any particular exposure or mutation caused the findings.

## Figure 7 — survival curves and concordance

`figure7_curves.csv` reads the median vertical coordinate of red and green pixels across five adjacent columns at year five. Figure 7A compares metastasis-free survival in NKI and recurrence-free survival in NCI and Stockholm. Estimated low-minus-high survival gaps for the 18-gene groups are 29, 20 and 32 percentage points. Figure 7B’s C differences versus the 70-gene grouping are +.023, −.094 and +.132, respectively. These within-cohort estimates use different groups. The figure gives no paired uncertainty or equivalence margin. The methods (p. 102) describe K-means without a transferable classification rule or the precise concordance estimator.

**Conditional check for Stockholm.** The largest printed 18-gene C is .853. We tested one interpretation, [ordinary unweighted Harrell concordance](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.metrics.concordance_index_censored.html) for the two labels shown, with half credit for tied predictions. The curves have 83 low-risk and 76 high-risk patients. At five years their estimated survival is .933 and .618, and final visible high-risk survival is .573. These come from y = 55, 126 and 136, with 1 at 40 and 0 at 265. Assume common entry, ordinary right censoring, complete plot coverage through the last analyzed event, and the same patients for C and the curves. The result need not hold for a continuous score, another horizon, a different definition of C or additional follow-up.

For each group of size n, let s be the five-year reading, e the permitted vertical error and k the maximum number censored through five years **per group**. The [Kaplan–Meier product](https://www.itl.nist.gov/div898/handbook/apr/section2/apr215.htm) yields two conservative limits.

- At least E = ceil((n − k)(1 − s − e)) events have occurred. For a fixed number of events, moving all k censorings before them gives the smallest possible survival.
- At least R = ceil(n(s − e)) − k people remain under observation beyond year five. With no censoring survival would be 1 minus the event fraction, an upper bound on the observed product for the same number of events. Thus total high-risk events also cannot exceed floor(76(1 − final high-risk survival + e)).

Use subscripts L and H for low and high risk. Correctly ordered comparable pairs number at most A = 83 times the maximum total high-risk events. At least D = E_L R_H pairs are discordant and T = E_L R_L + E_H R_H comparable pairs have tied predictions. These counts use early events paired with strictly later observations. An upper bound for C is the larger of 0.5 and (A + T/2)/(A + D + T).

With e = .03 and k = 10, A = 2,822, D = 105 and T = 1,035, giving **C ≤ .8429**. At k = 15 the bound rises to .8641 and no longer excludes .853. The plot alone does not establish k. `figure7_bounds.csv` varies both assumptions. This diagnostic identifies which inputs need clarification. It cannot establish a numerical error without the scores, censoring data and estimator.
