# Mouse outcomes in Scott et al. (2011)

[Scott et al., Cancer Cell 20, 92–103](https://doi.org/10.1016/j.ccr.2011.05.025), Figures 3B, 3D and 4. Journal pages 95–98 describe the results. See also page 100 and Supplemental Experimental Procedures, page 14. All calculations use reported counts or readings of the published figures. No individual records were available.

## What the observations support

**Spread from melanoma remains uncertain.** In Figure 4A, 2 of 5 mice in the ACP5 group and 0 of 5 controls had metastases at necropsy. The difference was 40 percentage points (approximate 95% score interval −12 to 77, two-sided Fisher p = 0.444). This small comparison allows large increases as well as no effect. There are no event times to analyze. The unit is a mouse, regardless of the number of lesions or organs involved.

**The stronger result comes from a mammary tumor model.** In Figure 4B, 8 of 9 ACP5 mice and 0 of 8 controls had visible lung disease at necropsy. The difference was 89 percentage points (95% score interval 43 to 98, Fisher p = 0.000411). Holm adjustment over the two spread comparisons gives p = 0.000823 for 4B and 0.444 for 4A. Changing any one outcome in 4B leaves Fisher p at or below 0.00338. Figure 4C illustrates lung findings in this model and supplies no additional independent denominator. The two models address different populations and endpoints.

The investigators examined animals for spread at sacrifice, triggered by primary tumor burden. A positive examination establishes that detectable spread had occurred by that date. Its onset could have been earlier. The negative examinations occurred at potentially different durations of follow-up. Comparing positivity at examination describes these cohorts, but inspection timing may itself depend on growth. Neither the binary comparison nor the Kaplan–Meier display establishes an effect on onset independent of growth. Individual examination dates, stopping reasons, prior negative assessments and ascertainment records would clarify this.

**Primary tumor formation is a separate outcome.** Figure 3B shows approximately 7 of 10 ACP5 mice with tumors versus 0 of 10 GFP controls, with two-sided exact log-rank p = 0.00310. Figure 3D shows approximately 3 of 10 versus 0 of 10 for ACP5. The paper does not identify the overlap or provenance of these cohorts. If the two ACP5 samples were independent, their 7/10 versus 3/10 contrast would give Fisher p = 0.179. Keep the displays separate pending animal identifiers and experiment dates.

## Figure 3D reconstruction

Each row compares one candidate with an inferred control risk set of ten mice with no tumors. Denominators describe the reconstructed group at risk at the first event. They need not equal enrollment. The table uses the smallest compatible FSCN1 denominator.

| Candidate | Events / at risk | Printed log-rank p | Recalculated asymptotic p | Exact permutation p | Exact p after Holm |
| --- | ---: | ---: | ---: | ---: | ---: |
| VSIG4 | 5/10 | 0.0122 | 0.01222 | 0.03251 | 0.09752 |
| HSF1 | 4/10 | 0.0293 | 0.02930 | 0.08669 | 0.17337 |
| ACP5 | 3/10 | 0.0671 | 0.06709 | 0.21053 | 0.21053 |
| HOXA1 | 4/7 | 0.0064 | 0.00642 | 0.01471 | 0.05882 |
| NDC80 | 6/8 | 0.0008 | 0.000806 | 0.001508 | 0.007541 |
| FSCN1 | 7/7 | <0.0001 | 0.00000887 | 0.0000514 | 0.000309 |

NDC80 and FSCN1 pass 0.05 after Holm adjustment of the six exact tests in this reconstruction. Holm applied to the asymptotic p values also retains HOXA1 and VSIG4. The choice of test matters in small groups with no control events. A sensitivity family containing all seven Figure 3 comparisons retains 3B ACP5, 3D NDC80 and 3D FSCN1 under exact testing. Holm permits shared controls. These families are audit choices and leave earlier screening and selection unadjusted.

## Curve readings and assumptions

The Figure 3B caption gives ten mice per arm. Figure 3D refers to 3B without listing arm-specific sizes. Figure 4A gives both counts in the caption, and pages 96–97 give the Figure 4B counts. Figure 3 uses weeks to observed primary tumor formation. The text on page 95 describes 30 weeks of observation, although the long plateaus in Figure 3 appear to stop near week 28. The dates of final censoring are unavailable.

The script records manually read drop coordinates in the original journal PDF's embedded Figure 3 and 4 rasters on PDF pages 6 and 7 (996 × 716 and 996 × 830 pixels). The upper-left pixel has coordinates (0, 0). The x axis is calibrated to its final labeled week, and the vertical axis to 100% and 0%. Weeks round to the nearest integer. Overlapping colors obscure some segments. The CSV lists week and number of events at each visible drop.

For each candidate size from 2 through 30, the main 3D calculation fits the closest integer cumulative counts to the plateau heights, allowing three pixels of vertical error and no loss before the last event. It also searches control sizes 2 through 30, requiring a common size and agreement with every four-decimal label or bound. The one common size is ten. FSCN1 admits 7, 14, 21 or 28 mice. Varying tolerance to two or four pixels preserves the minimum sizes. These finite searches use published p values as constraints. Agreement demonstrates arithmetic compatibility, with no independent verification of the underlying data.

**Early censoring can change the inference.** If each 3D arm began with ten animals and ten controls stayed at risk, the same steps and rounded tests fit three early losses for HOXA1, two for NDC80 and three for FSCN1. The script enumerates all candidate risk sets consistent with this model. Permuting all 20 labels in each comparison, including the hypothetical early losses, gives Holm p = 0.01238 for HOXA1, compared with 0.05882 when conditioning on the smaller first risk set. This requires exchangeability of the joint event and censoring records. Neither early losses nor such exchangeability are documented. Enrollment, censoring, assignment and exclusion logs are needed.

For 4B, drops of four, two and two around weeks 10, 11 and 12 reproduce the reported asymptotic p = 0.0003 (calculated 0.000306). Holding this sequence fixed, only eight controls at risk at every drop reproduce the four-decimal label among 120 nonincreasing schedules with one or more controls remaining. The control curve alone cannot recover those risk sets. The exact permutation p is 0.000411 under this reconstruction.

## Statistical details

At a pooled drop of size d, let a and b be the two risk sets, n = a + b, and x the events in the candidate group. The log-rank score U sums x − da/n. Its variance V sums dab(n − d)/[n²(n − 1)], with the finite-population correction for ties. The asymptotic test compares U²/V with chi-square on one degree of freedom. SciPy's log-rank calculation independently checks all eight reconstructions.

The exact two-sided test fixes arm sizes and pooled follow-up and enumerates every label allocation, recomputing U²/V each time. Allocations within a tied block carry their binomial multiplicity. The tail includes equality, using rational arithmetic. Validity requires independent animals and exchangeable labels under the null. Group, cage or experiment effects cannot be checked. In the main reconstructions, two-sided tests ordered by absolute U and by Fisher table probability give the same p values as the standardized permutation test. This agreement need not hold generally. Doubling the smaller signed-score tail can differ in unequal groups. Separating every tie leaves the main exact results unchanged. The JSON also shows the effect of conditioning on one fewer control.

Differences are candidate minus control. The binary 95% intervals use Newcombe's uncorrected Wilson score method. They are approximate, unadjusted and can disagree with exact tests, as for HSF1. The CSV also gives equal-tailed exact conditional odds-ratio intervals. All upper limits are unbounded because no control animals had events. The endpoint counts from Figure 3 assume complete ascertainment for the inferred risk sets.

## Primary size and human survival

For the Figure 4B upper plot, the size axis spans 0 to 4 cm from about pixel row 522 to 339. Several markers overlap. A compatible reading on a 0.1 cm grid yields means of 2.189 cm for ACP5 and 2.125 cm for controls. The pooled two-sided t test gives t(15) = 0.645, p = 0.52886, matching 0.5289. The mean difference is 0.064 cm (95% CI −0.147 to 0.275). Welch p = 0.545. This cannot establish equivalent size or growth history. Some points appear above the stated 2 cm stopping criterion, reaching about 2.5 cm. Measurement timing, size definition and stopping records could clarify the discrepancy.

The human comparison in Figure 5B (page 99) and Figure S5 (supplement page 6) concerns melanoma-specific mortality over months. Death from another cause precludes subsequent melanoma death. If other deaths are censored, one minus Kaplan–Meier survival cannot be read as the real-world cumulative incidence of melanoma death. That quantity requires competing-event information. The mouse comparisons do not estimate human survival.

## Reproduction

Run `python mouse_audit.py` to write `mouse_outcomes.csv` and `mouse_sensitivity.json`. The optional `--pdf ARTICLE.pdf` checks selected pixel positions against the journal PDF. It does not automate the manual readings. Use `--out DIRECTORY` to choose a destination. Tested with Python 3.10.11, SciPy 1.15.3 and optional PyMuPDF 1.25.1. Empty CSV fields denote inapplicable tests. The JSON records alternative assumptions separately from the main results.
