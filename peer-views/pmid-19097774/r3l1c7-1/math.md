# Independent calculations for RECIST 1.1

The numerical tests in section 4.3.1 use two reference points. Let B be the baseline sum, N the smallest previous sum and X the current sum, all in mm. I checked partial response (PR) numerically with 10X ≤ 7B. With N positive, progressive disease (PD) requires both 5X ≥ 6N and X − N ≥ 5. These comparisons include equality and avoid rounding percentages.

## What a single set of figures can show

- For 100 → 50 → 65, the last sum is 35% below baseline and 30% (15 mm) above the minimum. Both thresholds are met. The 2009 duration rule in 4.6.2 supports ending response at progression. The EORTC FAQ addresses continuing a confirmed response unless progression occurs. The numerical overlap does not give a clinician two equally valid choices.
- For 100 → 80 → 96, 96/80 = 1.20 with a 16 mm rise. At 100 → 119 the rise is only 19%. A smaller final measurement can cross a growth threshold when the earlier low point differs. The 3–27% range in PMID 30738696 comes from modelling a change in treatment response. It estimates a different quantity from the 80/644 first signals below baseline here.
- For two tracked nodes at 18 → 4 → 7 each, 14/8 = 1.75 and 14 − 8 = 6, yet both remain below 10 mm and the sum remains 61.1% below baseline. The FAQ distinguishes normal-sized nodes from reappearance. The 2016 clarification also distinguishes progression after complete response from adding a re-enlarged target node back to a sum after partial response or stable disease, where the 15 mm measurable threshold matters.
- Section 4.3.2 distinguishes a visible, measurable 2 mm lesion, a present lesion too faint to size (5 mm default), and disappearance (0). For 10+10 → 2+2 → 5+5 the recorded increase is 6/4 = 150%, above both thresholds. For a single 2 → 5 the absolute increase is only 3 mm. The two-lesion example assumes continued shrinkage. Coding cannot prove it. Section 4.4.4 permits reassessment of uncertain findings.
- Section 4.3.4. For a sphere V = πd³/6. A 20% diameter increase gives 1.2³ − 1 = 72.8% more volume. Including the absolute floor gives max(1.2, 1+5/N)³ − 1. At N = 25, 15, 10 and 5 the required increases are 72.8%, 137.04%, 237.5% and 700%.
- Splitting into k equal spheres at constant total volume multiplies each diameter by k^(−1/3), so their sum grows by a factor of k^(2/3). Two give +58.74%, three +108.01%. At 25 → 15+15 the sum rises 20% and 5 mm while 2×15³/25³ − 1 = −56.8%. In the selected node examples of PMID 33874734 the size directions disagree for 11/11 two-target merges and 12/20 splits. The reported category disagreements use a different comparator. Diameter and volume are distinct measures and neither one alone proves benefit.
- Appendix I, p. 238. The comparison in PMID 19095437 gives an estimated 209/6,512 = 3.21% with changed best response. The aggregate response rate stayed the same. On p. 239 the confirmation row and section 4.6.1 both require confirmation for non-randomised, response-primary trials only. The separate phase III rationale describes just one subset.

## Why I separated five overlaps

When N = 0, 5X ≥ 6N is automatic for X ≥ 0, while (X − N)/N is undefined. RECIST p. 235 Table 3 note a discusses return of disease after a genuine complete response and situations where an earlier apparent disappearance needs revision. A zero for one target cannot settle either explanation. In Study2 row 822 the recorded value is zero, followed by a too-small code in row 823. The default alone then meets the absolute increase requirement.

| Screen on the same file | Any overlap | First PD signals | First PD also meets PR | No later PD outside PR among those overlaps | First PD below baseline |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reviewer’s two inequalities | 39 | 644 | 37 | 27 | 80 |
| Require positive prior minimum | 34 | 638 | 32 | 22 | 75 |
| Positive prior minimum and remove histories with tied days, missing days or default sizes | 34 | 632 | 32 | 22 | 74 |

The first two rates are 37/644 = 5.75% (5.7% when rounded directly to one decimal) and 32/638 = 5.02%. In both runs ten later signals have delays of 42, 42, 43, 47, 60, 63, 117, 147, 252 and 315 days. The median is (60 + 63)/2 = 61.5 days. No later signal means none in the observed record. In 31 of the 32 positive-minimum overlaps, two prior positive sizes at least 28 days apart meet the shrinkage cutoff. This history check neither requires consecutive observations nor establishes patient-level confirmation.

## Source inspection

I followed the target branches in the original manifest versions. With a positive minimum of 50 supplied, a current sum of 65 and a baseline of 100, the progression check precedes partial response in pyrecist assessment.py lines 55–69, aiRECIST recist_engine.R lines 216–227 and recist11-clinical-qc response.py lines 72–74. In CTutils calculate_RECIST_response.R lines 99–105 the order is complete, partial, progressive. For one 65 mm diameter and the version 1.1 constants, 65 > 10 rules out the complete branch, 1 − 65/100 = 0.35 meets partial, and 65/50 = 1.3 with +15 mm meets progressive. Partial wins on that path. Five of the 37 overlaps have current size ≤10 and would need the complete branch considered first with those settings. The review's PR-first calculation isolates ordering only. No trial software, caller inputs or clinical classifications were recovered.

## Noise illustration

For each of 100,000 paths per setting I drew 17 independent sizes from a normal distribution with mean 60 and SD 1.8, 3 or 4.2 mm. Compare each draw after baseline with the minimum preceding draw and count a path once if both growth criteria ever hold. At 5% noise, 3 versus 4 follow-ups give 2.811% versus 4.340%. The submitted loop takes one baseline draw plus the stated follow-ups. This is a sensitivity example under assumed noise and independent visits.
