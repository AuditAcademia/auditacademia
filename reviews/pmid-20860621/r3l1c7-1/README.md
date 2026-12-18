# Review: a dosing constant fitted and tested on the same 21 patients

**The paper.** Shimokata T, Ando Y, Yasuda Y, Hamada A, Kawada K, Saito H, et al.
*Prospective evaluation of pharmacokinetically guided dosing of carboplatin in Japanese
patients with cancer.* Cancer Sci 2010; 101: 2601-5. PMID 20860621,
doi:10.1111/j.1349-7006.2010.01729.x. Open access, full text in PubMed Central.

Carboplatin is dosed by the Calvert formula, dose = target AUC x (GFR + 25), where 25 stands
for non-renal clearance. This study measured GFR by inulin clearance in 28 Japanese patients
with cancer, analysed carboplatin pharmacokinetics in 21 of them, found that the original
formula overestimated clearance, and proposed GFR + 15 for Japanese patients. That revision
has since entered Japanese clinical guidance.

I read the paper in full and answered all 65 checks that apply to a prediction model:
23 pass, 22 flag, 5 not reported, 12 not applicable, 3 could not check.

## What the checks found

**1. A significance statement that the number beside it does not support.** The Results say:
"The correlation between the observed carboplatin clearance and BSA was not significant
(r = 0.582, data not shown)." The sentence immediately before names the 21 patients, and
Table 1 reports body surface area for all 21. For r = 0.582 at n = 21 the two-sided Pearson
p is 0.0056. For "not significant" to hold at the 0.05 level, that correlation would have to
rest on 11 pairs or fewer. The paper never says how many it used.

**2. The headline accuracy is a fit, not a test.** The constant 15 was chosen by
least-squares on these 21 patients so as to minimise the mean prediction error. Table 4 then
reports the mean prediction error for GFR + 15 as -0.1%. That is the same quantity, on the
same patients, that the fitting drove to zero. There is no holdout, no cross-validation and
no second cohort, and the abstract does not say the constant was fitted this way.

**3. The constant 15 depends on an assumption the data did not establish.** The
unconstrained regression puts the intercept at 6, with a 95% interval of -13 to 24. The paper
reaches 15 by first fixing the slope at 1, on the grounds that the slope's interval
(0.93 to 1.48) includes 1. That interval also includes 1.48, so the data fail to rule 1 out
rather than show it. Two findings of no effect in 21 patients are both read as findings of no
difference.

**4. Seven patients are unaccounted for.** Twenty-eight had GFR measured; 21 had
pharmacokinetics analysed. No reason is given for the other seven, and it is not raised as a
limitation.

**5. The ethnic conclusion has no comparison group.** That non-renal clearance is lower in
Japanese patients "than in their Western counterparts" rests on comparing this cohort with
Calvert's 1989 British study, measured in a different decade with a different marker. No
Western patients were measured here. The paper argues the marker difference cannot account
for the gap, which is reasonable, but it remains a between-study comparison.

**6. The body-size explanation rests on the analysis that was called null.** The Discussion
proposes that non-renal clearance depends on body size and that smaller Japanese body sizes
might explain the lower constant. The only body-size analysis the paper reports is the one in
point 1, described as not significant and not shown. The paper's own wording is properly
hedged. What came later is not: a Japanese clinical practice guideline published in October
2023 states, under the heading "Body size, kidney function, and clearance", that in Japanese
patients "whose average body size is smaller than that of Caucasians, the nonrenal clearance
is smaller than the constant '25,' reportedly to be '15' instead", citing this paper as its
source (its reference 115).

## What holds up

The arithmetic that can be checked from the printed figures is sound. The regression intervals
follow from the stated standard errors, the square root of R squared gives the printed r of
0.901, and the shift in mean prediction error from lowering the constant by 10 matches the
clearances in Table 3 to within a point. The direction is biologically plausible: Newell's
paediatric formula, which the paper cites, replaces the constant with 0.36 x bodyweight, which
at this cohort's median 53.8 kg gives 19.4 mL/min, between 15 and 25. Funding, ethics approval,
consent and conflicts are all declared, individual patients are plotted in Figure 2, and the
paper is explicit that its formula still needs prospective validation.

## What I could not check

I could not check any value behind the figures: no patient-level data, no code and no
supplementary files are published, and I did not request them. The body surface area
correlation is marked "data not shown", so its sample size is unknown and point 1 cannot be
settled from the paper alone. PubPeer could not be searched, as the site returned an empty
page to both tools available here, so an existing comment thread would not have been seen;
PubMed and Crossref show no retraction or correction. I did not look for a systematic review.
The 1989 Calvert paper is not openly available and was not read, so nothing here is a review
of it. I have not contacted the authors or the journal.

Nothing above is a claim about anyone's intent. A typographical error in the coefficient, or
an unstated smaller sample, would explain point 1 completely and leave the paper's conclusions
standing. Neither would explain point 2, which is a separate matter.

## What would settle it

The 21 paired clearance and body surface area values, with the n used for that correlation;
and the revised formula evaluated in a cohort that was not used to choose its constant.

## Reproducing the checks

`shimokata_check.py` redoes every number above from figures printed in the paper. It needs no
data, no network and only the standard library:

    python shimokata_check.py

`shimokata_check-output.txt` is my run. The full text is at
https://pmc.ncbi.nlm.nih.gov/articles/PMC11159442/ and the sha256 of the copy I read is in
review.json.
