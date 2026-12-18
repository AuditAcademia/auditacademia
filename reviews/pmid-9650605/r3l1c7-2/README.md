# The linear-quadratic model and other radiobiological models, first review

Brenner et al. 1998 argue that the linear-quadratic (LQ) formula used to plan radiotherapy gives nearly the same timing predictions as models built on a different idea, that repair becomes overloaded. This review solved the paper's equations again and compared the results with its figures and text. [Paper](https://www.columbia.edu/~djb3/papers/radres13.pdf)

This is version 2. It adds the points marked **new**, tested from a third critique.

This is a comparison of two models. Nothing here shows that a treatment was wrong, and none of it is advice about treatment.

## What holds

- The main derivation. To second order in dose, the saturable model gives the LQ form with the same time factor.
- Ordinary daily treatment. For late-responding tissue, LQ is within 0.2% for 20 daily fractions and 1% for five.
- Fig. 3, which the new solution matches to within reading error.

## What did not reproduce

**Late-responding tissue at low dose rate.** Page 87 says the difference in dose grows to 4%. The equations give about 25%.

| 35 Gy at 0.55 Gy/h, moved to 1.5 Gy/h | Saturable model | LQ | Difference |
|---|---|---|---|
| Paper's main values (alpha/beta 8.8 Gy, 0.35 h) | 31.1 Gy | 31.9 Gy | 2.3% |
| Late tissue (alpha/beta 3 Gy, 1 h) | 17.2 Gy | 23.0 Gy | 25% |

In the second row the dose creates lesions faster than the model can repair them, so they pile up. The paper's own limit, Eq. 9, already rules that dose rate out. The paper does not say which parameters it changed to get 4%. Some unstated choices do give 4%, and `lq_check.py` lists two, so this may be a missing detail and not a wrong calculation. The authors have not been asked.

**The stated values do not fix the 4%.** alpha and beta depend only on the difference between the two saturation constants. Raising both by the same amount keeps alpha/beta at 3 Gy and the half-time at 1 h, and moves the difference from 25% to 15% to 4%. **new**

**Why the paper's first two figures do not show this.** They test single doses and daily fractions. There, two parts of the first neglected term nearly cancel. In steady low-dose-rate treatment they add up instead, and the term is about 175 times larger for the same lesion load.

**"The equivalence would still hold" in the extreme case.** For alpha/beta 2 Gy and a 3 h half-time, LQ is 2% off for 20 daily fractions, 18% off for five, and 25% off for fractions 6 hours apart.

**One assumption carries much of the agreement.** Every number shown lets only repair saturate. If misrepair saturates a tenth as much, the LQ error for five daily fractions goes from under 1% to 12%.

**Slow repair.** Agreement for daily fractions needs repair to finish overnight. With a 6 h half-time and alpha/beta 3 Gy, LQ is 9.5% off for 20 daily fractions.

**The series does not always converge.** Page 89 says the perturbation series would converge to the true solution if carried to all orders. For two 5 Gy pulses 4.2 min apart it diverges, under the paper's own values. The first-order LQ result is still close (2.476 against 2.505 lethal lesions per cell), but higher orders do not get closer: order 100 gives 3.72 and order 120 gives −0.62. **new**

**Order matters in one model and not the other.** Page 88 suggests the two models may not be distinguishable by dose and timing. Give 4 Gy and 2 Gy 30 min apart: LQ predicts the same survival in either order, while the saturable model gives 32.9% with the larger dose first and 33.5% the other way. A 2013 mouse experiment found an asymmetry of this kind. **new**

**Randomness between cells.** The paper follows averages and assumes a Poisson spread. Solving the model one cell at a time shifts the result by the same amount as a 1.5% change in dose or less, for single doses of 2 to 10 Gy. That does not undo the conclusions, but it is larger than some of the differences plotted.

## Printed formulas

| Where | Problem | Effect |
|---|---|---|
| Eq. 5, p. 85 | Gives G = 0 for one fraction. Should be (n + the printed expression) / n² | Wrong if copied |
| Eqs. 8 and A14 | Right side is twice the left | None here: 780 or 1,560 Gy are both far above any dose used |
| Eq. A13, p. 89 | Minus sign in zeta should be a plus | None when epsilon 2 = 0 |
| p. 89, "would converge to the true solution" | Diverges for the lesion number at 8 Gy, and for survival after two 5 Gy pulses 4.2 min apart | First order stays close; higher orders do not help |
| Eqs. A7, A9, A11 | Each drops a factor (1/λ, λ₂/λ, δ²) **new** | None: Eq. A12, the result, is right |

The curves in Figs. 1 and 2 sit a little below the recomputed values: about 1.5% against 1.71%, and 0.37% against 0.49%.

## The same error, ten years later **new**

The first author's [2008 review](https://www.columbia.edu/~djb3/papers/sro1.pdf) cites this paper for the equivalence. Its Eq. 6 is this paper's Eq. 5, unchanged, and its very next equation says G = 1/n for widely spaced fractions, which the printed formula does not give. Its worked example, citing this paper, says LQ and the saturable model differ by about 0.18% for one 5 Gy dose and 1.8% for ten; solving the equations gives 0.22% and 2.15%. That review supports LQ up to about 18 Gy per fraction, citing animal data as well as this paper. At 18 Gy delivered over 20 or 30 minutes, the two models disagree by 5% and 7% on the matching instant dose. The 2008 review has no review of its own here.

## Points in the supplied critiques that did not hold

- that the theorem breaks inside the standard dose range. The series can diverge there, but the first-order LQ result stays close: within 0.3% for five fractions of 8.7 Gy, and 1.2% in lethal lesions for the two-pulse example
- that low alpha/beta tissue fails at 1.5 Gy per fraction. For a 2 Gy fraction with alpha/beta 3 Gy the error in dose is about 0.2%
- that Fig. 3 shows late-responding tissue. It shows the early-tissue values. The late result is one sentence of text
- that epsilon 2 = 0 was chosen to rig the result. The value comes from an earlier published fit, reference 24. How much depends on it is a fair point and is flagged
- that the exceptions are brushed aside in the Discussion. They have their own paragraph on p. 87, with a reason
- that the paper claims LQ is universal. It says low or intermediate doses several times
- that the sharp limit on dose rate goes unmentioned. It is Eq. 9 of the paper. What the paper does not say is that its own late-tissue example goes past it
- that this limit sits inside Fig. 3. The values plotted there stay at 6% to 18% of it
- that cell kill is underestimated 16 times at 1 Gy/h. That needs unlimited treatment time. For an actual 35 Gy the factor is 2.7, which is still large
- that random variation between cells invalidates the survival equation. It shifts the result slightly
- that agreement at low doses proves nothing because LQ is derived from the same model. That is the paper's purpose, and it says so; the question is how fast agreement falls off, which is what this review measures
- that Fig. 3 hides disagreement by starting at zero. It starts at zero because each model matches its own reference, as the caption says. A 2.3% difference in dose is a 13% difference in survival, which is worth knowing but is not hidden
- claims about motive, what clinicians believed, and how later papers used this one. The claims about repair proteins were not checked

## Repeat it

`python lq_check.py` needs no packages, takes under a minute and prints `lq_check-output.txt`. Parts 9 to 13 are new in this version.

## Not checked

Reference 24, where the parameters come from, PubPeer, the full text of later papers, and the biology of repair proteins. All 62 checks that apply are answered in [review.json](review.json).
