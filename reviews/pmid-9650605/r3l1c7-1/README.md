# The linear-quadratic model and other radiobiological models, first review

Brenner et al. 1998 argue that the linear-quadratic (LQ) formula used to plan radiotherapy gives nearly the same timing predictions as models built on a different idea, that repair becomes overloaded. This review solved the paper's equations again and compared the results with its figures and text. [Paper](https://www.columbia.edu/~djb3/papers/radres13.pdf)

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

**"The equivalence would still hold" in the extreme case.** For alpha/beta 2 Gy and a 3 h half-time, LQ is 2% off for 20 daily fractions, 18% off for five, and 25% off for fractions 6 hours apart.

**One assumption carries much of the agreement.** Every number shown lets only repair saturate. If misrepair saturates a tenth as much, the LQ error for five daily fractions goes from under 1% to 12%.

## Printed formulas

| Where | Problem | Effect |
|---|---|---|
| Eq. 5, p. 85 | Gives G = 0 for one fraction. Should be (n + the printed expression) / n² | Wrong if copied |
| Eqs. 8 and A14 | Right side is twice the left | None here: 780 or 1,560 Gy are both far above any dose used |
| Eq. A13, p. 89 | Minus sign in zeta should be a plus | None when epsilon 2 = 0 |
| p. 89, "would converge to the true solution" | Not for the lesion number: it diverges at 8 Gy | Survival is unaffected when epsilon 2 = 0 |

The curves in Figs. 1 and 2 sit a little below the recomputed values: about 1.5% against 1.71%, and 0.37% against 0.49%.

## Points in the supplied critique that did not hold

- that the theorem breaks inside the standard dose range. The series for the number of lesions does fail above about 5 Gy, but with the paper's values the survival result does not, and LQ is within 0.3% for five fractions of 8.7 Gy
- that low alpha/beta tissue fails at 1.5 Gy per fraction. For a 2 Gy fraction with alpha/beta 3 Gy the error in dose is about 0.2%
- that Fig. 3 shows late-responding tissue. It shows the early-tissue values. The late result is one sentence of text
- that epsilon 2 = 0 was chosen to rig the result. The value comes from an earlier published fit, reference 24. How much depends on it is a fair point and is flagged
- that the exceptions are brushed aside in the Discussion. They have their own paragraph on p. 87, with a reason
- that the paper claims LQ is universal. It says low or intermediate doses several times
- claims about motive, and about what clinicians believed

## Repeat it

`python lq_check.py` needs no packages, takes under a minute and prints `lq_check-output.txt`.

## Not checked

Reference 24, where the parameters come from, PubPeer, and the full text of later papers. All 62 checks that apply are answered in [review.json](review.json).
