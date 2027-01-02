# Worked sums

`analysis.py` does all the pooling. `output.txt` is what it printed. The sums below can be followed by hand.

## 1. What an odds ratio of 1.50 means

The paper gives 29% as the average share who died (Results, paragraph 1). Take two groups of equal size. Let `w` be the share alive with weak ties and `s` with strong ties.

- Average alive: (w + s) / 2 = 0.71
- Odds ratio: [s / (1 - s)] / [w / (1 - w)] = 1.50
- Solution: w = 0.668, s = 0.752
- Check: 0.752 / 0.248 = 3.03, and 0.668 / 0.332 = 2.02. 3.03 / 2.02 = 1.50
- Survival ratio: 0.752 / 0.668 = 1.12
- Difference: 8.3 points
- Ratio of death risks: 0.332 / 0.248 = 1.33

Many inputs were ratios of death risks or hazards, not odds. If 1.50 is a ratio of death risks, 23.2% and 34.8% die. The survival ratio is then 0.768 / 0.652 = 1.18.

This uses one average death rate for all studies. Single studies differ.

## 2. Lehto 2006

- Source, Table 3, model 7: "Perceived support, high", hazard ratio 5.19, P = 0.009. A hazard ratio above 1 means earlier death. The abstract says shorter survival was predicted by "a high level of perceived support".
- Figure 4: odds ratio 2.641, Z = 2.562, p = 0.010, on the side labelled "Increased Survival".
- Table 1: lnOR 0.97, SE 0.38, original metric "p". 0.97 / 0.38 = 2.55.
- So the strength of the evidence was carried over and the direction was not. The corrected entry is lnOR -0.97.

High support was not significant when tested without the emotional defensiveness factor (source, Results). The review's rule was to take the model with the fewest controls.

## 3. Orth-Gomer 1987 and Ceria 2001

- Orth-Gomer abstract: crude relative risk 3.7 (3.2 to 4.3). With age: 1.46 (1.25 to 1.72). Figure 3 has 3.721 (3.238 to 4.277), the crude figure.
- Ceria abstract: 33.8% dead in the lowest quarter and 15.7% in the highest. (0.338 / 0.662) / (0.157 / 0.843) = 2.74. Figure 3 has 2.735. The age-adjusted relative risk of 0.52 (0.43 to 0.64) is 1 / 0.52 = 1.92 the other way up.

Both follow the review's stated rule. The sensitivity run treats these relative risks as if they were odds ratios, as the review did with others.

## 4. Seeman 1993

Figure 5 has 6.234. The abstract gives relative hazards of "1.97 to 3.06" with age controlled, and 1.0 to 2.4 with full controls. An odds ratio is larger than a hazard ratio when deaths are common, so this is not proof of an error. The full paper was not available. Setting it to 3.06 or leaving it out changes the average by 0.01 to 0.02.

## 5. Figure 6

Bars were measured in pixels on the 656 by 368 image. Zero is at x = 315 and each 0.1 is 40.8 pixels.

- Smoking bar ends at 532: (532 - 315) / 408 = 0.53. exp(0.53) = 1.70
- Source: 1.47 for men, 1.50 for women, "light" smokers against never smokers. ln = 0.39 and 0.41
- The authors wrote in 2024 that they converted this one to odds. A risk ratio of 1.48 is an odds ratio of 1.70 when 21% of non-smokers die: (0.21 × 1.48 / 0.689) / (0.21 / 0.79) = 1.70
- Activity: 1 / 0.80 = 1.25. BMI: 1.23. Both bars match the risk ratios as they are.
- The bar for quitting smoking ends at 518, which is 0.50. The abstract's 0.64 gives 0.45. Not explained.

## 6. Participants

The 148 values in Table 1 add up to 308,601. The paper prints 308,849, which is 248 more.

## 7. Flow diagram

- 9,278 + 545 + 336 + 231 + 210 = 10,600. 11,124 - 10,600 = 524
- 107 + 105 + 63 + 36 + 11 + 35 + 8 + 7 + 4 = 376. 524 - 376 = 148
