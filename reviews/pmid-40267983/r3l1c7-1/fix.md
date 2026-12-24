# Four changes to test against the deposited scripts

These are proposed repairs to the public reproduction path. The historical model fits remain unavailable. The comparisons below specify the change to the isolated operations. The complete executable transformations are in prepare.py. The generated R files remain local.

## 1. Count people at the boundary

Seven files contain the same decision. See published.txt for the filenames and lines, starting with 5c line 38.

```diff
- total calls in a variant column > 10
+ count of positive people in that column >= 10
```

This assumes one complete, nonnegative row per person. Check that assumption before use. For a verified binary matrix changing just the comparison suffices. If missing values exist, first account for uncallable people. In examples.json, nine and eleven are controls. Ten ones must qualify. Nine positive patients with two extra calls in the first patient still give nine carriers. The latter example tests a potential issue only if the input allows counts above one. A reported column can have fewer than ten remaining carriers after Lynch exclusions. Verify which cohort defines eligibility.

## 2. Label what was tested

```diff
- pair the count above zero with the P value for high activity
+ show the count meeting the modeled rule beside that P value
```

Retain the original frequency bar as a separately labeled descriptive series if desired. For a signal present in more than 70% of cases, compute the median once across the analysis cohort, then count strictly higher values by age. Here nine out of ten are positive and five exceed the median 3.5. The universal example gives ten and five. The uncommon example gives two and two. In Table 12 there are 704 positive ID14 values, 396 strictly above 114, and 6 equal to 114. This display change leaves the fitted outcome untouched. A prevalence test is a different analysis. Binary presence is constant for ID2. The paper says at least 70%, while the release uses a strict threshold. No reported common class changes at this boundary.

## 3. Use the statistic named in the supplement

```diff
- mean in MSI / mean in MSS
+ median in MSI / median in MSS
```

For 3, 4, 35 versus 1, 2, 3 the ratios are 14/2 and 4/2. In the balanced control both ratios equal 2. Four public signature columns were passed through the two arithmetic operations. The file selects ID2 last. The other three results are sensitivity checks. Zero is a valid median for MSI SBS5 because only 57 of 153 tumors have a positive call. A nonzero mean can coexist with that median.

## 4. Restore the link between formula and panel

```diff
- Supplementary panel 7c–e uses the file labeled SF7c-e, and 8c–e the file labeled SF8c-e
+ Route the five-component file to 7c–e and the group file to 8c–e
```

This is a candidate filename repair. Leave a and b alone. Inspect the model terms in published.txt and aligned.txt. The R contrast uses the two c formulas on the same artificial predictors with seed 2041 to check the terms, without reinterpreting any printed P value. The historical run could already have used the right assignments. Only an authenticated mapping or matched reruns could settle that.
