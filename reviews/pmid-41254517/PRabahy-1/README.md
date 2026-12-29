# First review of PMID 41254517

Position management with the active cycle of breathing techniques (ACBT) after lung cancer surgery, BMC Cancer 2025.

## What was read

- The full XML from PubMed Central (PMC12625461), pinned by hash in `review.json`, with Tables 1 to 5.
- Figures 1 and 3 on the PubMed Central page. The paper lists no supplement and no code.
- Abstracts only for the cited or related papers (PMID 29784132, 35302551, 30676173).

## Calculations

`python audit.py` uses only Python's standard library (run on CPython 3.13.15). Every input is typed from the paper's tables and is visible in the script. The output is in `results.txt`. The script first checks its own distribution functions against textbook values.

1. Table 2 percentages and chi-square tests, from the counts.
2. Pairs of groups: difference with a 95% interval (Newcombe), chi-square, Fisher's exact test, and Fisher's P times three. The same for infection alone. The sample size needed to detect 9/69 against 4/69.
3. The six patients excluded after randomisation, taking none or all of them as having a complication.
4. Table 1: row totals, chi-square from the counts, and the P value the printed statistic would give as a chi-square or as an F test.
5. Tables 4 and 5: pairwise t tests with a pooled SD, from the printed means and SDs.
6. Table 3: one-way F for each day, from the printed means and SDs.

## Main results

- 17/69 = 24.64% and 4/69 = 5.80%. The paper prints 23.2% and 4.3%. The three-group test, 10.058 with P 0.007, does follow from the counts.
- Combination against routine care: 18.8 points, 95% CI 6.9 to 30.7, Fisher P 0.004.
- Combination against ACBT alone: 7.2 points, 95% CI -2.9 to 17.8, Fisher P 0.24. The paper prints no test of this pair.

## Limits

- No patient-level data were available. The data are offered on request and were not requested.
- Two of the percentages were already known from separate recomputes before the first pass was written.
- The Chinese Clinical Trial Registry and the Retraction Watch database were not searched, and the PubPeer search page did not load.
- The t tests in step 5 are approximate, since the inputs are rounded.
