# Recounting 1,007 mutations and checking the DNA denominators

[Greenman et al., Nature (2007)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2712719/) · [Citation trace](trace.md) · [Recalculated rates](results/rates.csv)

The specimen counts and mutation counts reproduce. A separate question is how many megabases were used to calculate each rate. The printed total of 274 Mb gives 3.68 mutations per Mb. Table 1 gives 3.93. A reconstruction using two different screen lengths gives 256.51 Mb and explains the latter figure. It also identifies two tissue groups where the nominal lengths fail.

## Inputs and commands

Save the [archived full text](https://pmc-oa-opendata.s3.amazonaws.com/PMC2712719.1/PMC2712719.1.xml) as `raw/07.xml`, the [publisher supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fnature05610/MediaObjects/41586_2007_BFnature05610_MOESM401_ESM.pdf) as `raw/07s1.pdf` and the 12-page [2006 Genetics article](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569711/) as `raw/Greenman.pdf`. The last file is used only for the opportunity-based comparison. Hashes are in [review.json](review.json).

Use Python 3.10 with Poppler pdftotext on PATH, tested with version 25.07.0. In an isolated environment run the following.

```sh
python -m pip install pymupdf==1.25.1
python -I -X utf8 screen.py raw rebuilt raw/Greenman.pdf
python -I -X utf8 recheck.py raw rebuilt
```

The scripts operate offline. The second reader uses PyMuPDF to check the roster, table boundaries and counts. It recalculates expected genes and samples with a numerically different expression. Two full executions reproduced the seven [output files](results/) byte for byte.

## Which mutations entered the calculation?

* S3, pp. 41–60, contains 210 main and 454 follow-up identifiers. Retain zero-event samples. The 171 PD identifiers are grouped as primary or early culture. Separate 39 line identifiers including six melanomas. Assign the five PD cases with at least three positive markers out of five to the repair-deficient row and separate six lung carcinoids. All 14 Table 1 sample and event totals, including the overall row, match. See [the per-sample counts](results/sample_counts.csv).
* S2, pp. 19–40, contains 1,007 main events and 91 more in follow-up. The p. 7 legend says 92 additional calls. The article and the records agree on 91. Seven changes replace two bases. Count them with the complex events. Treat the MAPK14 entry labeled complex but written as a deletion as an indel. This recovers 921 single-base changes, 78 indels and eight complex events. [The eight entries](results/complex.csv) are kept separate.
* Among single-base changes, 620 missense + 54 nonsense + 28 splice = 702 nonsilent. Add 219 silent to reach 921. S5 lists 703 nonsilent changes. The one mismatch is MAP3K14, which has a single-base change at c.2555 and an adjacent GG→AA change in NCI-H1770 on p. 28. The two entries could account for its S5 count of two. Other double changes do not produce the same discrepancy. MAP3K14 has a selection multiplier of 0.818 and ranks last. There is no evidence that the extra count entered the pooled fit.

## The denominator experiment

For each possible alternate base, sum the opportunities across silent, missense, nonsense and splice classes in [2006 Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569711/). Reunite split contexts. The three alternatives agree exactly on each source base pair total. Count a source site once. There are 660,955 C:G and 633,700 A:T positions, giving 1.294655 Mb across regions. The kinase columns give 221,341 + 219,313 = 440,654 positions.

These are **nominal benchmarks taken from the earlier paper**. They need not equal actual 2007 callable sequence. Supplementary Methods pp. 1–2 assign full screens to 192 cancers and domain screens to ten gliomas and eight leukemias. This gives 192 × 1.294655 + 18 × 0.440654 = 256.505532 Mb. The 1,007 events then give 3.92584 per Mb. Twelve of 14 published rates match to two decimals. The two that do not are glioma and other cell lines. [rates.csv](results/rates.csv) includes the inputs for every row.

| Comparison | Events | Assumed denominator | Per Mb |
| --- | ---: | --- | ---: |
| All breast tissues | 56 | 16 full | 2.7034 |
| After PD0119a, keep original DNA | 4 | 16 full | 0.1931 |
| After PD0119a, drop one target | 4 | 15 full | 0.2060 |
| All nine gliomas | 69 | 9 domain | 17.3984 |
| All glioma events with seven targets | 69 | 7 domain | 22.3693 |
| Exclude PD1487a and PD1489a | 1 | 7 domain | 0.3242 |

The reported 2.70 and 0.19 reproduce using a common 16-target denominator. The reported 22.37 and 0.32 reproduce using a common seven-target denominator. The two comparisons change in different places. For breast, the discrepancy arises after removal. For glioma, the surprising denominator precedes removal. The tumor burdens still fall sharply either way.

[Outlier checks](results/outliers.csv) also bound the required DNA without assuming equal coverage. Given conventional rounding, the original and reduced breast rates allow at most 0.2664 Mb to leave with PD0119a. The two gliomas together could remove at most 0.0083 Mb. This follows by subtracting the smallest compatible remaining length from the largest compatible original length. It assumes both rates are ratios of total events to total screened bases. An alternative weighting rule or an explicitly fixed denominator could change that interpretation.

The 33 other lines include the glioma D-542MG. Counting all 33 as full screens gives 5.64, while one domain-only screen and 32 full screens give 5.76. The reason for the treatment of that line is unresolved. The case-level coverage ledger is decisive.

## Driver mutations, genes and samples

The 2007 supplement defines the excess fraction as 1 − 1/φ. Using the reported shared φ = 1.29 gives 157.814 expected driver mutations among 702 single-base nonsilent changes. Under the conditional independence model, a unit with n nonsilent changes has probability 1 − φ^(−n) of carrying at least one. Summing by gene gives 119.440 and by specimen gives 65.478. The article reports 158, 119 and 66. A shared value of 1.290225, which also prints as 1.29, reproduces all three rounded summaries. This is a compatibility example. The unrounded estimate and simulations are unavailable.

[Fixed-rate scenarios](results/fixed_rate.csv) change the records while holding the multiplier fixed. Without PD0119a, 660 nonsilent changes remain, giving 148.37 expected drivers. This is not a likelihood refit. The 14 type-specific opportunity sets required to test or refit φ, the original p = 0.0013 and the reported intervals are missing from the checked files. The 2006 result for one breast sample cannot determine the 2007 significance level.

[All 518 S5 probabilities](results/rank_checks.csv) agree with the per-gene formula to the precision of the reported inputs, using zero for rates at or below one. The printed probabilities sum to 161.938. The individual rankings use different rates estimated for each gene. The common-rate estimate of around 119 answers a different question. A ranking conditional on noisy fitted rates is not a list of confirmed drivers. The ten highest values display as 1.000. NTRK3 has rank 9 and an interval extending from 2 to last.

As an exploratory check, the `plug_in` field in the output applies each gene’s own S5 multiplier to its own single-base changes. Summing n × max(0, 1 − 1/φ) gives 322.69 expected events, and summing the corresponding gene probabilities gives 161.94. Using the same sparse data to estimate 518 effects and then setting negative excesses to zero can inflate totals. These are diagnostics of what would happen if the ranking procedure were used for counting. The paper uses the shared multiplier for the overall count. At that fixed multiplier, even counting the extra S5 record would move 157.81 only to 158.04.

The full calculation, assumptions and sensitivity outputs are in [summary.json](results/summary.json).
