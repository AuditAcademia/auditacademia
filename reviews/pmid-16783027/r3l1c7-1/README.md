# One tumor supplied every stop and splice substitution in the primary tissues

[Greenman et al., Genetics 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569711/) · [Source trace](trace.md) · [All 25 omissions](results/omissions.csv)

The published calculation is reproducible to its stated precision for the 29.8 estimate. The strength of the pooled selection test depends on one specimen. The other 15 tissues contribute four substitutions. With so little information, their result cannot establish that selection is absent.

## Files and commands

Use the original 12-page Genetics PDF as `raw/Greenman.pdf`. Use [the 2005 publisher supplements](https://www.nature.com/articles/ng1571) as `raw/05s1.pdf`, `05s2.xls`, `05s3.pdf`, `05s4.pdf`, `05s5.pdf` and `05s6.pdf`, all in the same folder. Keep the 2007 [publisher supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fnature05610/MediaObjects/41586_2007_BFnature05610_MOESM401_ESM.pdf) as `raw/07s1.pdf`. The 2005 Methods PDF is for reading. [review.json](review.json) lists direct URLs and file hashes. Use a copy with the original color marks in S5. A print-to-PDF conversion can lose the marks.

Checked with Python 3.10 and Poppler pdftotext 25.07.0 on PATH. In an isolated environment run the following.

```sh
python -m pip install pymupdf==1.25.1 xlrd==2.0.2 numpy==1.26.4 scipy==1.15.3
python -I -X utf8 extract.py raw/Greenman.pdf raw rebuilt
python -I -X utf8 model.py rebuilt
python -I -X utf8 verify.py rebuilt
```

The scripts operate offline. Two runs produced byte-identical outputs in [results](results/). Compare numerical tolerances across environments. The checks use public specimen codes without names, dates of birth, individual ages or individual medical histories.

## Which mutations count?

1. Read the 11 rows of opportunities and corresponding count rows from Table 1. Each has four consequences and three regions. Preserve the domains before summing them in [table1.csv](results/table1.csv).
2. Use only the initial screen of [Stephens et al.](https://www.nature.com/articles/ng1571). Retain every specimen from S3 even if it has zero calls. Separate all nine lines from the 16 tissues. S2 maps HSA250839 to STK32B and KIAA1811 to BRSK1. The two context tables match all 91 gene and change keys after those mappings. Exclude the two in-frame deletions. Use the marked base in S5, check the pyrimidine orientation and reconstruct the TpC and CpG strata. [The 89 records](results/substitutions.csv) include source row order and only three bases of context.
3. Compare [specimens](results/specimens.csv) and [differences](results/discrepancies.csv). There are 70 genes among the 89 substitutions and 72 with both deletions. Greenman reports 90 substitutions in 71 genes. The paper has one more A to C class missense call, two fewer ordinary C to T and two more CpG-only C to T missense calls. All silent, stop and splice counts agree in all 11 strata. No missing event was silently assigned to a tumor.
4. The separate 56-tumor follow-up tested 64 genes. They match the original set with a protein-altering or splice observation including deletions. The four follow-up calls include a ROCK1 insertion. This targeted series supplies no second full-panel test. The first S2 list contains 521 accessions and 519 distinct printed symbols after trimming. Two accessions each appear for PRKAA1 and PRKACB. The source Methods describe 521 annotated kinases and the articles describe screening 518. A transcript and coverage crosswalk would reconcile those units.

## Reproduce the score test

For each stratum k, normalize the four site counts to a probability vector p and hold the number of observed events t fixed. Under the neutral model, the expected counts are t × p. Sum t × (diag(p) − p pᵀ) across strata to obtain the covariance. Omit one redundant consequence, subtract expected from observed counts to obtain U, and evaluate Uᵀ V⁻¹ U. Convolve the categorical probabilities one draw at a time. Add probability at scores at least as large as observed, including ties. No Monte Carlo draws are required.

[model.py](model.py) omits the silent dimension and uses floating-point probabilities. [verify.py](verify.py) omits splice instead, counts allocations with integer opportunity weights and uses a Cholesky factorization. The two methods agree on the published data, the reconstructed set and the 24-specimen remainder. Class-specific tests retain silent changes and only the class under examination. An empty pair is undefined.

| Data | Events | Overall p | Stop vs silent p | Splice vs silent p |
| --- | ---: | ---: | ---: | ---: |
| Table 1 | 90 | 0.000248 | 0.00125 | 0.00657 |
| Traceable initial screen | 89 | 0.000295 | 0.00125 | 0.00657 |
| PD0119a | 52 | 0.000116 | 0.00239 | 0.02743 |
| Other 24, including lines | 37 | 0.25117 | 0.53008 | 0.11072 |
| Tissues only | 56 | 0.000187 | 0.00239 | 0.02743 |
| Other 15 tissues | 4 | 0.63451 | undefined | undefined |
| Lines only | 33 | 0.29781 | 0.53008 | 0.11072 |

See [tests.csv](results/tests.csv) and [unresolved.csv](results/unresolved.csv). Subtracting the traced PD0119a directly from Table 1 gives p = 0.229. All four scenarios for the unmatched count and context split keep the remainder above 0.22.

**A fair comparison.** The model already stratifies by mutation type. Provided the relative opportunities within each type are identical across specimens, separate multinomials with common probabilities add to the same pooled multinomial. Excess events in one tumor therefore do not alone disprove the pooled test. Correlated mutations and different callability could change its calibration. The omission analysis asks whether the conclusion transfers to another set of specimens.

Condition on the stratum totals, PD0119a’s event counts and the number of stop or splice cases in each stratum. Under random allocation within strata, summing independent hypergeometric distributions gives 12.29 such events expected in PD0119a versus 14 seen. Upper tail 0.215, two-sided absolute-deviation p = 0.337. Within tissue alone the expectation is 13.5. This exploratory comparison gives little evidence of unusual enrichment relative to the very high burden.

**Other tests.** H0 versus H1 pools the three nonsilent types, giving p = 0.09477. H0 versus H2 allows the three effects to differ, giving 0.000248 versus 0.00029 reported. That gap is compatible with 100,000 simulations. H1 versus H2 instead conditions on the nonsilent totals and compares their three classes. I get 0.000498 versus 0.00096. A simulation with that exact tail expects about 50 exceedances in 100,000, compared with about 96 implied. The implementation difference is unresolved. The three-region score for stops gives 0.00409 versus 0.0053 in the text on p. 2198. Nine of 12 are postkinase. This region test differs from Table 4’s H2 versus H3 test of mutation types. See [statistics.json](results/statistics.json).

## Why 58 missense changes can supply 15.77 estimated drivers

The fixed-total null predicts 20.71 silent, 62.89 missense, 4.43 nonsense and 1.96 splice events out of 90. The observed counts are 14, 58, 12 and 6. In the separate silent-plus-missense comparison, the expected missense count is 53.95. Changing what is held fixed changes the comparison.

For Equation 5, multiply the three nonsilent opportunity counts by their fitted rates relative to silent, then renormalize within each stratum. Maximize the conditional log likelihood. The fit uses log-rate scores, checked independently by derivative-free optimization. Intervals use log-scale curvature. Contributions use m × (1 − 1/R) at **positive selection**.

| Category | Rate R | Approximate 95% interval | Contribution | Separate p |
| --- | ---: | --- | ---: | ---: |
| Missense | 1.373 | 0.757–2.490 | 15.77 | 0.2681 |
| Stop | 4.475 | 2.005–9.992 | 9.32 | 0.00125 |
| Splice | 4.585 | 1.748–12.023 | 4.69 | 0.00657 |

Missense supplies 52.95% of the total. Its interval includes neutral and negative selection. Substituting the lower endpoint into the positive-selection expression would give a negative excess, which has no interpretation as a negative count of pathogenic changes.

Fixing the missense rate at one and refitting gives 8.576 stop and 4.326 splice changes. The total falls from 29.777 to 12.902. Twice the likelihood loss is 1.157. The approximate one-degree likelihood-ratio p is 0.282 and the relative likelihood is 0.561. These fits illustrate uncertainty. The latter number is not a probability that the constrained model is true. See [both fits on both data versions](results/models.json).

## Two checks on the printed mathematics

* Equation 6 uses normalized intensities r = t/T. This gives 0.244209 for the silent probability. If the draw is a random event under Equation 4, its stratum weight is proportional to rT. This gives 20.7146/90 = 0.230162. Neither value reproduces 0.2460. The main fit uses Equation 5.
* Under [NCBI translation table 1](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG1), none of 549 single-base changes from 61 sense codons generates a stop via A→G or T→C. The possible A→G entries into TAG or TGA begin at TAA, already a stop. Table 1 has 2, 7 and 858 such opportunities. Dropping them changes 29.777 to 29.787. The original annotation conventions and program could distinguish a terminal-stop convention from an export or coding error.
