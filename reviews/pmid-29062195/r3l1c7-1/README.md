# More leukemia patients had parasite antibodies. The study leaves the result for CML unknown.

[Gharavi, Roozbehani and Mandeh (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5639104/), Veterinary World 10, pp. 1063–1065. The supplied PDF matched the archived copy byte for byte. The first review and the calculations here apply to the combined survey. The later study in children is a separate check.

## If the audit is correct

**What were we told?** Researchers found more antibodies to the parasite Toxoplasma gondii in a group of people with leukemia than in healthy volunteers. They discussed the risk that an infection could become active again during treatment.

**What did we find?** The difference in positive IgG tests is real in the published counts. Of 170 people in each group, 96 patients and 72 volunteers tested positive. The paper combines 67 people with chronic myeloid leukemia (CML) and 103 with acute myeloid leukemia (AML).

**Why does it matter?** The higher rate could come entirely from one of those diagnoses. The survey also took no earlier blood samples that could show whether exposure came before the cancer. It did not test whether the parasite causes leukemia.

## What the original counts leave open

Page 1064 gives age by diagnosis in Table 1, then positive tests by sex in Table 2. The paper reports a pooled result. A claim about CML alone would require the two tables to be linked.

| Possible split of 96 IgG positives | Positive in CML | Positive in AML | Whole group |
| --- | ---: | ---: | ---: |
| Example A | 20/67 (29.9%) | 76/103 (73.8%) | 96/170 |
| Example B | 45/67 (67.2%) | 51/103 (49.5%) | 96/170 |

Both fit the printed counts. The volunteer rate was 72/170 (42.4%). CML falls on different sides of that rate in the two examples. These are illustrations. Neither is an estimate. Since 103 is greater than 96, every positive could belong to AML. All 67 CML patients could also be positive, leaving 29 positives in AML. The sex totals do not narrow those bounds. For IgM the CML count ranges from 0 to 10.

There is stronger evidence for the combined group. The paper does not say who tested positive for both antibodies. The number with at least one positive result equals IgG positives plus IgM positives minus those positive for both. This gives 96–106 patients and 72–75 volunteers. All 44 possible combinations of overlap counts leave 21–34 more patients positive. The largest two-sided unpaired Fisher P across them is 0.02991. This exploratory endpoint uses the same people and supplies no independent replication.

## Which statistics hold up?

| Antibody | Patients | Volunteers | Gap in percentage points | Pearson P | Yates P | Fisher P |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IgG | 96/170 | 72/170 | +14.12 | 0.00923 | 0.01260 | 0.01249 |
| IgM | 10/170 | 3/170 | +4.12 | 0.04774 | 0.08972 | 0.08612 |

The Methods name chi-square and SPSS 16. The ordinary uncorrected Pearson test reproduces both published significance thresholds. Its expected positive count for IgM is 6.5 per group. The fact that Fisher gives a different result does not establish an arithmetic error.

All tests above treat the two groups as independent. Odds ratios with approximate 95% log-Wald intervals are 1.77 (1.15–2.71) for IgG and 3.48 (0.94–12.87) for IgM. These concern antibody positivity, not the risk of developing leukemia.

As a sensitivity check, treating both antibodies as a family gives Bonferroni-adjusted Pearson P values of 0.01846 and 0.09548. Holm gives 0.01846 and 0.04774 because the smaller P clears the first cutoff. Using two-sided Fisher with either correction retains only IgG at 5%. No specific correction was identified as planned.

## How were the controls matched?

The text describes individual age and sex matching. The six age bands contain 25, 39, 31, 28, 31 and 16 patients versus 22, 35, 30, 32, 33 and 18 volunteers. Adding the smaller count from each band gives 162. At least eight of 170 one-to-one pairs would cross a band. Matching within an age tolerance, balancing the groups overall or a reporting error could explain this. The overall distributions are similar.

If the groups were individually matched, let k be pairs in which both tested positive. Only the discordant pairs enter the exact McNemar calculation. For IgM, 10 − k and 3 − k give the following two-sided results.

| Both positive | Patient only | Volunteer only | Exact paired P |
| ---: | ---: | ---: | ---: |
| 0 | 10 | 3 | 0.09229 |
| 1 | 9 | 2 | 0.06543 |
| 2 | 8 | 1 | 0.03906 |
| 3 | 7 | 0 | 0.01563 |

For IgG the paired P first falls below 0.05 at 15 double-positive pairs. Under exact same-sex pairing there would be at least five double-positive pairs among men because 40 + 30 exceeds 65 by five. Even with this constraint a nonsignificant paired result remains possible. The range describes what is compatible with the margins, not the likelihood of any pairing.

## Age, sex and timing

- The text puts patients between 10 and 60. Table 1 lists 16 above 60, including 12 with CML. The table starts at 11. Age over 40 applies to 48/67 (71.6%) of those with CML and 27/103 (26.2%) of those with AML.
- To test a limited alternative explanation, assign a common positivity probability to patients and volunteers in each of the six bands. The differences in band counts are +3, +4, +1, −4, −2 and −2. Even probabilities of one in the first three and zero in the others yield only eight extra **expected** positives. The observed IgG difference is 24. This does not remove sampling variation, age differences within bands, site effects or other confounding.
- The printed male and female percentages divide by positive tests. Using the number of patients of each sex gives 40/65 (61.5%) of men and 56/105 (53.3%) of women positive for IgG.
- [CDC’s interpretation of Toxoplasma serology](https://www.cdc.gov/dpdx/toxoplasmosis/) explains why IgG alone cannot date infection and IgM can persist. The study did not establish active illness, reactivation, the order of events or a leukemia mechanism.

## Follow the citations

### Zhou et al. (2019)

[Discussion, Table 4 and Supplemental Information 1](https://doi.org/10.7717/peerj.6604). Zhou describe their lack of a significant IgM difference as consistent with Gharavi. Gharavi explicitly reports statistical significance on p. 1064. A different test would reconcile the statistical thresholds. The two articles describe different outcomes. Zhou also cite the survey in a discussion of gene regulation. Gharavi did not measure that pathway.

I checked the published workbook for all 339 children labeled with leukemia and 339 controls. The first sheet gives diagnosis in D, chemotherapy history in O and antibody outcomes in Q–S. The control sheet uses M–O for outcomes. On both sheets, rows 2–340, the final flag equals either antibody positive in every record.

| Zhou group | IgG | IgM | Either |
| --- | ---: | ---: | ---: |
| All leukemia | 48/339 | 13/339 | 57/339 |
| CML and AML combined | 20/185 | 8/185 | 25/185 |
| CML alone | 2/53 | 2/53 | 4/53 |
| All controls | 31/339 | 14/339 | 33/339 |

The four positives among children labeled CML were different children. The paper’s 7.5% refers to either antibody. In this subgroup the exact 95% binomial interval for that rate spans 2.09–18.21%. All four positive records had a chemotherapy history recorded, as did 39 of 53 in total. The order of treatment and infection cannot be inferred. The diagnosis field is taken as recorded. The workbook cannot independently validate the diagnoses.

For either antibody the crude comparison is 7.55% versus 9.73%. Thirteen of the 53 children labeled CML were recorded as age one, compared with 33 of 339 controls. For each patient age, take the control share positive at that age. Average these shares over the 53 patients. The resulting comparison is 7.55% versus 7.40%. This exploratory age standardization uses small groups, does not adjust for treatment and does not show equivalence. For IgG alone the comparison is 3.77% versus 7.23% after the same weighting.

Zhou’s Discussion gives P = 0.002 for 57/339 versus 33/339. The unpaired Pearson and Fisher checks give 0.00660 and 0.00895. Both retain a difference at 5%. The reported 0.002 also appears in the chronic lymphocytic subgroup in Table 4. That coincidence does not establish how the overall P was derived. The matching and original output matter here too. No Chinese subgroup fills the missing cells in Iran.

### Duan et al. (2019) and Teimouri et al. (2022)

[Duan, Discussion, reference 28](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003632/) places the Gharavi citation after a claim about gene expression and carcinogenesis. No gene expression, transformation or cancer onset was measured in the cited survey. This affects support for that explanation. It does not change the lymphoma study’s own antibody counts.

[Teimouri, Tables 1 and 2, reference 37](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825698/) correctly records 96/170 and 10/170 but repeats ages 10–60 twice. Correcting that label alone changes neither fraction. The review’s entire statistical model was not rerun. These are three verified uses, not an exhaustive census.

## Reproduce the checks

Python 3.10.11, SciPy 1.15.3 and xlrd 2.0.2 were used. Run in this folder. The code works from published counts and public files. No publisher scripts were executed.

1. Run `python verify.py` to regenerate pooled.csv, splits.csv, pairing.csv and either.csv from the two 2017 tables. The script checks all sex-compatible splits and calculates exact paired probabilities both with a binomial test and a direct sum.
2. Use the public URLs and SHA-256 hashes in review.json. Save the three citing XMLs as 6420808.xml, 7003632.xml and 9825698.xml in a separate input directory. Supply the [Zhou supplement](https://doi.org/10.7717/peerj.6604/supp-1) there as peerj-07-6604-s001.xls.
3. Run `python citations.py INPUT_DIRECTORY` to check each citation and regenerate zhou.csv. Alternatively add `--stdin` and pipe the workbook bytes on standard input. The CSV includes unadjusted group tests and a separate age-standardized control percentage. The P values compare unweighted counts. No child-level records are distributed here.
