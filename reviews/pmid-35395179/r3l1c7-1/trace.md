# What did the later reviews carry forward?

[Fu et al. (2022)](https://doi.org/10.1016/j.cell.2022.02.027) · [Audit and methods](README.md) · [Calculated bounds](results/reuse.csv)

This is a targeted citation trace. I checked the paragraphs in open full texts against their cited source. I used Europe PMC citation records for discovery. There is no inference here about authors' intentions or an estimate of how frequently the claims appear in the entire literature.

## Four genera and an ambiguous 80%

[Shuwen et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9600336/) describe paired cancer, surrounding tissue and lymph node samples in breast cancer patients. The next sentence attributes about 80% to Enterococcus, Lactobacillus, Streptococcus and Staphylococcus, citing Fu et al. (reference B29 in the XML). The paragraph then discusses experiments. It is easy to read the percentage as the composition of those human tissues. The denominator is unclear.

The human breast tumor column in Figure 7C gives approximately 25.87% Enterococcus, 7.30% Streptococcus and 0.37% Staphylococcus. Lactobacillus is not individually labeled. For the most generous possible estimate, assign the **entire** remaining Other category to it.

| Figure 7C tissue | Three named genera | All of Other | Maximum for the four |
|---|---:|---:|---:|
| Adjacent breast | 1.93% | 24.83% | 26.77% |
| Tumor | 33.54% | 10.24% | 43.78% |
| Involved node | 16.20% | 5.19% | 21.39% |

Bounds use unrounded heights. Even a weighted average of these three bars cannot exceed the largest bound. This rules out 80% of the **whole community displayed** in any of those bars. A fraction of a narrower subset, a read-weighted analysis from individual libraries or an entirely different population would require its own calculation.

Check the mouse results before deciding what happened. The four displayed shares in Figure 1H sum to 67.34% of the mouse tumor bar. Figure 1F instead counts isolates and gives (71 + 45 + 20 + 12)/161 = 91.93%. The 80% on p. 1363 concerns detection of a tracked marker in lungs with metastases, a different question. None of these comparisons establishes where the later percentage came from.

A defensible replacement would name the sample and the denominator, for example “In Fu's human tumor chart, three of the four genera account for about one third of the displayed composition. The chart does not give a separate value for the fourth.”

## Which tissue comparison showed greater density?

[Naik et al. (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11347752/) cite Fu as reference 15 in a discussion of tumor versus normal breast, bacterial density and lower diversity. The passage follows discussion of patients. The species matters.

* In the mouse experiment, Fu p. 1357 and Figure 1B give medians of 135,000 versus 17,000 bacterial equivalents per gram, a ratio near 7.94.
* In humans the p. 1367 text compares each tissue with environmental background. The [rank check](results/quantity.csv) agrees with the stars. An extra independent-sample comparison of breast tumor with adjacent tissue gives p around 0.10, with uncertainty about a near tie and paired observations. This cannot rule out higher human load.
* Figure 7D concerns diversity within a sample. Its [two nominal comparisons](results/diversity.csv) address a different quantity. A community can have more material and less diversity.

## How far does the mechanistic evidence travel?

[Longmore (2022)](https://pubmed.ncbi.nlm.nih.gov/35427497/) and [Polyak et al. (2022)](https://pubmed.ncbi.nlm.nih.gov/35700706/) discuss the experimental stress mechanism. These are interpretations of the experiment. [Gerbec et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11898647/) provide separate evidence of changed metastatic burden in another mouse system. The [2026 meta-analysis](https://pubmed.ncbi.nlm.nih.gov/42700124/) addresses tissue associations, and a [critical review](https://pubmed.ncbi.nlm.nih.gov/43103055/) highlights the gap in prospective human evidence.

For the human transfer question, the key comparison is whether an involved node matches its own patient's tumor better than unrelated tumors under the same center and batch conditions. Keeping the patients linked would test specificity. A positive result would still leave timing and shared local conditions to address. The authors' discussion of a receptive metastatic niche, gut effects and immunity gives concrete alternatives.
