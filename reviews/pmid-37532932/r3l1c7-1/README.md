# Five treated mice, twenty daily measurements and a claim about learning

cGAS–STING drives ageing-related inflammation and neurodegeneration
[PMID 37532932](https://pubmed.ncbi.nlm.nih.gov/37532932/)

The treated mutants averaged 61.28 seconds to find the platform. Untreated mutants averaged 73.66 seconds. The question is how much precision the experiment bought with five treated mice.

## Follow the same mice down the page

In Extended Data 10e the source sheet identifies the columns as mice. Read I9:S12 and T9:X12 in MOESM21. There are four times for each animal, one per day. The paper describes an improvement in learning. An ordinary two-factor analysis with interaction using 64 daily entries has 56 error degrees of freedom. It reproduces P = .0272. It does not model the dependence between observations from one animal. The original Prism file was unavailable.

Average each column first. The pooled two-sample test uses 14 error degrees of freedom and gives P = .1533. The 95% interval for treatment minus control is −29.97 to +5.21 seconds. Welch gives .1127. Of 4,368 possible assignments of five treated labels to sixteen intact mice, 674 give at least as large an absolute gap. This is a sensitivity test under exchangeability. The reporting summary describes random assignment while the Methods say there was none.

The observed daily gaps are +0.31, −28.36, −18.59 and −2.88 seconds. A transient difference merits consideration. The centered trajectory permutation test gives 237/4,368. A day-by-group test assuming sphericity gives P = .0629. The average and change analyses answer distinct questions. No single exploratory test settles the effect.

## Positive controls and limitations

The aged cohort in Figure 1h shows a 17.72-second mean advantage under treatment. Figure 4h shows a 23.64-second disadvantage of the untreated mutants relative to wild types. Both comparisons survive the same change of unit. All 68 values from 4h agree with 10e to its printed precision. The authors disclose this reuse.

The two prior comparisons also help interpret [Izquierdo’s commentary](https://doi.org/10.1186/s13024-023-00666-9). Its paragraph on the genetic model repeats the treatment interpretation. [Passarella et al.](https://doi.org/10.3389/fnagi.2024.1429005) cite a different biochemical finding and report measurements of their own.

## Other checks

- In MOESM16, compare Ext. Fig. 4a C14:N15 with 4g C12:N13. All 23 numeric entries agree for two different genes in different organs. The extra slot contains an outlier label versus a blank. The 26-month row also follows the 4h brain measurements after normalization. The source of the kidney numbers remains unresolved.
- In MOESM20, columns G and I in 8j match for all ten endpoints. Counting the profile once is a sensitivity analysis. The two columns might reflect a reporting error, and the displayed numbers alone cannot identify animals.
- The authors report seven donor exclusions. Ratios assigned to missing donors in early.py are hypothetical. No assumption is made that all seven lacked a response.
- Tables 3–6 and the plotted coordinates are checked separately from the GEO matrices. The latter reproduce quality filtering but do not recover the final cell labels. The whole-library IFN-list summary is descriptive and sensitive to the mix of cells. It is neither the reported cluster analysis nor an independent replication.
- The calculations are targeted checks of published data. They cannot verify tissue identity, every image, the original analysis files, or the biological origin of the reported effects. Tests outside the paper’s stated families are exploratory. None of these discrepancies establishes misconduct.

## Files and scope

Use the exact filenames in the source list. The inputs used by audit.py are article.pdf, all 21 numbered supplements and GSE234422_RAW.tar. Keep the archive intact. The other public materials support the manuscript and citation checks. No original images or study data are redistributed.

For the main result alone run `python -I maze.py sources` with source workbooks 9, 12, 16 and 21. For the full check use the command below. The independent scripts use animal-level, day-level and image measurements. The optional second-renderer branch of check_tables.py is outside the default run.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [sources/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/PMC10412454.1.pdf)
- [sources/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/PMC10412454.1.xml)
- [sources/41586_2023_6373_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM1_ESM.pdf)
- [sources/41586_2023_6373_MOESM2_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM2_ESM.pdf)
- [sources/41586_2023_6373_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM3_ESM.xlsx)
- [sources/41586_2023_6373_MOESM4_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM4_ESM.xlsx)
- [sources/41586_2023_6373_MOESM5_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM5_ESM.xlsx)
- [sources/41586_2023_6373_MOESM6_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM6_ESM.xlsx)
- [sources/41586_2023_6373_MOESM7_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM7_ESM.xlsx)
- [sources/41586_2023_6373_MOESM8_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM8_ESM.xlsx)
- [sources/41586_2023_6373_MOESM9_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM9_ESM.xlsx)
- [sources/41586_2023_6373_MOESM10_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM10_ESM.xlsx)
- [sources/41586_2023_6373_MOESM11_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM11_ESM.xlsx)
- [sources/41586_2023_6373_MOESM12_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM12_ESM.xlsx)
- [sources/41586_2023_6373_MOESM13_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM13_ESM.xlsx)
- [sources/41586_2023_6373_MOESM14_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM14_ESM.xlsx)
- [sources/41586_2023_6373_MOESM15_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM15_ESM.xlsx)
- [sources/41586_2023_6373_MOESM16_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM16_ESM.xlsx)
- [sources/41586_2023_6373_MOESM17_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM17_ESM.xlsx)
- [sources/41586_2023_6373_MOESM18_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM18_ESM.xlsx)
- [sources/41586_2023_6373_MOESM19_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM19_ESM.xlsx)
- [sources/41586_2023_6373_MOESM20_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM20_ESM.xlsx)
- [sources/41586_2023_6373_MOESM21_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10412454.1/41586_2023_6373_MOESM21_ESM.xlsx)
- [sources/GSE234422_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234422/suppl/GSE234422_RAW.tar)
- [sources/PMC10594782.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10594782.1/PMC10594782.1.xml)
- [sources/PMC11324507.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11324507.1/PMC11324507.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1.

```sh
python -I audit.py sources
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
