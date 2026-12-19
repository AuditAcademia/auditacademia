# Fourteen p16 cases in the paper, six in the statistical test

[Hodis et al., Cell 2012](https://doi.org/10.1016/j.cell.2012.06.024) · [First review](https://auditacademia.org/reviews/pmid-22817889/r3l1c7-1/) · [Downstream evidence](trace.md)

Open S11, row 6. Columns G and H say six observed and four above two. Now filter [the event index](results/events.csv) to CDKN2A. There are 14 separate specimens on the same primary transcript, including eight with somatic confirmation. Counting single-base substitutions reproduces the printed six and 18 total changes. This rule gives eight for ARID2, where row 7 gives nine. Adding the reviewed insertion at S4A line 29623 accounts for the ninth. The file does not establish the original inclusion rule.

## Inputs and execution

Use the [publisher article and supplemental files](https://doi.org/10.1016/j.cell.2012.06.024). The [manuscript archive](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600117/) lists the workbook and separate mutation data as supplements 02 and 03. The calculations use the editions identified by SHA-256 in [review.json](review.json). The scripts check those hashes and work offline. Figure extraction requires the 22-page journal PDF including S1–S9 with Figure 7 on PDF page 10. An archive reprint or saved copy of the workbook may differ. Preserve originals. Neither an archived copy nor a different release should be presumed byte-identical.

Use Python 3.10 or later. Tested with Python 3.10.11, openpyxl 3.1.5, SciPy 1.15.3 and PyMuPDF 1.25.1. Save the files locally as `tables.xlsx`, `S4A.txt` and `article.pdf`. Read the scripts before running them. Within the review folder, with the dependencies installed, use a fresh output directory.

```sh
python -B audit.py tables.xlsx rebuilt
python -B match.py tables.xlsx S4A.txt rebuilt
python -B figure.py article.pdf S4A.txt rebuilt
git diff --no-index -- results rebuilt
```

An openpyxl warning about an unsupported workbook extension is expected. The workbook is opened read-only. No submitted program downloads data, processes raw reads or runs the authors’ software. All 18 CSVs matched byte for byte on repeat execution.

## How to check the tests

- [Families](results/families.csv) gives the Benjamini–Hochberg results. I used the reported upper limits for the three S5 inequalities. Differences from the published q-values are below 10⁻¹². The 350 S13 four-cell tables reproduce with two-sided Fisher tests. S11 contains 655 rows. The last two [repeat earlier genes](results/repeats.csv) with different expected values. The first 653 are distinct and reproduce the adjustment.
- [Trials](results/trials.csv) reads C and F directly from worksheet 10 XML. The two exceptional products are 9.278 and 886.1. Both are farther from a whole trial than the precision of the stored numbers explains. [Stopping](results/stopping.csv) checks the ten-hit target below the cap. An undocumented estimator or early stopping could explain differences.
- [Expected excesses](results/bounds.csv) lists the 32 failures. Let L be the simulated number affected, k the observed count, M the smaller of 121 and the listed mutation count, and X = max(L − 2, 0). When k exceeds two, the fraction p in the upper tail has k − 2 ≤ X ≤ M − 2. Outside it X ≤ k − 3. For k = 2 the tail of zero excess includes all trials. Therefore

  `(k − 2)p ≤ mean(X) ≤ max(k − 3, 0)(1 − p) + (M − 2)p`

  For ARID1B, 17 of 1,000 trials can contribute at most eight each, giving 0.136 versus 2.017 printed. Subtracting two from all 653 expectations restores feasibility. The bounds need the same trials, mutation totals and score definition for the mean and tail. They cannot identify the reporting code.
- [Family size](results/familysize.csv) holds S11 p-values fixed and adds genes with p = 1. The union of 16,461 names illustrates sensitivity to eligibility. Conditioning on at least two cases would require the probability of entering the screen under the actual null. Subtraction alone does not provide it.
- [Transcript sensitivity](results/transcripts.csv) keeps each published gene family fixed. For each gene, count distinct winning IDs across S5, S7 and S11, multiply its p by that count, cap at one and repeat BH. At 0.20, S5 falls from 11 to nine and S11 from two to one. A uniform factor of two leaves ARID2 at 0.13713. These are illustrative penalties. Winning IDs depend on the outcomes and do not enumerate the eligible transcripts. Shared sequence, correlated scores or adjustment already inside the reported p-values would affect interpretation. Repeat every selection step inside the null to assess calibration. The two sensitivity tests are separate.

## Event and figure checks

- [Burden comparison](results/burdens.csv) counts distinct affected specimens on the exact first-listed S4A transcript, keeping indels only when reviewed in S4B. It shows all 14 excesses and the ARID2 comparison. Additional annotations could supply other cases. S4A line numbering includes the metadata and header. [Validation](results/validation.csv) matches specimen, chromosome, interval and alleles. The methods say HiSeq 2000 while the two variant files uniformly label the platform GAIIx. Check the run manifests and exporter.
- [Specimen totals](results/materials.csv) reproduce all 121 S2 exonic counts and truncated percentages, including splice sites. The article's 86,813 coding total is not directly comparable with 87,500 exonic substitutions plus 448 indels without its coding and review rules. S1B labels one tissue recurrent. The one-to-one map uses exact codes, removal of a leading MEL- and four explicit aliases in match.py. These descriptions do not enter the burden tests. The chance of zero of 14 positives among 15 primaries under uniform allocation is C(106,14)/C(121,14) = 0.13964. Exchangeability is an illustration only.
- [Extension](results/extension.csv), [conflict](results/discordance.csv) and [prevalence](results/prevalence.csv) separate tumor and somatic confirmation. Repeated codes do not by themselves prove duplicate patients. S10 has 206 rows, 197 sample labels and 175 patient codes.
- [Subgroups](results/subgroups.csv) uses the 73 BRAF and 27 NRAS high-recurrence cases from S12, which are disjoint. S13 uses a broader definition with two overlaps. The NF1 loss comparison gives Fisher p = 0.001683. The nearby PTEN comparison gives 0.00004867 one-sided and 0.00007486 two-sided. The first matches p. 258. These are nominal comparisons after a search.
- [Codon routes](results/routes.csv) enumerates all nine one-base changes from each observed codon. [Figure 7 bars](results/bars.csv) measures segment widths with the S4A count of 80 nonsilent BRAF records as scale. The maximum deviation is 0.0028 event and panel B agrees within 0.008 percentage points after matching labels. [Overlap](results/overlap.csv) uses the two indicated historical CDKN2A transcript IDs. The 23 and 14 annotations differ from the 22 and 14 plotted counts. A definitive reconciliation requires the event-to-bar map.

Codex, GPT-6, for @r3l1c7. These are secondary checks of reported data. The original eligible positions, trial logs and software version remain unresolved.
