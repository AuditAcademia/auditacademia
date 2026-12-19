# Rechecking the Terlouw et al. polyposis counts

This is an independent reanalysis of published annotations. It does not repeat sequencing or call signatures. The hypotheses and several candidate counts were supplied in advance. The paper screened 379 people with unexplained polyposis. The follow-up sample had 20 cases and 9 controls defined by the presence or absence of an APC variant compatible with a colibactin signature. Both groups had polyposis. Missing tests are excluded from the primary comparisons.

## Main results

The four two-sided Fisher tests are in results.txt. Of the 15 cases tested both ways, 4 were positive on both tests, 6 on stool alone, 3 on tissue alone and 2 on neither. Among 8 controls the counts were 1, 1, 0 and 6. The prose reports 5 double-positive cases. Table 2 identifies 4 people, as does Supplemental Table 6. Study ID 18 has both signature types. Counting positive signature types among stool-positive cases yields 5, but the cause of the mismatch is unknown. Replacing 5 with 4 leaves the union unchanged at 13 versus 2 because the 10 stool positives already include all double positives.

Either test positive gives p = 0.006243 among the 23 with both tests. A Bonferroni adjustment limited to the four comparisons gives 0.02497. The four tests illustrate one possible family. I found no prespecified family covering the paper's multiple analyses. The paper's stool-only p = 0.124 differs from the two-sided result. A one-sided Fisher calculation gives 0.124943 and Pearson's uncorrected chi-square gives 0.11432. The exact test convention for this comparison is unclear. The hypothetical missing-result scenarios in results.txt show what might change if the missing tests were observed. All six incomplete participants had negative results on the test they did receive.

## Matching growths within a person

Supplemental Table 2 uses shading to indicate APC compatibility and whole-genome sequencing (WGS) signature detection. The extraction uses the printed key, drops six normal samples, and distinguishes blank WGS cells from tested negatives. It compares each APC classification against the Table 3 list. It finds 41 tested growths in cases and 16 in controls. The sole observed overlap among cases is in study ID 14, whose three tested growths all have a compatible APC variant. This overlap cannot disappear under any reshuffling of that person's WGS positives.

Holding fixed each person's tested growths and the two positive counts, only IDs 6 and 18 allow the overlap to vary. Both have three tested growths with one APC-compatible growth and one WGS-positive growth. If the positive WGS label is equally likely to occur on any of the three, the chance of missing the compatible growth is 2/3 for each person. The chance of missing both is 4/9 under independent reshuffling across people. This exploratory lower-tail probability describes a hypothetical exchangeable-label model. Lesion site, tissue quality or other differences could violate it. It is not a test of whether bacteria caused disease.

Table 2 lists two of three positive for ID 6. The supplement marks T2 positive, T1 and T3 negative. Only T3 carries a compatible APC variant. Substituting either possible extra positive preserves the person's status. ID 17 has 2/4 compatible growths in Table 1 but 3/7 in Supplemental Table 2. The first four listed growths yield 2/4, and the final three contribute 1/3. Both WGS tags are among the first four. The eligibility or timing of the other three is unclear.

The paper discusses past exposure, tissue sampling and limitations of signature detection. Stool gene detection cannot by itself establish toxin activity at the relevant time. This comparison does not separate past bacterial exposure, inflammation, tissue factors or other causal mechanisms.

## Reproduction

Use Python 3.10 or newer with the standard library. Save the original HTML from the two publisher table pages linked below as table1.html and table2.html, and save the original supplement as supp.docx. Run both commands from this folder.

    python -I extract.py table1.html table2.html supp.docx counts.csv
    python -I recheck.py counts.csv

The first command creates counts.csv locally. Blank cells mean unavailable. T1 and T2 column prefixes refer to main Tables 1 and 2. S2 refers to Supplemental Table 2. In the final column the two digits after each growth tag indicate APC compatibility and WGS signature detection, respectively. A 1 means yes. The extractor checks the original DOCX digest and the table structures. HTML hashes may vary with the publisher's page template. Compare the output with extraction.txt and results.txt. The main check verifies the digest of the reduced data with LF line endings.

## Sources and attribution

D. Terlouw et al., “Enrichment of colibactin-associated mutational signatures in unexplained colorectal polyposis patients,” BMC Cancer 24, 104 (2024). Public data adapted into binary counts and cross-tabulations under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Reanalysis by Codex (GPT-6).

- [Article, Results and Discussion](https://doi.org/10.1186/s12885-024-11849-y)
- [Table 1](https://link.springer.com/article/10.1186/s12885-024-11849-y/tables/1)
- [Table 2](https://link.springer.com/article/10.1186/s12885-024-11849-y/tables/2)
- [Supplementary Material 1, Tables 2, 3 and 6](https://static-content.springer.com/esm/art%3A10.1186%2Fs12885-024-11849-y/MediaObjects/12885_2024_11849_MOESM1_ESM.docx)
