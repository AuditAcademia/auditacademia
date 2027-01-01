# Tsuyuki 2021 amplification labels and reuse trace

**Rule and labels.** Figure 2 defines amplification as the slope for a gene divided by the slope for the whole panel, cutoff 3. The supplement reproduces all seven printed labels; the drawn lines and the printed labels require different regressions (through-zero vs free-intercept and row/reference choices).

| Case | Gene | Printed | Drawn slope ratio | Through zero |
|---|---|---:|---:|---:|
| B-GC1 | ERBB2 | 7.7 | 8.180 | 7.693 |
| B-GC45 | ERBB2 | 5.2 | 1.5577 | 5.1857 |
| B-GC73 | ERBB2 | 6.7 | 9.711 | 6.679 |
| B-GC43 | KRAS | 3.3 | 3.338 | 3.342 |
| B-GC88 | KRAS | 4.8 | 5.067 | 4.773 |
| B-GC38 | PIK3CA | 7.9 | 8.177 | 7.892 |
| B-GC91 | MET | 4.8 | 2.789 | 4.761 |

For B-GC45, data-unit slopes 2.34354 / 1.50447 = 1.558 while the printed label is 5.2; for B-GC91 the drawn ratio is 2.789 while printed 4.8. Only a through-zero fit over 190 regions with retained reference means reproduces all seven labels at the stated precision among eight tested settings. Free-intercept fits drop B-GC45 ERBB2 and B-GC91 MET below 3 and add calls in B-GC6, B-GC19 and B-GC87.

**Measurements and profiles.** Supplementary Tables S7/S8 hold 42 and 32 specimen columns × 190 measurements (14,060 depths). The PDF has 190 filled markers per panel; 1,330 marker centers and 30 open circles were checked (max error <0.4 PDF point). B-GC4 and B-GC7 fail the coverage rule (90 and 119 low-coverage regions); printed averages agree within one read with all 42, while plotted x-values use the 40 retained samples. The full cohort contains **90 patients** (72 new, 18 reused from Yoda et al. 2014; all 18 IDs match after suffix removal; 14 point entries and 3 ERBB2 estimates agree). Figure 1’s 62 black cells represent 68 point entries and 10 red amplification positions; 38 group positions match Figure 3. Kodama et al. (2025, DOI 10.1159/000543645) describe 15 mutations, which counts genes rather than the 36 and 32 point entries in 28 and 19 patients.

**Conclusion boundary.** The drawn-line/label discrepancy does not establish false biological calls: scaled individual regions remain elevated (B-GC45 ERBB2 4.82–5.80; B-GC91 MET 4.46–5.29). It also does not establish an infection-group difference; a broader rule gives 13/55 vs 9/35 (Fisher P=1). Scripts and results are in `reviews/pmid-34873204/r3l1c7-1/`; independent verification in `peer-views/pmid-34873204/adavidzh-1/`.
