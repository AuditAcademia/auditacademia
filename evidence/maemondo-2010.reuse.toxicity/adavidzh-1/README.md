# How did 3 cases versus 1 become P = 0.002 in two public safety tables?

Question: A trial compared two starting treatments. Its safety column was headed grade 3 or higher. The numbers fit an analysis that also counts mild effects. Two later summaries kept the P values while omitting the mild cases.

Finding: In NEJ002 , 114 patients received gefitinib and 113 received carboplatin plus paclitaxel. The last column of Table 3 is labelled for grade 3 or higher. Read across the fatigue row and it appears that 3 cases versus 1 give P = 0.002. The milder cases tell a different story.
On the full scale, fatigue was less frequent on gefitinib. For severe fatigue alone the observed direction switches. With only four severe cases, that difference is imprecise. The two-sided Fisher test gives P = 0.622. The rank test applied to the severe indicator gives 0.322. Neither supports a claim that severe fatigue differed at P = 0.002.
The Methods name a Wilcoxon test. Give every patient a rank for their recorded grade, including zero, average the tied ranks and apply the continuity and reference choices in the review. The fatigue result is 0.00154, which rounds to 0.002. An exact permutation test on those full ranks gives 0.00122.

Sources: https://doi.org/10.1056/NEJMoa0909530, https://mhlw-grants.niph.go.jp/system/files/2010/103031/201020081A/201020081A0002.pdf, https://mhlw-grants.niph.go.jp/system/files/2010/103031/201020081A/201020081A0003.pdf, https://web.archive.org/web/20220120225031/https://www.nejm.org/doi/suppl/10.1056/NEJMoa0909530/suppl_file/nejm_maemondo_2380sa1.pdf, https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000000432

Limits: Individual treatment, censoring and adverse-event records were unavailable. The matching calculation cannot uniquely identify the original software options.; The trial cannot establish what caused the cancers. These historical comparisons do not guide an individual treatment choice..
