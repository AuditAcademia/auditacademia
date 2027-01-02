# The 52% figure travelled. What did the authors actually count?

Question: The public files list 5,609 matches in 8,775 samples. Follow the 52% figure into a later article and see which pancreatic tumour counts depend on the gene list.

Finding: The Results section of Bailey and colleagues’ 2018 paper says that 52% of samples had a potentially actionable alteration. Page 379 points readers to Figure 6A. The authors also link to their analysis files . The final cell of the combined notebook gives a different answer, 0.639 .
Each sample can have a small sequence change, an alteration in the number of copies of a region, or both. The authors used a database to ask whether any of those findings might matter for treatment. We counted each participant once.
That gives 5,609 / 8,775 = 63.92% . All 33 tissue totals agree with the archived table. We also measured the 99 coloured rectangles in the published chart. The three segment counts sum to the same 5,609. Even the labels alone, allowing for dropped decimals, put the pooled share between 63.61% and 64.26%.

Sources: https://doi.org/10.1016/j.cell.2018.02.060, https://compbio.hms.harvard.edu/publications/pdf/1-s2.0-s009286741830237x-mainext.pdf, https://doi.org/10.1016/j.cell.2018.07.034, https://github.com/vanallenlab/2017-tcga-mc3_phial/tree/5c5d704f43f2ae3ec51fd916c6022ed823650885, https://github.com/vanallenlab/2017-tcga-mc3_phial/blob/5c5d704f43f2ae3ec51fd916c6022ed823650885/TCGA%20Cohort%20Combined%20-%20PA.ipynb

Limits: The 2017 notebook stores the aggregate. The final per-variant inputs and derivation of the Results percentages remain unresolved.; A database flag includes possible treatment resistance. It cannot establish what caused a particular tumour or how a patient would respond.; The later panel is reconstructed from the cited selection rules and public files. Matching all 30 totals does not uniquely identify the exact historical panel..
