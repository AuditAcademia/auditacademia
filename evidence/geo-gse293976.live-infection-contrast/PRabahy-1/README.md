# Is there a live H. pylori contrast in GSE293976?

No. The sample records do not describe one.

Fields read, for all 12 samples (GSM8895671 to GSM8895682): `Sample_title`, `Sample_source_name_ch1`, `Sample_characteristics_ch1` (cell line, cell type, genotype, treatment), `Sample_description` and the protocol fields. The file is the SOFT file named in the task, pinned by hash in `claim.json`.

- `treatment` has two values: `2-DG` (3 samples) and `NA` (9 samples).
- `cell line` has two values: `AGS` (8 samples) and `GES` (4 samples).
- H. pylori is named once in the whole file, in `Series_title`. No sample field names it, and none mentions infection, a strain, a dose or an exposure time.
- `Series_overall_design` lists two comparisons: AGS with and without 2-DG, and AGS against GES. Neither is an infection.

One record is inconsistent. GSM8895679 is titled "AGC cells, 3", like the two samples before it, and its source name and cell line fields say `GES`. The design would lead a reader to expect three AGS and three GES samples there. The fields give two and four. This does not affect the answer, and the record alone does not show which entry is right.

What was not checked: the paper linked to the series (PMID 42021123), its supplement and the expression data. They may describe an infection experiment that these records do not.
