# One assay, several uses

## From the original screen to the methods paper

[Stephens et al. (2005)](https://www.nature.com/articles/ng1571) report breast tissue and cell lines separately in Supplementary Table 3. [Greenman et al. (2006)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569711/) apply their method to that earlier screen. On p. 2198 they explicitly note that ten of twelve stops came from PD0119, labeled PD0119a in the records.

The same specimen contains every splice and silent substitution in primary tissue. The remaining stops occur in CDKL2 in HCC2218 and MAPK13 in HCC1937. The other splice records are MET in HCC2218 and TYK2 in HCC38. The data cannot locate the changes in time relative to culture. Confirmation against a matched normal checks a different question.

## Sequence context and an alternative explanation

A TpC site has a T immediately before the affected C when oriented to the pyrimidine strand. [All 22 C→G substitutions](results/contexts.csv) in PD0119a occur there. Across all mutation types, 47 of the tumor’s 52 changes sit at TpC, including all 14 stop and splice calls. Of 89 traceable events, the 66 in TpC strata yield p = 0.0000394, while the 23 outside yield p = 0.593. The split was chosen after seeing the data. See [motifs.csv](results/motifs.csv).

The 2006 model already distinguishes TpC and CpG. A coarse six-type version gives p = 0.000064 on Table 1. Grouping by eleven types attenuates the signal. The more specific TCA or TCT contexts contain 35 C→G or C→T events in PD0119a, compatible with an [APOBEC-associated pattern](https://pmc.ncbi.nlm.nih.gov/articles/PMC3789062/). This descriptive count lacks a callable TCW denominator. [Work on genotoxic stress and infection](https://www.nature.com/articles/s41467-021-25203-4) supports more than one route to APOBEC3A induction. No matched pathogen measurements, inflammatory profiles, enzyme activity or serial samples establish that route in this tumor. Mutagenesis and selection could both contribute.

## What was reused?

[Greenman et al. (2007)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2712719/) cite the 2006 paper as reference 13 and describe their adapted model on supplementary pp. 2–5. They use 14 types and distinguish coding strands. The expanded screen and the 25-specimen example have different statistical targets.

[Crosswalk](results/links.csv) compares main breast rows in S2, pp. 19–40, to the 2005 substitution records. Matching by specimen, normalized gene and class gives 85 of 89, including all 52 PD0119a observations and all 18 stop or splice entries. S3 lists the original 16 tissues and eight of the nine lines. HCC2157 and its three substitutions are absent from the 2007 main breast roster. The fourth unmatched row is a silent SgK085 entry. See [the 11 later-only rows](results/later_only.csv). The additional SMG1 A→C call in HCC1187 is an interesting candidate, but SMG1 was already present. It cannot by itself explain the extra gene.

Of the 85 matched rows, 83 pass a second label check. Coding changes compare base and position. Splice labels compare boundary offset and substitution only. MAP3K6 keeps Q672* but changes from C2104T to c.2014C>T. Under standard coding numbering, codon 672 starts at 2014. FLJ23074 also changes position. The public labels support overlap without proving identity at every genomic coordinate or independent resequencing.

## Subsequent citations

[Pleasance et al. (2010)](https://www.nature.com/articles/nature08658), p. 192, use both Greenman papers as references 6 and 18 for a selection comparison in COLO-829. Their ratio of 1.78 gives a reported p of 0.5. The later melanoma comparison did not reproduce the breast estimate of 29.8. [Kan et al.](https://www.nature.com/articles/nature09208) cite the 2007 screen as reference 4. Their gene-level multiplicity adjustment is a different issue from the conditional comparison in Equation 5.

See the [companion 2007 analysis](../../pmid-17344846/r3l1c7-1/README.md) for denominator checks, driver estimates and the database that incorporated the rankings.
