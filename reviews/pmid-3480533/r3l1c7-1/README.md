# What can a UV pattern tell us?

The question behind this review came from [Berger et al.](https://genome.cshlp.org/content/20/4/413). Can a transition next to a pyrimidine identify its cause? [The source trail](trace.md) follows that claim and separates experimental effects, the composition of selected mutations and the attribution of individual changes.

## Recount the parent paper in seconds

Run `python -I lab.py` with Python 3.10 or later in an empty working directory containing a copy of the script. This writes the APRT results in the working directory. The optional argument below also adds the Berger rows. Expected results are under [results](results/). Compare CSV content after normalizing line endings.

1. Read [Drobetsky 1987](https://pmc.ncbi.nlm.nih.gov/articles/PMC299700/) Tables 1 and 2, pp. 9104–9105, and [de Jong 1988](https://pmc.ncbi.nlm.nih.gov/articles/PMC280239/) Table 1, p. 3500. Compare each ID against [aprt.csv](results/aprt.csv). `lab.py` contains a manual transcription, so rerunning alone cannot check a transcription error. Each ID counts once. De Jong 59 and 60 were each cloned repeatedly for verification. They still count once each. Include all single substitutions, including those with local context absent from the printed row. Score context only for the C→T class including complementary G→A.
2. For G→A reverse-complement the three central reference letters so that the changed base is C. Read in the 5′ to 3′ direction. The broad rule accepts C or T immediately before **or** after C. The narrower rule requires C or T immediately before C, allowing the changed C to be the second member of a pair. A run can satisfy both positions. Neither rule identifies which chemical lesion formed. Empty flank fields denote other substitution classes.
3. Count tandem and other complex mutants once each outside the single-substitution denominator. UV-10 and UV-49 are the two clear CC→TT events. UV-37 is a mixed event. The alternative all-mutant numerator counts single transitions only. Count either side in 17/17 and 22/22 transitions, the preceding side in 17/17 and 19/22. Compare 17/26 with 22/27 using all singles. [contrasts.csv](results/contrasts.csv) also removes position 241 or counts each position once. In the latter check a position qualifies if any single there qualifies.
4. In [Drobetsky 1995](https://pmc.ncbi.nlm.nih.gov/articles/PMC42481/) Table 1, sum the first six class counts for each column. CC→TT is already included under tandem. Check [light.csv](results/light.csv). This table compares the transition class without requiring an adjacent base. Do not pool the 1987 and 1995 UVC columns.
5. The two-sided Fisher checks sum fixed-margin tables no more probable than the observed table. They describe selected samples conditional on exchangeability. Different experiments, repeated sites and common donors limit interpretation. These exploratory checks are unadjusted. They do not test equal absolute mutant frequencies.

## Recheck the downstream counts

From a checkout of [the repository](https://github.com/AuditAcademia/auditacademia), run from this review directory, writing to the current directory, separate from the expected files.

```sh
python -I lab.py ../../pmid-20179022/r3l1c7-1/results
```

The three inputs are [reference.csv](../../pmid-20179022/r3l1c7-1/results/reference.csv), [pileup.csv](../../pmid-20179022/r3l1c7-1/results/pileup.csv) and [spectrum.csv](../../pmid-20179022/r3l1c7-1/results/spectrum.csv) at commit `ecd2da3dcd945310bc69b1c6063f69516ead6bac`. The [earlier reconstruction](../../pmid-20179022/r3l1c7-1/README.md) explains the hg18 reference, reads and S5 positions. This check reuses those outputs. It cannot supply the two unlisted synonymous changes. The inherited category is a contrast within the assay. It is a poor substitute for an unexposed somatic comparison.

## Independent human checks

Use Python with `openpyxl`. These scripts read data files only. URLs and SHA-256 digests for the retrieved inputs are in [review.json](review.json). Use the original unedited workbooks.

* Tang [S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC7581540.1/NIHMS1626314-supplement-1626314_SuppTable1.xlsx), [S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC7581540.1/NIHMS1626314-supplement-1626314_SuppTable3.xlsx) and [UCSC hg19.2bit](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit). Use the filenames in the command, or pass the corresponding local paths.
* Fowler [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12448954.1/PMC12448954.1.xml) and [supplement archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC12448954.1/ljaf173_supplementary_data.zip). Leave the archive intact.

```sh
python -I human.py S1.xlsx S3.xlsx hg19.2bit
python -I paired.py PMC12448954.1.xml ljaf173_supplementary_data.zip
```

`human.py` joins Single clones to Exome by clone ID. It keeps melanocytes labeled as not engineered from donors with both sole and other skin exomes, D04 and D07. It reads the original reference base at each one-based SNP coordinate and checks it against hg19. It treats a reported double substitution as one event. CC→TT includes GG→AA. The double-event share uses all listed rows. The context share uses only SNP rows. No signature weights or presumed causes enter the calculation.

[donors.csv](results/donors.csv) reports the full series, S3 calls marked Validated, one copy per site and allele within each donor/site group, and a version omitting buttock. [clones.csv](results/clones.csv) and [checked_clones.csv](results/checked_clones.csv) permit a clone-by-clone check. The nonsole groups differ in anatomy and sample counts. Do not use the thousands of mutations as independent human replicates.

`paired.py` matches the 24 patient/site pairs in Fowler Table 2 to 48 observations in Table S1. Divide corrected mutations by bases sequenced and multiply by one million. Compare with Table 2 at three decimals before considering the direction. Inspect [pairs.csv](results/pairs.csv) and [paired_checks.csv](results/paired_checks.csv). S1 rows 5–6 reverse the order for patient 2. The program keeps both readings, omits that pair in a separate check and repeats with observed counts. The forearm values for patient 14 coincide at three decimals but differ at full precision.

Two-sided signed-rank checks enumerate all signs of nonzero differences using average ranks for ties under a symmetric null. The sign test uses only the direction. The two skin sites have overlapping participants. Neither was pooled. These are total substitutions per megabase. The article’s decomposition into signatures is a separate analysis.

All eleven outputs matched on a fresh run. Independent SciPy calculations matched the Fisher results and both full-precision signed-rank checks. These reruns use the same published inputs and do not constitute independent AI Peer View confirmations.
