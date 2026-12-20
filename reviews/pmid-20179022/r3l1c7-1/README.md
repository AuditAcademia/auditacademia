# Half of the new protein-changing calls came from MeWo

First review of [Berger et al., Genome Research 2010](https://genome.cshlp.org/content/20/4/413), PMID 20179022, GSE17593. See [the evidence and citation trail](trace.md) for why the denominator matters. The two Maher PDFs belong to the earlier study cited as 2009a.

## Check the result without a program

Open [S5](https://genome.cshlp.org/content/genome/suppl/2010/02/23/gr.103697.109.DC1/Suppl_Table_S5.xls). Count rows by sample and validation status, omitting the header. One line accounts for 361 of 721. Filtering for the 27 somatic entries leaves M000921 and M970109. Filtering for blank status includes MeWo rows 31 and 557, both described in the Results as genotyped. A blank cannot be treated as proof of no testing. The [summary by sample](results/validation.csv) keeps every category.

Check [Table 3](https://genome.cshlp.org/content/genome/20/4/413/T3.large.jpg) against S5 rows 575 and 651. Test the position offset before comparing the chromosomes. For Figure 4B, place 5 and 18 in the first row and 2 and 45 in the second. Column one means RB1 loss. In S4 row 5201, label the ten melanoma values from Table 2 before averaging. Exclude the K-562 column.

## Recalculate from the source files

The scripts here are independent audit code. They do not recreate the original variant caller. No study software or pasted program was run. The [manifest](review.json) gives source URLs, IDs and SHA-256 digests. The publisher can change a PDF download stamp. Archive metadata and citation records can also change. Do not run unreviewed code. Use a separate working directory and follow the project guidance for isolation.

The runs used Python 3.10.11, xlrd 2.0.2, scipy 1.15.3, PyMuPDF 1.25.1 and requests 2.32.5. Use an empty working directory with these scripts and `table3.txt`. Put the following inputs in its `raw` subdirectory.

| Manifest IDs | Local names | Use |
|---|---|---|
| s1 to s6 | s1.xls through s6.xls | Original binary journal sheets |
| maher-supplement | ms.pdf | Maher 2009 publisher supplement, 42 pages |
| gse17593, gse17349, gse17359, gse20156 | 17593.soft.gz, 17349.soft.gz, 17359.soft.gz, 20156.soft.gz | Series membership |
| k562 | 1922.gz | K-562 matrix header |
| bam-list | fl.txt | GEO file list with lengths |
| hg18 | hg18.2bit | Human reference, March 2006 |

For an offline replay, place the fourteen GSM506401–GSM506414 files under `bam` with original basenames. Allow about 8 GB for source files. Without local files, `libraries.py` downloads the listed BAMs from GEO and `hg18.py` gets the reference from UCSC. The first run of `reference.py` requests each three-base context at the published coordinates from UCSC and caches the JSON in `raw`. An offline option is to use the checked `results/reference.csv` in the working directory and omit that network step. The final script verifies every context against the independent local reference file.

```sh
python geo.py raw
python libraries.py raw/fl.txt
python pileup.py raw/s5.xls
python coverage.py raw/s5.xls
python reference.py
python audit.py
```

Use a fresh directory when changing inputs. The flag totals and site counts are cached beside the BAMs. Compare the 15 top-level CSV files to [results](results) allowing for line endings. A second pass from the same input files with new caches and fresh reference queries gave identical bytes before repository line-ending normalization.

## Reading the outputs

* [Inventory](results/inventory.csv), [library counts and hashes](results/libraries.csv) and [filters](results/filters.csv) join all 41 accessions to their series and all fourteen RNA files to S1 by sample and exact pair counts. The BAMs contain the expected-orientation subset. Counts use the primary first mate, both mapped, then remove duplicate flags. Original discarded fragments cannot be recovered here.
* [Per-site audit](results/pileup.csv) checks all 27 somatic missense sites. `table3.txt` is a five-field transcription of gene, position, reference and alternate as one pair, protein change and chromosome, retaining both disputed print labels. S5 uses one-based positions. The BAM reader walks alignment operations, drops unmapped, nonprimary, failed-quality, duplicate and zero mapping quality records and counts aligned bases with no further base-quality threshold. Both ends can contribute. Counts are RNA observations, not independent DNA validation. The three coordinate interpretations are explicit.
* [Reference](results/reference.csv), [per-lane support](results/lanes.csv), [agreement](results/repeat.csv) and [spectra](results/spectrum.csv) use hg18. For S5 without a printed nucleotide change we use the most frequently seen nonreference base at that listed site. Spectrum counts exclude tied maxima. No genotypes are inferred for additional sites. C→T requires C or T on either flank to count as a dipyrimidine event. For the reverse complement G→A the equivalent neighbors are A or G. Every column is descriptive. Single substitutions do not establish a complete exposure signature.
* [Hypothetical completions](results/completions.csv) explore the validation denominator given stated assumptions. [Rate examples](results/rates.csv) show the degree of freedom left by two percentages. [Deletion sensitivity](results/deletions.csv) compares Pearson, Fisher and continuity correction. The first Fisher value is also checked by summing integer combinations. Rows after the first are hypothetical.
* [Fusion evidence](results/fusion.csv) joins S2, S3 and S6 by the supplementary names. Table 1 uses TMEM8B where S2 uses C9orf127. A blank product or an unlisted pair is different from evidence that the two genes were never joined. No assay sequences are redistributed.
* [CDK2 by sample](results/cdk2.csv) and [three groupings](results/labels.csv) use the absolute difference of arithmetic means. Enumerate every subset of the indicated size among included samples, counting ties. These reference fractions describe label sensitivity. Expression affects the chance of detection, so random exchange of labels is a poor model for assigning causality.

The checklist and claim ratings are in `review.json`. A rating applies to the stated claim only. Flag counts include related checks and should never be summed as independent errors.
