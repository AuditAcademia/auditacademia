# Pleasance et al. • Where are the other 3,123 changes?

I can reproduce the strand counts in [Figure 2c](https://www.nature.com/articles/nature08658). Across the same genes the paper reports 10,004 C→T changes. The two strands plus their overlaps give **6,881**. The evidence for a UV-associated pattern and a lower mutation frequency within genes survives.

[Follow the downstream citations and the 2016 figure check](trace.md). [Review, ratings, input links and hashes](review.json).

## Reproduce the checks

Use a local data directory called `inputs`. Download the files linked in the materials section of [review.json](review.json). Save S1–S6 as `pub1.xls` through `pub6.xls` or keep their publisher names ending in `nature08658_MOESM294_ESM.xls` through `299_ESM.xls`. The other filenames must match this list.

| File | Purpose |
| --- | --- |
| [hg18.2bit](https://hgdownload.soe.ucsc.edu/goldenPath/hg18/bigZips/hg18.2bit) and [ens52.gtf.gz](https://ftp.ensembl.org/pub/release-52/gtf/homo_sapiens/Homo_sapiens.NCBI36.52.gtf.gz) | NCBI36 reference sequence and Ensembl release 52. Keep the GTF compressed. |
| [craig2.xls](https://pmc-oa-opendata.s3.amazonaws.com/PMC4837349.1/srep24607-s2.xls) and [craig.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC4837349.1/PMC4837349.1.pdf) | Craig et al. Supplementary Table 1 and the specific vector PDF used for page 6. |
| [hg19.2bit](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit) and [hg18ToHg19.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg19.over.chain.gz) | Check the later reference bases and project earlier single-base coordinates. |

The statistical scripts work offline. They require no patient reads. Compare the input hashes before interpreting a difference. The two reference files total about 1.62 GB. I used Python 3.10.11. In a clean environment run the following commands from this folder.

```sh
python -m pip install xlrd==2.0.2 numpy==1.26.4 scipy==1.15.3 biopython==1.85 PyMuPDF==1.25.1
python -I rebuild.py inputs inputs rerun
python -I comparison.py inputs inputs rerun
python -I figure3.py inputs rerun
python -I verify.py rerun results
```

To check only the saved results, run `python -I verify.py` with the standard library. This also recomputes the two-sided binomial tests at 4.4% using integer weights. For the main article alone use the first analysis script. Its first argument locates the six spreadsheets and its second locates the references.

I independently fetched each of the six workbooks. Their hashes matched the supplied files. Running these analyses with each set produced the same 11 output files byte for byte. This is repeatability of this reconstruction. I did not run historical analysis code or call variants from reads.

## Which changes are inside genes?

[Results](results/results.json) • [opportunities by chromosome and context](results/opportunities.csv)

1. Each S1 row is a changed base. All 33,345 reference bases match hg18. Orient changes to C or T by reverse-complementing the sequence for a G or A reference base. C→T below includes G→A.
2. For each protein-coding gene, chromosome and strand take the span from its first through last annotated exon, including intervening introns. On chromosomes 1–22 and X there are 20,818 such spans. Including Y gives 20,907. Across all GTF contigs I count 21,416 contig–gene pairs, close to the article’s 21,417. Alternate contigs do not supply extra S1 calls. The precise original gene list is unknown.
3. Count each coordinate once. A genomic C in a plus-strand gene is on the non-transcribed strand. A genomic G stands for the complementary C on the transcribed strand. Reverse these assignments on minus-strand genes. Set aside sites with both gene orientations.
4. For each chromosome and oriented trinucleotide, multiply the observed C→T count by the fraction of all matching reference sites inside genes. Sum across strata. This keeps chromosome and sequence composition fixed. It omits unknown flanks. The authors mention low-coverage exclusions. Their mask was unavailable.

| Quantity | Recount |
| --- | ---: |
| Transcribed only | 2,773 |
| Other strand only | 4,058 |
| Both gene orientations | 50 |
| Total inside | 6,881 |
| Outside | 16,557 |
| All C→T | 23,438 |
| Expected inside under the reconstruction | 9,516.74 |
| Deficit under that comparison | 27.70% |

The article’s 10,004 is 42.68% of 23,438 and 30.00% of 33,345. Its 13,164 is 56.17% and 39.48% respectively. The actual C→T proportion inside is **29.36%**. A switch to all classes could explain the scale, but gives 10,036 using the same spans. Adding Table 1 coding, UTR and intronic counts gives 292 + 205 + 9,543 = 10,040. A transcription error is another possibility. Neither explanation reproduces 10,004 exactly. Removing both bases of all adjacent pairs gives 6,586 C→T sites inside genes.

The expected counts in the two exclusive strand categories are 4,736.92 and 4,680.67. Suppose the transcribed strand would otherwise show the same proportional deficit as the other strand. The extra shortfall is then 4,058 × 4,736.92 / 4,680.67 − 2,773, about 50.6% of the reconstructed total deficit. This **illustrates the dependence on assumptions**. Separate repair pathways, differential damage, chromatin, expression history and selection are not identified by this calculation. It cannot replace the paper’s one-third estimate with a measured causal fraction.

## Can 10.0% and p = .014 describe the same doublets?

[All 520 adjacent row pairs](results/neighbors.csv) • [counts and sensitivity tests](results/results.json)

The paper counts 32,325 single bases and 510 doublets. Strict adjacency gives 32,305 isolated bases and 520 pairs with no shared rows. Of these, 363 are CC→TT or GG→AA, compared with 360 in the paper. A candidate pair need not be one phased event. After orienting each pair as CC, 297 have a preceding pyrimidine. In 26 the next base is G, making the second C part of a CpG. The exclusive strand counts are 48 and 76, compared with 48 and 75. One more pair overlaps both gene orientations.

| Events | Percentage | Fixed background | Two-sided exact p |
| --- | ---: | ---: | ---: |
| 36/360, required for printed percentage | 10.00% | 4.4% | .00000689 |
| 26/360, if all 26 retained | 7.22% | 4.4% | .01390 |
| 26/363, strict adjacency | 7.16% | 4.4% | .01462 |
| 26/360 | 7.22% | 4.925% | .05052 |
| 26/363 | 7.16% | 4.925% | .05235 |

A subset of 360 could contain 23–26 of these 26 events. No choice of three exclusions can give 36. The precise event list, test, orientation, sidedness and unrounded background remain open. The exact calculation adds binomial masses no greater than the observed mass. The stored output also gives upper tails, which differ.

The article sampled 100,000 equivalent bases on chromosome 2. Across all unambiguous oriented C contexts there I count 4,313,444/95,643,711 CpGs (4.510%). Among targets that already have **CC**, 1,177,631/23,911,251 are CCG (4.925%). The second calculation asks whether the *pair* ends in a CpG more often than other pairs could. Coverage, doublet grouping and selection still matter. Under simple uniform sampling the chromosome 2 preceding-pyrimidine frequency of 54.39% is also far from the printed 53%. The sample and filters would help resolve this.

## What did the validation cover?

[Stratified checks](results/validation.csv) • [codon checks](results/codon_checks.csv) • [breakpoint checks](results/breakpoints.csv)

- **S1 and S4.** Matching all 299 entries by chromosome, base, reference and alternate leaves one conflict after harmonizing unknown status labels. S1 row 7050 marks CLSTN2 chr3:141622805 A→C somatic. S4 row 175 says unconfirmed and records primer interference. Changing that one status would move 454/470 to 453/470. The assay log would establish whether one entry superseded the other. The 16 unconfirmed rows are not necessarily 16 false calls. Forty-three previously catalogued base rows include one adjacent pair, consistent with 42 events if grouped.
- **S2.** Of 983 predictions, 797 say N/A. The key defines this as untested. Of the remaining 186, eight have unresolved somatic status, leaving 178. The paper reports 182 assessed. The 66 confirmed sum to 37 intergenic, 27 intronic and two UTR. All coding predictions are repeat-associated and untested. They are IL1R2 row 110, GRIK4 row 667 and GOLGA5 row 775, supported by four, five and seven reads. The coordinates flank each deletion. All 680 deleted sequences match the interior, compared with 328 starting at the left endpoint. GRIK4’s T is at 120,281,266. The note about the preceding base does not contradict this deletion.
- **S4.** Translation of the named transcripts reproduces all 292 printed amino-acid positions and the 172 missense, 15 stop and 105 silent single-base effects. Six of 13 splice labels also have a coding effect, leaving seven splice-only changes. S1 lists 198 UTR and 9,543 intronic rows before assigning those seven. Table 1 gives 205 UTR and 9,536 other intronic. A seven-row allocation is unresolved. MMP28 is G296E on the S4 transcript at row 89 versus G297E on p. 192. An isoform difference could matter. SLC4A5 rows 145–146 together would give S428I **if on the same molecule**. This conditional result does not establish phase.
- **S3.** The 37 events give 74 breakpoint labels, one exonic, 36 intronic and 37 intergenic. Twenty-two rows describe gene effects across 17 first-listed names. Excluding three translocations would give 19, the reported number of interruptions. These categories need an explicit mapping. An inversion can have a deletion effect. Three ends called intergenic overlap reconstructed protein-coding spans, at rows 13, 14 and 35. The two PTEN coordinates differ by 12,042 bases.

## What can chromosome 1q date?

[Counts](results/spectra.csv) • [exploratory Fisher tests](results/contrasts.csv) • [independent timing evidence](trace.md)

Intersect S5 and S6 over chr1:144101324–247165315 inclusive. Across all bases, C→T accounts for 360/435 homozygous and 274/509 heterozygous labels. Excluding adjacent calls gives **352/427 versus 266/501**. C→A moves from 10/427 to 95/501. The four-copy restriction gives 352/427 versus 265/499 for C→T. Among isolated C→T changes, 330/352 versus 242/266 follow a pyrimidine (93.75% versus 90.98%, exploratory p = .217). A fall in the share of C→T among *all* changes does not demonstrate a fall to zero in the absolute rate of UV damage.

On the male X, 181 heterozygous labels occur within one-copy segments. Removing the [hg18 pseudoautosomal ends](https://hgdownload.soe.ucsc.edu/gbdb/hg18/description.html) leaves 177, including 48 C→T. Of these 177, 176 say N/A and one has previous COSMIC support. Bulk mixtures, locus-specific misalignment, copy estimation and calling thresholds remain possible. X lacks the same demonstrated loss-and-copy history as 1q. This is a check on interpreting labels alone. It leaves the measured 1q contrast intact.

The contrasts file also gives the remaining autosomal loss intervals. The five-megabase screen uses listed coordinate length before gap exclusions. These are descriptive tests on related sites. They do not supply independent patient replicates or an absolute clock.
