# Worked arithmetic: AI Peer View of reviews/pmid-20016485/r3l1c7-1

The inputs are the publisher's S1–S6 workbooks (hashes in README.md), hg18.2bit, hg19.2bit and the Ensembl 52 GTF. Rows are 1-based Excel rows.

## Orientation

I report every substitution from the pyrimidine of the pair: G→A counts as C→T, G→T as C→A, and so on.

In S1 (33,345 rows) this gives:

| Class | Count |
|---|---:|
| C→T | 23,438 |
| C→A | 3,647 |
| T→C | 2,076 |
| T→G | 1,891 |
| T→A | 1,699 |
| C→G | 594 |

## Gene footprint and strand

A span runs from the first to the last annotated exon of each Ensembl 52 `protein_coding` gene. There are 21,416 spans across all contigs and 20,818 on chromosomes 1–22 and X.

For a C→T call, the damaged pyrimidine is the C. The strand is assigned as follows:

| Reference base | Gene on + | Gene on − |
|---|---|---|
| C (the C is on +) | untranscribed (UT) | transcribed (T) |
| G (the C is on −) | transcribed (T) | untranscribed (UT) |

A site covered by genes on both strands is counted as "both".

- Result: T = 2,773, UT = 4,058, both = 50, outside = 16,557.
- Inside = 2,773 + 4,058 + 50 = 6,881, which is 6,881 / 23,438 = 29.36%.
- Printed: 10,004 (30%) and 13,164 (40%) expected.
  - 10,004 / 33,345 = 30.00% and 13,164 / 33,345 = 39.48%. These match the printed 30% and 40%.
  - 10,004 / 23,438 = 42.68%. This does not match the printed 30%.
- All substitution classes inside the same spans: 10,036 (30.10%).
- Table 1 coding + UTR + intronic = 292 + 205 + 9,543 = 10,040.

## Expected count inside genes

The expected count is matched by chromosome and oriented trinucleotide:

$$E = \sum_{c}\sum_{x} O_{c,x} \cdot \frac{S^{\text{gene}}_{c,x}}{S_{c,x}}$$

- $O_{c,x}$ is the number of observed C→T calls on chromosome $c$ with context $x$ (5′ base, C, 3′ base, oriented).
- $S_{c,x}$ is the number of hg18 sites with that oriented context, without Ns.
- $S^{\text{gene}}_{c,x}$ is the number of those sites inside any span.

Results:
- E = 9,516.74.
- Deficit = 1 − 6,881 / 9,516.74 = 27.70%.

## Context of C→T calls

- 21,459 of 23,438 C→T calls have a C or T as the oriented 5′ base: 91.56%. That is 64.35% of all 33,345 calls.
- Chromosome 2, all oriented C sites without Ns (95,643,711):
  - preceding pyrimidine: 52,020,289 (54.39%);
  - CpG: 4,313,444 (4.510%);
  - CCG among CC targets: 1,177,631 / 23,911,251 (4.925%).

## Doublets

S1 contains 520 runs of exactly two adjacent positions and no longer runs, so 32,305 calls are isolated.

- 363 of the pairs are CC→TT or GG→AA.
- A pair counts as CpG when the oriented base after the second C is G. For a GG pair, that means the base before it on + is C. 26 pairs qualify.
- 297 pairs have a preceding pyrimidine.
- The printed 10.0% of 360 requires k with round(1000k/360) = 100. Only k = 36 satisfies this.

Two-sided exact binomial tests (SciPy "minlike", the sum of probabilities no larger than the observed one):

| k / n | p0 | p |
|---|---|---|
| 36/360 | 0.044 | 6.886×10⁻⁶ |
| 26/360 | 0.044 | 0.0139025 |
| 26/363 | 0.044 | 0.0146198 |
| 26/360 | 0.04925 | 0.05052 |
| 26/363 | 0.04925 | 0.05235 |

The printed p = 0.014 matches 26/360 at p0 = 0.044 (7.2%), not 36/360 (10.0%).

## Validation

S1 statuses:

| Status | Rows |
|---|---:|
| SOMATIC | 454 |
| UNCONFIRMED | 16 |
| REAL, STATUS UNKNOWN | 25 |
| COSMIC | 43 |
| N/A | 32,807 |

- 454 / 470 = 96.60%.
- By class:

  | Class | Unconfirmed | Confirmed |
  |---|---:|---:|
  | C→T | 7 | 344 |
  | Other | 9 | 110 |

  Fisher two-sided p = 0.00718.
- Joining S4 to S1 on chromosome, position and both alleles matches all 299 S4 rows. There are 5 status-string differences:
  - 4 are spelling differences ("REAL, SOMATIC UNKNOWN" versus "REAL, STATUS UNKNOWN").
  - 1 is a real conflict: CLSTN2, chr3:141622805 A→C. S1 row 7050 says SOMATIC; S4 row 175 says UNCONFIRMED ("SNP under confirmation primer").
- If S4's status applies: 453 / 470 = 96.38%.

## S4 codon translation (codon_check.py)

I translated each S4 row on its named Ensembl 52 transcript. The method:

1. Collect the transcript's CDS segments in transcript order.
2. Offset by the frame of the first segment.
3. Read the codon from hg18 and complement it on − strand transcripts.
4. Substitute the alternate base.
5. Translate with the standard code.

Results:
- 292 rows have an amino-acid position: 105 silent, 172 missense and 15 nonsense.
- All 292 printed positions and residues reproduce, with 0 mismatches.
- 6 of the 13 splice-labelled rows have a coding effect (1 silent, 4 missense, 1 nonsense), leaving 7 splice-only rows.
- MMP28 is residue 296 on the S4 transcript, against p.G297E in the text on p. 192.

## S2 indels

- 680 deletions and 303 insertions.
- Statuses:

  | Status | Rows |
  |---|---:|
  | N/A | 797 |
  | SOMATIC | 66 |
  | POLYMERASE_SLIP | 51 |
  | FALSE POS | 34 |
  | GERMLINE | 27 |
  | REAL SOMATIC UNKNOWN | 8 |

- Evaluated = 983 − 797 = 186. Without the 8 unknowns: 178. The paper prints 182.
- Somatic by effect: 37 intergenic, 27 intronic, 2 UTR.
- The three coding rows (110 IL1R2, 667 GRIK4, 775 GOLGA5) are all N/A.

## S3, S5 and S6

- S3 has 37 events and 74 breakpoint labels: 37 intergenic, 36 intronic, 1 exon.
  - 25 deletions, 6 inversions, 2 tandem duplications, 1 other and 3 translocations.
- S5 has 198 segments. 10 are fractional; together they cover 695,573,486 of 2,878,815,228 bases.
- 1q window chr1:144,101,324–247,165,315 (the S5 four-copy start through the S6 LOH end):

  | Calls | Homozygous C→T | Heterozygous C→T | Homozygous C→A | Heterozygous C→A |
  |---|---|---|---|---|
  | All | 360/435 | 274/509 | 10 | 95 |
  | Isolated | 352/427 (82.4%) | 266/501 (53.1%) | 10/427 (2.3%) | 95/501 (19.0%) |

  Fisher test on the isolated C→T shares: p = 7.8×10⁻²².
- Zygosity re-labels: 497 rows carry a validation zygosity, 61 of them differ and 53 go het→hom. 1 of the 17 resolved new 1q checks changes.
- One-copy chrX:
  - 181 heterozygous labels; 177 lie outside the hg18 PARs (PAR1 ends at 2,709,520; PAR2 starts at 154,584,238).
  - 48 of those 177 are C→T.
  - Statuses: 176 N/A and 1 COSMIC.

## Craig et al. 2016, Supplementary Table 1 (35,543 SNVs)

- Against hg18, the column labelled `hg18pos` matches 7,476 reference alleles, and 166 positions lie beyond the chromosome end.
- Against hg19 it matches 35,543 of 35,543.
- On hg19, 25,922 calls are C→T and 23,718 of them have a preceding pyrimidine. That is 91.50% of C→T and 66.73% of all SNVs.

For Fig. 3A, I found 96 filled bars on PDF page 6, all with bottom y = 244.2 and width 1.6. Normalised to their total height, C→T makes up 72.849% of the chart. Comparing the bars with my 96-bin counts gives:

| Rule for the flanks of a purine-centred call | Half-sum absolute gap | C→T with a C/T 5′ base |
|---|---:|---:|
| Reverse-complement both flanks | 30.21 pp | 66.73% |
| Flip the centre only, flanks unchanged | 1.80 pp | 44.96% |
| Chart | — | 45.32% |

Neither rule gives 50.6%.
