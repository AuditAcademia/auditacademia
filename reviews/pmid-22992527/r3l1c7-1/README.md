# Figure 5c says six replicates. Five reproduce the black curve. The replay result holds.

[Blount et al., Nature 489, 513–518 (2012)](https://doi.org/10.1038/nature11514) · [PubMed 22992527](https://pubmed.ncbi.nlm.nih.gov/22992527/) · [Data deposit](https://doi.org/10.5061/dryad.8q6n4)

## The sixth series

In the Figure 4b raw file, columns C through H contain six trajectories for the reference labeled CZB152. The Figure 5c file has five, identical to C, D, E, F and H for 1,025 time points each. The five blank traces match too. Column G ranks lowest or tied for lowest 1,019 times. Each of its 1,025 log readings is finite. Removing G reproduces every archived black-line mean within one billionth of a log unit. The next best omission misses at least one point by over 0.49.

I checked the actual published line independently. With the printed ticks as anchors I measured the median dark pixel in each interior column of the raster from 24 through 168 hours. All 627 measurable columns are closer to the five-series mean. The median absolute error is 0.010 log units with five and 0.316 with six. The pixels describe one drawing. They are not independent experiments.

| Hours | Black, archived five | Black, all six from 4b | Green |
| --- | ---: | ---: | ---: |
| 24 | −0.916 | −1.288 | −1.135 |
| 48 | −0.554 | −0.958 | −0.901 |
| 72 | −0.444 | −0.662 | −0.798 |
| 96 | −0.499 | −0.811 | −0.840 |
| 120 | −0.573 | −0.867 | −0.938 |
| 144 | −0.594 | −0.876 | −1.020 |
| 168 | −0.594 | −0.780 | −1.044 |

The comparison shifts at 268 of 865 recorded times within those endpoints. Adding the sixth series makes the means closer overall. At 48 hours the five-series geometric mean is 49.8% higher than the six-series mean. This is a sensitivity check. The archive does not tell us whether the absent series failed quality control, which run IDs were intended or why it was omitted. The paper describes similar growth and does not claim that black must always exceed green.

## What the released numbers support

- Figure 1 and Tables 11–12 give 8 of 37 versus 4 of 152 assigned parents. Two-sided Fisher P = 0.00029663. C1 against C2 gives 0.62060536. Within each sampling generation, fix the number of C3 parents and the number of successful parents. Sum the independent hypergeometric counts by convolution. Under exchangeability within each stratum the probability-ordered P is 0.00036264. Opportunity per parent and dependence through shared ancestry remain open.
- The 270 entries include the ancestor. Of 205 resolved entries, 16 belong to an earlier group and 189 enter the three-way comparison. Twelve of 13 successful parents resolve in Table 11. Table 12 calls the additional one C3 while Table 11 and the Figure 7 file leave it jointly assigned. Assigning it either way preserves the association. The 17 earlier outcomes and 19 later characterizations have different stated scopes, including related experiments. The archive lacks a complete event crosswalk.
- The published 33 positive and 27 negative samples describe all of Table 4. The claimed interval contains 24 and 18. All 60 rows show within-row agreement. Check ZDB83 and ZDB87 against Table 1 before linking individuals. Page 514 also pairs six dates with five counts. The unassigned count cannot be supplied from that sentence.
- Table 2 contains 710 event rows and 20,590 membership cells. All 2,631 marked entries reconcile by position and sample across the HTML files. All 29 machine-readable event totals agree. Eleven description keys differ, including grouped ranges. These formats share curation. Five of the 20 selected rows in Tables 5–8 do not match by exact position and membership. Representation and end conventions need reconciliation before treating these as different observations.
- Table 1 gives five C1 entries. Figure 1 shows four and the summary places ZDB99 in C2. The three jointly labeled 20,000-generation entries also differ between Tables 1 and 2. Figure 5a exchanges a 3 and a 4 across two dates relative to the final column of Table 9. All nine coverage ratios remain compatible with rounding of the inputs.
- In the Figure 7 CSV, row 5 differs from the inclusive span by two units. The final replay length in row 11 is 30 units shorter than its Table 12 entry. Table 13c names ZDB293 while the replay inventory includes ZDB283. I cannot assign the correct identity from similarity of names. The four pair tables contain four, two, two and four differences, consistent with one to three other differences after excluding the focal one.
- In the cited [2008 source](https://doi.org/10.1073/pnas.0803151105), Table 1 gives an expected second-experiment mean of 26,382.35 generations after weighting by all 340 trials. Table 2 prints 28,382. The observed mean is 32,100. Enumerating without replacement gives an upper tail of 0.000613, compared with the reported Monte Carlo 0.0007. I cannot reproduce a particular random simulation. The discrepancy in the expected mean leaves the direction intact.

## File coverage and limits

The 23 CSVs contain 473,575 numeric fields by finite float parsing, counting repeated panels and excluding clock strings. The scripts check 14,357 timestamps, 2,088 expression inputs, 36 maxima, 522 expression averages, 205,735 transformed entries and 29,734 available curve averages. At decimal precision there are 21 zero differences and 1,081 negatives. One zero becomes a finite extreme value in supplementary set 1. The other undefined readings remain blank. All available means match the archived inputs including that anomaly. Rows with fewer contributors are counted in [results.txt](results.txt).

For 6c and 6d, three of four blank series reproduce the transformations and match 6a and 6b. Column D is the highest in 577 of 577 rows. A failed blank is a plausible explanation. Using all four removes every positive reference-group log input in each panel. The rejection rule matters.

The guide is an index. The images and tables document reported measurements. I did not independently validate sequence calls, reconstruct the laboratory work, authenticate specimens, refit the historical likelihood tree, recover the ten competition measurements or infer undocumented omissions. Table 14 lengths are inventory only. The counts of searchable numeric tokens in the log are coverage markers. They include bibliographic labels and do not certify that every printed number has an independent source.

## Reproduce

Save each file below in a folder named source under the exact link text. For CSVs use the deposited names, preserving spaces. The archive is read in place, so names containing a vertical bar do not need to be extracted on Windows. [review.json](review.json) records SHA-256 values. The 23 README links in the deposit have the same MD5. Only one copy is required. Mutable metadata services are listed separately in the review.

Run `python -I -X utf8 audit.py source` with Python, NumPy, SciPy, PyMuPDF and lxml installed. Compare standard output with [results.txt](results.txt). The independent scripts do not execute downloaded code. Rounding and rasterization can vary by library version.

- [final.pdf](https://www.blount-lab.org/uploads/2/3/0/3/23037222/blount_et_al_2012.pdf)
- [PMC3461117.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/PMC3461117.1.pdf)
- [PMC3461117.1.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/PMC3461117.1.xml)
- [NIHMS402795-supplement-1.doc](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-1.doc)
- [NIHMS402795-supplement-2.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-2.pdf)
- [NIHMS402795-supplement-3.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-3.zip)
- [Blount et al Nat 2012 Expression.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20Expression.csv/content)
- [Blount et al Nat 2012 fig 4b raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%204b%20raw.csv/content)
- [Blount et al Nat 2012 fig 4b transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%204b%20transformed.csv/content)
- [Blount et al Nat 2012 fig 4c transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%204c%20transformed.csv/content)
- [Blount et al Nat 2012 fig 5c raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%205c%20raw.csv/content)
- [Blount et al Nat 2012 fig 5c transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%205c%20transformed.csv/content)
- [Blount et al Nat 2012 fig 6a raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206a%20raw.csv/content)
- [Blount et al Nat 2012 fig 6a transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206a%20transformed.csv/content)
- [Blount et al Nat 2012 fig 6b raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206b%20raw.csv/content)
- [Blount et al Nat 2012 fig 6b transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206b%20transformed.csv/content)
- [Blount et al Nat 2012 fig 6c raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206c%20raw.csv/content)
- [Blount et al Nat 2012 fig 6c transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206c%20transformed.csv/content)
- [Blount et al Nat 2012 fig 6d raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206d%20raw.csv/content)
- [Blount et al Nat 2012 fig 6d transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%206d%20transformed.csv/content)
- [Blount et al Nat 2012 fig 7.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20fig%207.csv/content)
- [Blount et al Nat 2012 sup fig 3 raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%203%20raw.csv/content)
- [Blount et al Nat 2012 sup fig 3 transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%203%20transformed.csv/content)
- [Blount et al Nat 2012 sup fig 5 set 1 raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%205%20set%201%20raw.csv/content)
- [Blount et al Nat 2012 sup fig 5 set 1 transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%205%20set%201%20transformed.csv/content)
- [Blount et al Nat 2012 sup fig 5 set 2 raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%205%20set%202%20raw.csv/content)
- [Blount et al Nat 2012 sup fig 5 set 2 transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%205%20set%202%20transformed.csv/content)
- [Blount et al Nat 2012 sup fig 5 set 3 raw.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%205%20set%203%20raw.csv/content)
- [Blount et al Nat 2012 sup fig 5 set 3 transformed.csv](https://zenodo.org/api/records/4942009/files/Blount%20et%20al%20Nat%202012%20sup%20fig%205%20set%203%20transformed.csv/content)
- [README_for_Blount et al Nat 2012 fig 6a raw.rtf](https://zenodo.org/api/records/4942009/files/README_for_Blount%20et%20al%20Nat%202012%20fig%206a%20raw.rtf/content)
- [older.pdf](https://www.blount-lab.org/uploads/2/3/0/3/23037222/2008_pnas_blount_et_al.pdf)
- [PMC7299349.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7299349.1/PMC7299349.1.xml)
- [PMC5918244.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5918244.1/PMC5918244.1.xml)
- [PMC4718724.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4718724.1/PMC4718724.1.xml)
