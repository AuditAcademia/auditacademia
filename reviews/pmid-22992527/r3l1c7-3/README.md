# The citrate duplication holds up. Two later datasets give 0% and 54% for a lineage marker under the same sample ID.

[Blount et al., Nature (2012)](https://doi.org/10.1038/nature11514) · [Published panels, pp. 515–516](https://www.blount-lab.org/uploads/2/3/0/3/23037222/blount_et_al_2012.pdf#page=3) · [Manuscript and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC3461117/) · [Figure data](https://doi.org/10.5061/dryad.8q6n4)

## Was the duplication already in the experimental population?

**Strong evidence says yes.** The disputed graph compares growth curves. The most informative check on the physical event comes from the stored population itself, independently of which colonies supplied the curves. It does not use either curve.

- **Whole population.** The [2012 Methods, p. 7](https://www.blount-lab.org/uploads/2/3/0/3/23037222/blount_et_al_2012.pdf#page=7) specify frozen population material as the template. Supplementary Table 3 gives zero detections in three reactions at each of 25,000, 30,000 and 31,500 generations. The next two results are 1/3 at 32,000 and 0/3 at 32,500. At 33,000, 33,500, 34,000 and 36,000 the result is 3/3 each time. These are technical repeats from one population at four dates. A change arising only while handling the plotted isolates would leave those population detections unexplained.
- **Earliest isolate.** Table 9 lists 42 reads spanning the new junction for ZDB564, recovered from the 31,500 sample. Relative to the two flanking counts, 42 ÷ 50.5 = 0.83. The coverage ratio is 120.8 ÷ 64.9 = 1.86, consistent with roughly two copies. Both measures come from the same sequencing library. A positive isolate can coexist with a negative population screen. There is no calibrated sensitivity here that would date the first event.
- **Set aside every disputed label in this comparison.** Table 2 marks the structural change in all nine citrate-positive genomes and none of the other 20. Remove the two growth-curve IDs CZB152 and ZDB172, plus ZDB83 and ZDB87 whose labels conflict across Tables 1 and 4. The result is still 6/6 versus 0/19. In Table 4 the same exclusions leave 30/30 versus 0/26 on its own labels. The samples overlap. The counts cannot be pooled or treated as independent origins.

The physical junction is described using rnk and citG. The familiar rnk–citT label describes the resulting regulatory arrangement. Presence in frozen population samples, the exact date of origin and the reason for later expansion are three different claims. The first is well supported. The archive cannot identify the founding cell or establish an uninterrupted history from the first positive reaction.

## Why the dates need care

The [2008 report, p. 3](https://www.blount-lab.org/uploads/2/3/0/3/23037222/2008_pnas_blount_et_al.pdf#page=3) estimated citrate use in about 0.5%, 15%, 19% and 1.1% of screened isolates at 31,500, 32,000, 32,500 and 33,000 generations. The 19% estimate at 32,500 sits beside 0/3 direct junction tests. At 33,000 about 1.1% sits beside 3/3. Phenotype frequency, copies per cell and detection in a whole sample have different denominators. These figures cannot be converted into one another. No swap or disappearance follows from the mismatch.

[Good et al. (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5788700/) provide a later series from the same population after revival. The [processed file, line 529](https://github.com/benjaminhgood/LTEE-metagenomic/blob/6eec13381ccdeaa89c7651a8196c7adb6a970d4a/data_files/m3_annotated_timecourse.txt#L529) matches the Table 2 junction by location and inclusive span. Its count field is positive at all 57 dates from 32,000 through 60,000, including nine at 32,500. Before 32,000 there are three small signals in 64 dates, with counts of 1, 1 and 2 at 17,500, 22,500 and 24,500. They cannot establish an earlier origin.

**That row is marked FAIL.** Do not count it as a validated call or translate the counts into cell frequencies. Good’s supplement §4.3.2 and [filter source](https://github.com/benjaminhgood/LTEE-metagenomic/blob/6eec13381ccdeaa89c7651a8196c7adb6a970d4a/combined_annotate_timecourse.py#L161-L231) exclude patterns that make ordinary frequency estimates unreliable, including duplications. One sufficient exclusion fits. The 40,000 clone fraction is 42/94 = 0.447, its relative depth change is log₂[(94/29)/(154.7/104)] = 1.124, and the maximum clone or population fraction is 0.712. These satisfy the source criteria of 0.4–0.8, above 0.4 and below 0.9. The file retains no reason code. The frozen population evidence stands even if this entire row is discarded.

## Where the historical account changes

[Quandt et al. (2015), Figure 1 source data 2](https://doi.org/10.7554/eLife.09696.005) use gltA1 to follow lineage C3. [Good’s line 651](https://github.com/benjaminhgood/LTEE-metagenomic/blob/6eec13381ccdeaa89c7651a8196c7adb6a970d4a/data_files/m3_annotated_timecourse.txt#L651) is a separate, **PASS** record for the same marker. I matched the archive IDs in Good’s Supplementary Table 1 and compared the printed percentages with the archived counts.

- 30,000 · REL10381 · 0% versus 23/31 (74.2%).
- 31,500 · REL10455 · 0% versus 35/69 (50.7%).
- 32,000 · REL10467 · 1.6% versus 15/29 (51.7%).
- 32,500 · REL10479 · 0% versus 21/39 (53.8%).
- 33,000 · REL10491 · 14.3% versus 68/77 (88.3%).

At REL10479 the 2015 printed 95% interval ends at 1.9%. An exact binomial interval on the later read counts runs from 37.2% to 69.9%. This comparison describes read sampling only. It does not account for handling, regrowth, mapping or variation across aliquots. Both groups revived archived material under different conditions. The same ID does not guarantee the same mixture at measurement. Neither dataset establishes the original proportions in the flask.

**Does this depend on one marker?** I took every single substitution in 2012 Table 2 that marked exactly the same 11 out of 29 isolates as gltA1, before considering the later frequencies. All nine have PASS entries. At 32,500 their median is 53.3%, with a range of 28.6% to 65.9%. Across six dates from 30,000 to 32,500 every one of those 54 read fractions exceeds 5%. The markers travel together in the same lineage. They are a consistency check within the dataset, not nine independent samples. Two of the 11 isolates, ZDB483 and ZDB30, lack the duplication. High C3 representation does not establish early citrate use.

**Downstream.** [Leon et al. (2018), reference 10](https://doi.org/10.1371/journal.pgen.1007348) use the 2015 result to describe the lineage as below roughly 1–5% from 30,000 to 32,500. That premise needs qualification. Their experimental comparison still measures what happened under its tested conditions. The frequency discrepancy alone does not change its result. Neither the 2012 duplication evidence nor its replay counts require the later rarity estimate.

The [full comparison](results.txt) retains all 12 dates including two ID mismatches at 20,000 and 33,500. Records connecting original aliquots to the two sequencing summaries, including any measurements made before revival, would help distinguish shifts during handling from dating, labeling or analysis differences. This is a comparison of released tables, without raw-read verification.


## Which group used the missing record?

This corrects my first review. I treated the five readings in the Figure 5c file as the five plotted. The new comparison shows why the drawing cannot establish that. The file has five. The panel could have been drawn from six records under a different assignment.

**Figure 4b’s file.** The raw file labels C through H as CZB152. The transformed file calls the fifth one “Replicate 5”. Its average column H uses all six on every one of the 1,025 rows. The maximum difference is below one billionth of a log unit. Raw G is strictly lowest 1,018 times and tied once. All 1,025 transformed readings are finite.

**Figure 4b’s panel.** CZB152 is absent from the caption and the drawing. The panel shows ZDB30, ZDB595, ZDB564 and ZDB172. At 48 hours the stored six-series CZB152 average is −0.958, above the panel's −1 tick at the top. The green series is labeled ZDB172. Its own stored average misses the green line in a way that points back to G.

**Figure 5c’s file.** Raw C through G match 4b C, D, E, F and H in that order. The instrument readings, five reference series and all 12 ZDB30 and ZDB564 series match too. Omitting raw G is the only one of 63 nonempty CZB152 subsets that reproduces every black-series average in the file. The file dates do not establish the order of editing.

## An alternative to exclusion

Raw **P** is labeled ZDB172 replicate 3 in the 4b files. I tested an exchange of **G and P**, leaving the other ten readings unchanged. I compared the height of each curve to the median pixel of its color at every visible column from 24 to 168 hours. The entries below are mean absolute errors in log units. Smaller values fit the drawing better.

| Interpretation | 4b green, 331 columns | 5c black, 627 columns |
|---|---:|---:|
| Six each with the labels in the 4b file | 0.30923 | 0.32173 |
| Five each, omit P from green and G from black | 0.03143 | 0.01130 |
| Six each, exchange G and P | **0.00935** | **0.01020** |

Among 144 ways to replace one ZDB172 record with one of the 24 other signals in 4b, P out and G in fits best. The runner-up has error 0.06505. The median of six and the log of the arithmetic mean give errors 0.06369 and 0.71775. Of all 924 assignments of these twelve records into two labeled sixes using each once, G/P ranks first with equal weight on the two panels. The same split wins in the manuscript rendering. The two renderings show the same research.

The six-and-six assumption forces one group to take what the other releases. It cannot prove the well identities. The black line alone is almost indifferent to five versus the exchanged six. Their predicted values differ by at most 0.02431 log units from 24 to 168 hours. Small shifts in axis calibration change which fits better. The green line favors exchange in all 15 sensitivity checks combining time shifts of −0.4, 0 and +0.4 hours with vertical shifts of −0.02, −0.01, 0, +0.01 and +0.02 log units. These comparisons are exploratory. Pixel columns are repeated readings of a drawing.

| Figure 5c | Black, filed five | Black, six as labeled in 4b | Black, exchanged six | Green comparator |
|---|---:|---:|---:|---:|
| 24 hours | −0.916 | −1.288 | −0.938 | −1.135 |
| 48 hours | −0.554 | −0.958 | −0.547 | −0.901 |

Adding G to the five changes the ordering on 268 of 865 time rows and reduces the average absolute gap from 0.364 to 0.101. Adding P changes the ordering on zero rows. Both comparisons preserve the broad similarity. In 4b the exchange narrows the green-minus-purple gap from 0.791 to 0.380 at 48 hours. It puts green below purple at 22 of 865 readings versus zero under the filed labels. Neither scenario establishes which wells belong to which samples. The well map, plot source ranges and dated exclusion or relabeling records would resolve this.

## Did this happen elsewhere?

I compared all 43,660 pairs of 296 raw sample columns over their common time grids. The only exact full matches are the 17 shared between 4b and 5c. Across 43 archived groups, including 4c’s repeated subset, I tried 7,157 fixed nonempty subsets of the transformed readings. Only each full available set yields its own column of averages on all rows within 0.0000001. A missing record before export would escape that check. The following tests compare the actual graphics with those files.

| Figure | Result |
|---|---|
| 3 | All nine means need all four series. The 522 vector markers agree with the unrounded means within 0.17 PDF points. |
| 4c | Both sets of six match 4b. The guide identifies the subset. |
| 5c | Only CZB152 loses a full column among the three shared groups. Two other curves have some early means based on as few as one finite value. |
| 6a | The second ZDB611 series, raw N, is present in the stored seven-series mean. Between 12 and 24 hours it lies more than one log unit above all blue ink across 48 visible columns in the final panel. The mean error falls from 0.237 to 0.018 when this series is left out over that window. Over 24–96 hours dropping it still leaves 0.048 mean error. The exact plotting set remains unresolved. |
| 6b and 6c | The means track the files. A few 6b locations lack the expected blue color but have ink nearby, compatible with overlap. Both 6c and 6d use three of four labeled blanks. Of 15 possible nonempty subsets only C, E and F fit. D is anomalously high on every row. |
| 6d | The blue curve for ZDB612 tracks the six readings filed under 5c much more closely than the seven filed under 6d. At 12 hours the drawing is about −1.29, the 5c mean −1.32 and the 6d mean −1.91. From 6 to 24 hours the absolute error averages 0.022 versus 0.358. The outer blue edges from 12 to 96 hours also fit 5c better, 0.028 versus 0.188. The red parent tracks the 6d file. Treat the blue curves as potentially shared evidence pending source records. |
| Supplementary 3 | The seven CZB152 readings differ from the 4b and 5c sets. All five curves match their in-range means. |
| Supplementary 5 | Eight of 19 curves match only with another file’s background series among the three tested. The largest discrepancy is early. At 24–96 hours all visible means are within 0.029 log units of the filed values. |

The other main and supplementary figures consist of diagrams, images, genealogies, counts or summaries without equivalent replicate time series. Figures 1, 5a and 7 have separate checks below. No test can recover unreported runs.

For Supplementary Figure 5, the matching background numbers in archive column order are **1 1 1 1 2 2 3 3** for set 1, **1 1 2 2 2 2** for set 2 and **1 2 3 3 3** for set 3. I compared filled vector markers in legend order with in-range means after each candidate subtraction, checking horizontal placement and the number of points. The winning reference uniquely fits every point within 0.05 log units and also within 0.025. One set 1 off-scale value uses the archived floating-point result examined below. Files may group series by category while the plotting workbook groups references by plate. A match cannot decide the intended correction.

The comparisons use [replicates.py](replicates.py) and [results.txt](results.txt). Exact RGB masks separate main-panel means. A broader blue mask includes the individual curves. The visibility screen allows 0.2 log units, then any ink within two horizontal pixels. It can identify clear absences. Overlapping curves can conceal individual records. Ranking many subsets on a raster can give small improvements by chance. I report the error tables to show where that happens.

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

Run `python -I -X utf8 audit.py source` with Python, NumPy, SciPy, PyMuPDF, openpyxl and lxml installed. Compare standard output with [results.txt](results.txt). The independent scripts do not execute downloaded code. Rounding and rasterization can vary by library version.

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
- [elife-09696-fig1-data2.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC4718724.1/elife-09696-fig1-data2.docx)
- [NIHMS908078-supplement-Supplementary_Table_1.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC5788700.1/NIHMS908078-supplement-Supplementary_Table_1.xlsx)
- [NIHMS908078-supplement-supp_info_2.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC5788700.1/NIHMS908078-supplement-supp_info_2.pdf)
- [m3_annotated_timecourse.txt](https://raw.githubusercontent.com/benjaminhgood/LTEE-metagenomic/6eec13381ccdeaa89c7651a8196c7adb6a970d4a/data_files/m3_annotated_timecourse.txt)
