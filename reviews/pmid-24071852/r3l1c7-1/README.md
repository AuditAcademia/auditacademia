# What happens to three copies in a four-copy tumor?

In [Zack et al. (2013)](https://doi.org/10.1038/ng.2760), a mixture of tumor and normal DNA is supposed to yield the tumor’s copy ratio after correction. At half purity and average tumor ploidy four, three copies should give **3/4**. The last printed equation on PDF page 9 gives **7/6**. It puts the loss on the gain side of one.

The later [NCI PanCanAtlas release](https://gdc.cancer.gov/about-data/publications/pancan-aneuploidy) makes it possible to test the output. Two independent calculations agree. Among 1,428,207 segments above the inferred minimum where the expressions differ, **every output matches the corrected expression**. None matches the printed one. The earlier implementation remains unknown.

## Start with the evidence

| Question | How to check |
|---|---|
| Can the printed correction reverse a sign? Can a proposed swap have probability 1.4 or −0.2? | [Exact arithmetic and assumptions](math/equations.md) and [test cases](math/equation_checks.txt) |
| What did the later release do? | [Numerical comparison](downstream/release.json), [independent cross-check](gdc_parallel/later_isar_summary.json) and [archived R names](downstream/vegan.csv) |
| How many tumors doubled? Which heatmap rows and edges are drawn? | [Reading the figures](figures/README.md) and [per-lineage counts](figures/results/figure1a_lineages.csv) |
| Which thresholds, annotations and test families fit? | [Table methods](tables/TABLE_METHODS.md), [pair counts](tables/table_results/pair_counts.csv), [enrichment alternatives](tables/table_results/node_tails.csv) and [Figure S2e comparison](tables/table_results/supp_fig2e.csv) |
| Does overlap survive a stricter rule? | [Thresholds](overlap/outputs/thresholds.csv), [simulations](overlap/outputs/overlap.json) and [one lineage removed at a time](overlap/outputs/leave_one_lineage_out.csv) |

## Reproduce all checks

Use an empty folder called `inputs`. The URLs and SHA-256 values for all 16 inputs are under `materials` in [review.json](review.json). No source files, individual sample keys or third-party code are redistributed. The scripts read local files. They do not fetch data or execute the study software.

1. Save the publisher’s [10-page article](https://www.nature.com/articles/ng.2760.pdf) as `pan-cancer.pdf`. From [the article page](https://www.nature.com/articles/ng.2760#supplementary-information), include the note, figures and four tables with original filenames ending in MOESM68 through MOESM73 and their extensions. An added `pancancer-` prefix works. Preserve the two .xls files exactly as supplied even though their contents use OOXML.
2. Include [hg19 cytobands](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz) as `cytoBand.txt.gz`. Preserve the compressed files for [CRAN vegan](https://cran.r-project.org/src/contrib/Archive/vegan/) versions 2.0-6 to 2.0-10 with their original names. The scanner reads archive members as text without installing them.
3. Save the GDC [original segmentation](https://api.gdc.cancer.gov/data/00a32f7a-c85f-4f86-850d-be53973cbc4d), [ISAR release](https://api.gdc.cancer.gov/data/74abec30-668d-45ef-b1e3-ff49e8f132c7) and [purity/ploidy calls](https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5) as `input.seg`, `isar.seg` and `absolute.tsv` in that folder.
4. Use Python 3.10 with PyMuPDF 1.25.1, openpyxl 3.1.5, NumPy 1.26.4 and pandas 2.2.3. From the review folder run the command below. The checker compares outputs in a temporary folder after checking all input hashes. It normalizes newlines and permits absolute differences below 10⁻¹² in JSON floats. A warning about unsupported Excel extensions can appear. No workbook is saved.

~~~sh
python -I -B -X utf8 verify.py inputs
~~~

To run only the small arithmetic checks, use `python -I math/check_equations.py`. For an independent standard-library check of the later release, use `python -I gdc_parallel/check_later_isar.py inputs/input.seg inputs/isar.seg inputs/absolute.tsv`.

## The later release

Join on full sample identifier, chromosome, start, end and probe count. Every one of the 1,619,208 released segments matches a single input. Convert the log₂ measurements to ratios. Let α be purity, τ tumor ploidy and R the raw ratio. With D = ατ + 2(1−α), compare

- Corrected ratio = [D × R − 2(1−α)] / (ατ)
- Printed ratio = R / α − 2(1−α) / (ατ)

The repeated minimum in the output gives a ratio of 0.00005. Use this empirical floor for **both** candidates before converting back to log₂. This is a fitted convention. The 2013 text does not specify it. Of the 107,957 segments at the floor, 107,939 have nonpositive predictions from the corrected expression and 18 have small positive ones. On the 1,498,032 segments above it, the corrected expression works directly.

| Segments with estimates | Count |
|---|---:|
| Corrected matches within 10⁻⁷ log₂ units | 1,605,989 |
| Printed matches, both candidates floored | 94,675 |
| Printed matches above floor, algebraic identity | 69,825 |
| Printed mismatches | 1,441,489 |

The standard-library implementation partitions the ties in the other order by testing identity first. Its 76,060 identity cases and 88,440 remaining floor ties yield the same 164,500 matches. The 13,219 segments from 143 samples without estimates were unchanged. The comparison verifies the published transformation numerically. Equivalent implementations are possible.

The direction check uses a margin on **both** sides of one. At 0.10, 48,648 released ratios below 0.90 would exceed 1.10 under the printed expression. Another 2,113 would move the other way. The thresholds are illustrative. Segments within a specimen are dependent and these contrasts do not estimate the number of GISTIC peaks, tumors or clinical outcomes affected.

[Berger et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5959730/) name ISAR and cite Zack. [McClure et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9973382/) identify the GDC segment file by name. A method citation and a filename establish different levels of reuse. Neither identifies the exact program run in 2013.

## Spatial overlap

S3 gives 95% wide intervals in row 4. Use each lineage sheet once and the two main pooled sheets for comparison. Ignore the second annotated pooled amplification list. Count a lineage interval once if a **different** lineage has a same-direction, same-chromosome interval intersecting it. Coordinates are closed and one-based. Reciprocal overlap divides the shared length by the larger of the two lengths. The paper uses intersection. The other cutoffs are reviewer sensitivity tests.

The 272 intervals with no pooled intersection admit a cover by 229 points. Within each chromosome and direction, repeatedly take the smallest right endpoint and cover every interval containing it. Merging connected chains gives 227 groups. The difference illustrates why a definition of a distinct unmatched peak matters.

Split each hg19 chromosome at the end of the last p band. Of the 770 intervals, 59 cross the split, eight cannot fit on either arm and six span the chromosome. The stated rule needs an exception on the supplied boundaries. Keep crossers in place or omit them. For the remainder draw uniformly among all valid integer starts on the original arm, independently preserving length, lineage, chromosome and direction. Both treatments share draws. Count the observed placements separately and cross-check with a second calculation. The 100,000 draws use NumPy PCG64 seed 27602013.

| Criterion | Crossing intervals | Observed | Null mean | Largest draw |
|---|---|---:|---:|---:|
| Any intersection | Fixed | 650/770 | 500.77 | 548 |
| Any intersection | Omitted | 561/711 | 379.95 | 432 |
| Half of each interval | Fixed | 343/770 | 124.73 | 165 |
| Half of each interval | Omitted | 298/711 | 77.57 | 118 |

Each upper-tail add-one estimate is 1/100,001. These are four related comparisons. The null does not preserve regional variation in marker density, breakpoint susceptibility or gene density. A shared location need not imply a shared target, a causal mutation or a common initiating mechanism. The position shuffles are separate from the disputed chromosome-swap acceptance rule.

## What would resolve the historical questions?

A dated run manifest, paired input and output before GISTIC, the swap rule and final per-sample deviations, the full adjusted test families and the original gene labels would distinguish publication errors from changes to results. A matching frequency, display or annotation rule discovered after inspecting the data is a candidate explanation. The evidence does not establish intent or patient harm.
