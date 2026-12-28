# Two metabolite plots have crossed labels. The PEP decrease holds.

Allosteric regulation of pyruvate kinase enables efficient and robust gluconeogenesis by preventing metabolic conflicts and carbon overflow
[PMID 39873491](https://pubmed.ncbi.nlm.nih.gov/39873491/)

## Why the panel assignment is testable

The final paper labels panel E as PEP and G as BPG on page 10. The cited version 2 workbook has a sheet called Supplementary Table 1. The same values appear in Table S3 in the supplement. The names differ but the 1,188 readings agree to the displayed precision.

For each of the six bar panels, compare the three printed P values against all 66 rows. Independently measure six bar heights from the original embedded figure using its ticks, and compare the heatmap colors to the printed scale. Row 16 fits panel G. Row 25 fits panel E. The heatmaps retain the correct assignments.

The Figure 4 comparisons use independent biological triplets. Pooled and Welch t tests are two-sided. The pooled intervals are nominal. Holm over the 18 displayed comparisons is a sensitivity analysis. The original family is unknown. The supplement script matches each displayed row to the nearest standardized profile before comparing linkage trees.

## What a ratio of two fractions means

Write T = forward + reverse and D = forward − reverse. Page 12 models D/T. The ratio of two D values equals the ratio of their fractions times the ratio of their T values. Without the latter, 54/6 is a comparison of fractions. The four magnitudes printed on page 11 differ from the least negative optimized values in columns H and R of the corresponding CSVs. The input tables also specify 40% ATP half-ranges, compared with 100% in the Methods. This audit checks the delivered outputs directly. It does not infer which undocumented run, if any, generated them.

## Software and reuse

The article identifies MAVEN. A separate software test addresses the public source lineage. Matching an isolated computation or an output from a later build does not establish the authors’ workflow. A comparison involving different sample lists cannot replace the original triplicate analysis.

The three citing passages checked are She et al. in mBio (ref. 34), Zhou et al. (ref. 19) and Li et al. (ref. 22). The first shares authors with the study. None supplies an independent numerical check on the disputed values.

Use the entire unmodified ZIP from Figshare under the local name study.zip. The scripts read selected data directly and never execute the enclosed code. Small differences in rendered heights can depend on library versions.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [source/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11834443.1/PMC11834443.1.pdf)
- [source/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11834443.1/PMC11834443.1.xml)
- [source/supp.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11834443.1/msystems.01131-24-s0001.pdf)
- [source/study.zip](https://ndownloader.figshare.com/files/51221831)
- [source/figshare.json](https://api.figshare.com/v2/articles/27328287/versions/2)
- [source/PMC11980595.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11980595.1/PMC11980595.1.xml)
- [source/PMC12663938.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12663938.1/PMC12663938.1.xml)
- [source/PMC13040304.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13040304.1/PMC13040304.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1.

```sh
python -I audit.py source
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
