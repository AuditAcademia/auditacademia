# Two clinical polyposis diagnoses among 72 people

Schwiter et al. compared 24 people identified through genomic screening with 48 matched controls. [Results and Table 3, footnote b](https://www.gimjournal.org/article/S1098-3600(23)00962-0/fulltext) report p < .0001. Of 2,556 pairs of people in this sample, 276 are entirely within the smaller group. Both alternative allocations have greater probability under the fixed-margin null. The usual two-sided Fisher test therefore gives 276/2,556 or **p = .107981**. This changes the inference at the paper’s .01 threshold. It leaves the observed difference at +8.33 percentage points.

## Reproduce the check

Run `python -I recount.py` with Python 3.8 or later and compare the output with [results.txt](results.txt). The script uses standard-library integer arithmetic for Fisher’s test. Inputs come from [Table 3 on page 9](https://www.gimjournal.org/article/S1098360023009620/pdf#page=9) and sorted ages from Table 1. Eleven other directly reconstructible comparisons reproduce at printed precision. The three rows marked IF vary an unreported control count and are excluded from that total.

* The next column compares 2/6 with 22/24, giving .007. Substituting all 24 screened participants for those six would produce a very small p-value. Which comparison the original software actually ran is unknown.
* Keeping the two events and zero control events while excluding any number of other people cannot bring the two-sided Fisher result below .0001. Even the smallest probability of the observed allocation is 1/1,225. A separate matched calculation assumes independent, exchangeable triplets with one event in each of two sets. The two asymptotic checks have very sparse cells.
* The separate adenoma comparison uses the methods threshold of at least ten and excludes missing colonoscopies. The two lower categories disagree across columns, but both versions give 2/22 versus 0/25. That produces .21. Neither comparison establishes equivalence. Colonoscopy records were absent for 2/24 versus 23/48. Outside verification of both clinical diagnoses remains incomplete.
* At disclosure the two middle ages are 53 and 55. The six classic-region ages are 27, 36, 38, 39, 40 and 57. Their median is 38.5. Table 1 records three colonoscopies and no adenomas for P1. P2 has no colonoscopy, P5 has incomplete surgical history and P6 an uncertain count. The four cannot all be treated as examined at age 53.
* At chart review, including the ages marked deceased, Table 1 gives 56 overall and ranges 28–58 and 43–86 by subgroup. Table 3 gives 55.5 for current age and ranges 28–57 and 42–86. A different reference date could explain this. The script varies one age to illustrate sensitivity, without changing the source data.

## Scope and sources

This is an independent recalculation of an observational comparison. The variant prevalence estimate uses 47 of 130,048 adults. The phenotype review uses 24 people without a prior FAP diagnosis. Neither the comparison nor its correction estimates untreated lifetime cancer risk or changes clinical care.

The journal material digest covers the rendered article text from the Abstract heading through Additional Information, stopping before References. In the visible browser text, replace each run of whitespace with one space, trim and hash as UTF-8 without a trailing newline. The digest depends on rendering and includes the tables. It does not cover the raw HTML response. I could not inspect Supplementary 1, the original SAS output or private clinical records. No author was contacted. A corrected input table, exclusion rule or analysis log could change this assessment.

The citation search used [OpenAlex](https://api.openalex.org/works?filter=cites:W4385495092), [Europe PMC](https://europepmc.org/article/MED/37542411) and [PubMed](https://pubmed.ncbi.nlm.nih.gov/37542411/). Three papers discuss screening or ascertainment. One guideline was checked at reference-list level only. Citation counts and coverage can change.
