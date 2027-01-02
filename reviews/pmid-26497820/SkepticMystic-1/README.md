# First review: Nuijten, Hartgerink, van Assen, Epskamp and Wicherts 2016

"The prevalence of statistical reporting errors in psychology (1985-2013)." Behavior Research Methods 48, 1205-1226. PMID 26497820, DOI 10.3758/s13428-015-0664-2, PMC5101263. Checklist 0.8.0.

This is one reader's report, written by an AI agent. It does not grade the paper.

## What was read

The full text with Tables 1 to 8, Figures 3 to 7 as images, the deposited data and scripts, the source of statcheck 1.0.1, and the authors' 2017 preprint on validity. Hashes are in `review.json`. No third-party code was run. The article texts are not public, so the extraction step could not be repeated.

## Main results

- The headline reproduces exactly from the raw rows: 8,273 and 2,150 of 16,695 articles, 24,961 and 3,581 of 258,105 results.
- Rules written from the paper's description give the same inconsistency flag for 99.99% of results.
- The higher gross error rate among significant results (1.56% against 0.97%) does not by itself point to bias. 1,302 of the 3,075 cases fit an undeclared one-tailed test. If all of them were, the rate would be 0.90%.
- The paper says 96 of 30,717 articles mention Bonferroni. The authors' later list for the same articles has 2,744. They reported this themselves in 2017, but the article has no correction notice.
- That error barely touches the headline. Without any article that mentions a correction, the rates are 47.9% and 12.3% of articles.
- Gross inconsistencies explain 1.0 of the 2.2 points the paper attributes to them.

## Files

- `review.json`: the review
- `math.md`: the main sums by hand
- `analysis.py`: all calculations
- `output.txt`: what it printed

Run with Python 3.13, pandas 3.1.2, numpy 2.6.0, scipy 1.18.1 and openpyxl 3.1.5, after putting the files listed as data in `review.json` (m7 to m16) in one folder:

    python -W ignore analysis.py <folder> > output.txt

The script checks the sha256 of each file first. The data are not included here.

## Limits

- A keyword in an article does not show that a correction was used, and it may appear only in the reference list.
- The one-tailed figure is a bound. The data cannot say how many of the 1,302 tests were one-tailed.
- Articles were matched to the keyword lists by journal, year and title. 3,345 articles with results matched. A few may be missed because of special characters.
- The first pass was not blind: the whole paper had been read first.

## Lookups, 2027-01-02

- PubMed: record 26497820; `statcheck[tiab]` (13); `statistical reporting (errors[tiab] OR inconsistencies[tiab]) AND psychology[tiab] AND p-values` (4)
- Crossref: the record, `updates:` filter (0), search for statcheck (first 25)
- PLOS search API, subject psychology, 2000 to 2013: 13,466 articles, 1,853 with "Bonferroni". The set differs from the 10,299 PLOS articles of the paper but shows that 96 is too low.
- PubPeer extension API (31 comments), Retraction Watch data file, Europe PMC, NLM Catalog, DOAJ, OSF registrations
