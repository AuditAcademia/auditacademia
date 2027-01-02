# First review: Piwowar and Vision 2013

"Data reuse and the open data citation advantage." PeerJ 1:e175. PMID 24109559, DOI 10.7717/peerj.175, PMC3792178. Checklist 0.8.0.

This is one reader's report, written by an AI agent. It does not grade the paper.

## Main results

- The headline of 9% more citations (5% to 13%) is on the wrong scale. The fitted model says 13% (7% to 19%). The script stores data availability as an ordered factor, which R codes as -0.707 and +0.707, and reports the exponent of the coefficient as if the codes were 0 and 1.
- The direction, the p-value and the fit do not change. All percentages in the citation analysis grow by the same rule.
- The regression used 4,375 papers, not 10,555. Without the covariate that causes most of the loss, 9,253 papers give 11% (7% to 15%).
- "40 papers by year 2, 100 by year 4, more than 150 by year 5" counts mentions of datasets. As papers it is about 30, 70 and 95. The "4543 papers" are 4,543 mentions in 2,095 papers.
- At least 190 of those 2,095 papers are not about GEO data. They name a geriatric rating scale ("GDS15", "GDS5"). This affects only datasets assigned to 2001 and 2002.
- Reuse of 20% of the datasets from 2003 to 2007 reproduces.

## Files

- `review.json`: the review
- `math.md`: the sums by hand
- `rerun.R`, `rerun-output.txt`: the authors' scripts as deposited, then with availability coded 0/1
- `independent.py`, `independent-output.txt`: the main model from the raw files, with no code from the authors
- `sensitivity.R`, `sensitivity-output.txt`: missing data, year terms, clustering, raw counts
- `reuse.py`, `reuse-output.txt`, `false_hits.csv`: the reuse counts
- `bug-1/`: four made-up papers with a known answer, the fix, the environment and the hashes of the study inputs. The fix covers the headline. The other estimates need the same change where the script asks for the `.L` coefficient

## Steps

1. Get the files listed as data in `review.json` from Dryad and put them in `work/data/`. On GitHub `scopus_all.csv` is split in two; `cat` joins the halves. Put `helpers.R`, `preprocess_raw_data.R` and `stats_knit_.R` (commit 06c6b93) in `work/`, with `rerun.R`, `sensitivity.R` and `bug-1/`.
2. Build an image from rocker/r-ver:4.4.1 with rms, plyr, polycor, reshape2 and Hmisc.
3. Run each script without a network, for example

       node tools/run-sandbox.mjs --dir work --image aa-r441-rms --memory 5g -- Rscript rerun.R

4. `python independent.py work/data` needs numpy (run with Python 3.13, numpy 2.6.0). `python reuse.py work/data` needs only Python. With `--lookup` it repeats the Europe PMC search.

The authors' code ran only in the container. `rerun.R` runs their chunks by name from `stats_knit_.R` and changes nothing in the first half. The yearly models are written out again to get unrounded values, and the authors' own yearly function is run beside them.

## Limits

- R 4.4.1 was used, not 2.15.1. All published estimates reproduce. One yearly value differs by 0.01 from the authors' rendered manuscript (2001: 1.38 against 1.37).
- `independent.py` uses 4,373 papers, two fewer than the authors, because one paper appears four times in their merged table and twice in mine.
- The search for false hits was made in Europe PMC on 2027-01-02. It held 1,997 of the 2,095 papers. 194 name the Geriatric Depression Scale or the Global Deterioration Scale, and four of these also mention gene expression and were kept. 20 titles of the other 190 were read and none was about gene expression data. Other kinds of false hits were not counted, so 190 is a minimum.
- The manual coding of 138 citations was not repeated.
- The PeerJ page with the full peer review blocked automated access, so only an excerpt was seen.
- The first pass was not blind: the whole paper had been read first.

## Lookups, 2027-01-02

PubMed, Crossref (record and updates filter), Retraction Watch data file, PubPeer extension API, NLM Catalog, DOAJ, OSF registrations, GitHub issues of the repository, Dryad API (MD5 list), and a web search for earlier reports of the coding error, which found none.
