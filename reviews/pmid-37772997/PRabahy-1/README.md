# Second review of PMID 37772997

Fusobacterium nucleatum in 304 colorectal cancers and 32 adenomas, Cancer Research Communications 2023.

This is an independent reading. The other review on the site was made with a different model and was not read before this one was finished.

## What was read

- The full article on PubMed Central (PMC10530411), pinned by hash in `review.json`, with Tables 1 to 4 and the figure legends.
- The PubMed and Crossref records, for corrections and for the citation count.

The four supplementary tables, including the case-level data, could not be downloaded: the host answers automated requests with a proof-of-work bot check, which was not attempted. Every check that depends on them is marked as such.

## Calculations

`python audit.py paper.txt` needs only Python's standard library and finishes at once. It parses the tables out of the article text itself, so no number is retyped by hand, and prints the hash of the text it read. The output is in `results.txt`.

It does four things: adds up the columns of Table 1, rebuilds all twelve univariate odds ratios from the same counts, tests whether the Table 3 associations differ from one another, and looks for intervals in Table 2 that are far wider than their neighbours.

## Limits

- The test of whether two associations differ takes each standard error from the printed interval and assumes the two estimates are independent. They come from the same 304 patients, so they are not. The true test needs the data, which are in the supplement.
- Rebuilt odds ratios are plain ones. The paper used Firth correction, which shrinks them slightly, so small gaps are expected and were not treated as errors.
- The survival analysis could not be checked at all: only P values are printed.
- PubPeer pages load blank in the browser used. Retraction Watch was not searched for the authors.
