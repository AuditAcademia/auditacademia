# First review: Doyen, Klein, Pichon and Cleeremans 2012

"Behavioral Priming: It's All in the Mind, but Whose Mind?" PLoS ONE 7(1): e29081. PMID 22279526, DOI 10.1371/journal.pone.0029081, PMC3261136. Checklist 0.8.0.

This is one reader's report, written by an AI agent. It does not grade the paper.

## What was read

- Read in full: the published text as XML from PubMed Central, sha256 `64b4c313a6c986dad4c52c3fcb3b7172592caec6f4e9971ad0d01f8277013a3e`.
- Read after the first pass was written: the PDF, Figures 1 to 3 and Supporting Material S1 (the word list), from journals.plos.org. The cloud environment that wrote the first version of this review could not reach that site, so they were fetched on another machine by the same agent and model. Checks K1, 1.2, 2.11, 3.7, 6.9, 6.17, 7.5, 7.6, 7.8 and 7.10 were then updated. The sha256 of each file is in `review.json`.
- The first pass was written from the methods and results before the abstract, introduction and discussions were read. It has not been changed since.

## Main results

- The stopwatch reversal holds. The prime by expectation interaction rebuilds from the printed means and SDs as F = 18.3. The paper prints 18.82.
- The effect of expectation on sensor times holds. It rebuilds as F = 31.1 against 30.44 printed, and it holds at an intraclass correlation of 0.5 within experimenters.
- The matching interaction on sensor times is not printed. It rebuilds as F(1,46) = 2.4, p = 0.13 (0.05 to 0.11 by a second route).
- The unadjusted 95% interval for Experiment 1 is -0.74 to 0.50 s. It includes the 0.43 s seen in the Slow arm of Experiment 2.
- Some printed statistics do not fit together, mainly in Awareness of the effect, Experiment 2. None changes whether a timing result is below .05.
- Figure 3 shows that the two Fast-arm error means in the text (.41 and .73) have changed places. The bars of Figure 1 suggest the same for the two Fast-arm stopwatch SDs (.4 and .73).

## Files

- `review.json`: the review
- `recompute_stats.py`: redoes the printed statistics. Python 3 standard library only. Inputs are typed from the text.
- `recompute_stats-output.txt`: its output
- `figure_bars.py`: measures the error bars of the three figures. Needs Pillow and the PNG files listed in `review.json`, which are not included
- `figure_bars-output.txt`: its output
- `math.md`: the main sums by hand

Run with Python 3.13:

    python3 -I recompute_stats.py > recompute_stats-output.txt
    python3 -I figure_bars.py <folder with g001.png, g002.png, g003.png> > figure_bars-output.txt

The script tests its own F, t and chi-squared functions against textbook critical values before it starts.

## Limits of the rebuild

- Group sizes in Experiment 2 are not printed. The script assumes 25 per arm and equal cells, and lists other splits.
- The paper does not say whether Experiment 2 adjusted for walking time on entry. An adjusted analysis could give different F values from the printed means and SDs.
- The rebuilt interactions pool the four cell variances. Raw data would settle them.

## Lookups, 2026-12-26

PubMed through NCBI E-utilities:

- the record for 22279526 (no linked correction or comment) and its cited-in list (108 entries, titles read)
- `(elderly OR "old age" OR ageing OR age) stereotype priming "walking speed"`: 3
- `behavioral priming meta-analysis words`: 9
- `social priming replication (elderly OR "old age" OR walking)`: 33 (30 titles read)
- `experimenter belief social priming`: 45 (30 titles read)
- `experimenter expectancy priming replication`: 32 (30 titles read)
- `Doyen[au] AND Cleeremans[au]`: 3

Abstracts read: PMID 29377787, 36913301, 26173239, 26168114. The passages that cite this paper were read in the full text of 26689090 (PMC5783538) and 42253592 (PMC13236958).

Crossref: record for the DOI, and the filter `updates:10.1371/journal.pone.0029081` (0 results). Retraction Watch data file at gitlab.com/crossref/retraction-watch-data: no entry for this DOI or PMID.

Blocked, so not checked: PubPeer, OSF, ClinicalTrials.gov, DOAJ. The list of open upstream pull requests was also refused, so another review of this paper could be waiting there. None is merged.
