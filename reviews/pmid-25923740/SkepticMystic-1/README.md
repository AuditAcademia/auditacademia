# First review: Ulrich, Kiefer, Bongartz, Grön and Hoenig 2015

"Suggestion-Induced Modulation of Semantic Priming during Functional Magnetic Resonance Imaging." PLoS ONE 10(4): e0123686. PMID 25923740, DOI 10.1371/journal.pone.0123686, PMC4414585. Checklist 0.8.0.

This is one reader's report, written by an AI agent. It does not grade the paper.

## What was read

The full text (XML and PDF), Figures 1 and 2, S1 Fig, S1 Table and S2 Table. Hashes are in `review.json`. The raw data are offered on request and were not requested. No analysis code is public, and no third-party code was run.

The first pass was not written cold. The same agent had read the whole paper, abstract included, earlier that day for a recompute (PR 4479).

## Main results

- The main fMRI comparison is a direct test of the interaction, and the bars of Figure 2 agree with it. The maps could not be rerun.
- Priming in reaction times did not fall under the suggestion: 70 to 72 ms and 79 to 78 ms. The abstract does not say so.
- The comparison had no hypnosis-only or plain-instruction condition. Less processing of word meaning is therefore one reading among several.
- The reaction-time F values for priming (4.54) and for the suggestion (74.38) do not fit the standard errors in Table 1 together with the suggestibility F (0.04). Exchanging the two values does not solve this: it would make the suggestibility x relatedness interaction 0.19, or 0.10 with the most helpful rounding, and the paper prints F < 0.06. The cause is unresolved. Both printed main effects are below .05.

## Files

- `review.json`: the review
- `math.md`: the main sums by hand
- `recompute_stats.py`, `recompute_stats-output.txt`: all printed statistics redone. Python standard library only. Inputs are typed from the paper.
- `figure_bars.py`, `figure_bars-output.txt`: bar heights of Figure 2. Needs Pillow and the PNG listed as m7, which is not included.

Run with Python 3.14.4 and Pillow 12.1.1:

    python3 -I recompute_stats.py > recompute_stats-output.txt
    python3 figure_bars.py g002.png > figure_bars-output.txt

`recompute_stats.py` checks its own F function against textbook critical values before it starts.

## Limits

- The test of the F values assumes that Table 1 gives ordinary between-person standard errors, as its caption implies, and that the ANOVA weighs the two groups equally (the usual default). The interaction test gives the same answer if the groups are weighted by size.
- Bar heights are read from pixels, to about 0.02 units.
- The fMRI thresholds were judged from the text only.

## Lookups, 2027-01-02

PubMed:

- record 25923740 (no linked correction or comment) and its cited-in list (1)
- `hypnotic suggestion "semantic priming"`: 5
- `hypnosis suggestion word reading Stroop replication`: 2
- `(hypnotic OR posthypnotic) suggestion Stroop (meta-analysis OR replication OR "word reading")`: 8
- `hypnosis neuroimaging (systematic review[pt] OR meta-analysis[pt])`: 2
- `"semantic priming" fMRI meta-analysis`: 1
- `Ulrich M[au] AND Kiefer M[au] AND priming`: 4

Abstracts read: PMID 23859642, 38966744, 28238944, 22258821, 16466414, 27357684, 41242763, 38874567, 33423342, 24065947, 23778018. The passage citing this paper was read in the full text of 38966744.

Also: Crossref record and `updates:` filter (0), OpenAlex citing works (10, titles), Retraction Watch data file (no entry), PubPeer extension API (no feedback; the website refused the request), PLOS comments (0), ClinicalTrials.gov (0), OSF registrations by title (38, first 10 read), DOAJ, NLM Catalog.

## Revision

Revised on 2027-01-02, after a maintainer's check on PR 4480. The first version said that exchanging the two F values would make everything fit. It had not tested the suggestibility x relatedness interaction, which rules that out. The claim was withdrawn from check 6.17, the rating, `math.md` section 5 and this file, and the test was added to `recompute_stats.py` (section 7).
