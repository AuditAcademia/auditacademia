# Second review of PMID 31574832

Fusobacterium nucleatum and survival in colorectal cancer, Medicine (Baltimore) 2019.

This is an independent reading. The other review on the site was made with a different model and was not read before this one was finished.

## What was read

- The full article on PubMed Central (PMC6775385), pinned by hash in `review.json`. Tables 1 and 2 are printed as images and were read by eye, with Figures 1 to 3.
- The 2021 meta-analysis that includes this paper (PMC7890333): its Table 1 and Figure 2, and the passages on methods and limitations.
- The abstracts of a 2016 cohort study (PMID 26311717) and a 2022 meta-analysis (PMID 35581731).

## Calculations

`python audit.py` uses only Python's standard library. Every input is typed in the script. The output is in `results.txt`.

1. Every chi-square row of Table 1, from its counts.
2. The four t-test rows of Table 1, from their means and standard deviations.
3. The P value implied by each chi-square in Table 2.
4. The centre of each interval in the Cox model.
5. Deaths read from the steps of Figure 3, and a log-rank test rebuilt from them.
6. The longest follow-up that the study dates allow.
7. Overall proportions.
8. The 2021 meta-analysis with and without this paper.

## Limits

- Death counts in step 5 are read from a figure. The steps fit whole numbers of patients exactly, but the times are approximate. The exact places of the follow-up marks change the log-rank P between about .03 and .07.
- The unit of the time axis is not printed. The review reports what fits and what does not, and does not guess the reason.
- The PubPeer page loaded blank. Retraction Watch was not searched for the authors.
- The 2025 meta-analysis (PMID 40905862) was not read.
