# Second review of PMID 21639808

Vemurafenib against dacarbazine in BRAF V600E melanoma (BRIM-3), New England Journal of Medicine 2011.

This is an independent reading. The other review on the site was made with a different model and was not read before this one was finished.

## What was read

- The author manuscript on PubMed Central (PMC3549296), pinned by hash in `review.json`, with Tables 1 and 2 and Figures 1 to 3.
- The 8-page Supplementary Appendix on PubMed Central, viewed in a browser.
- The current ClinicalTrials.gov record and posted results for NCT01006980.
- The 2014 follow-up report (PMC4382632), searched for the passages used here, and the abstracts of the 2017 final report (PMID 28961848), the 2018 Cochrane review (PMID 29405038) and the dabrafenib trial (PMID 22735384).

## Calculations

`python audit.py` uses only Python's standard library. Every input is typed in the script. The output is in `results.txt`.

1. Response rates, exact intervals and the difference.
2. Seven other percentages in the text, and every row of Table 1.
3. Deaths per group, from the registry.
4. What each printed hazard ratio implies, and how the estimate changed across the trial's three reports.
5. Person-months read from the numbers at risk in Figure 1A, and a crude rate ratio.
6. A rough bound for dacarbazine patients who left early.
7. The interim look and the planned number of deaths.
8. Subgroups in Figure 1B, with interaction tests worked out from the intervals.

## Limits

- The manuscript was read, not the journal's typeset version.
- The protocol and analysis plan on NEJM.org, the editorial and the three letters were not read.
- The registry's history page asked for a human check and was not opened. The PubPeer page loaded blank. Retraction Watch was not searched for the authors.
- The rate ratio in step 5 is approximate, because the figure gives numbers at risk only once a month.
- The bound in step 6 uses assumed survival times and is not an estimate.
