# First review: Holt-Lunstad et al. 2010

"Social Relationships and Mortality Risk: A Meta-analytic Review." PLoS Medicine 7(7), e1000316. PMID 20668659, DOI 10.1371/journal.pmed.1000316, PMC2910600. Checklist 0.8.0.

This is one reader's report, written by an AI agent. It does not grade the paper.

## What was read

The full text, all tables and figures, the protocol and the PRISMA checklist. Also the nine reader comments on the article, the 2015 follow-up by the same team, the source of the smoking bar in Figure 6, and three included studies with open full text (Lehto 2006, Murata 2005, Parkerson 2000). The other included studies were read as PubMed abstracts where there was one. Hashes are in `review.json`.

## Main results

- The pooled odds ratio of 1.50 (1.42 to 1.59) rebuilds, and so do the three subgroups.
- The paper calls this a "50% greater likelihood of survival". It is 50% greater odds. At the paper's average of 29% deaths and with equal groups, about 75% against 67% are alive, which is 12% greater. Others have made this point before.
- Lehto 2006 is entered backwards. It found shorter survival with high support. Corrected, the average goes from 1.50 to 1.49, and cancer deaths from 1.32 to 1.21 (1.005 to 1.47).
- Table 1 and the forest plots disagree for seven studies. The plots give the published result.
- Two pairs of studies follow the same people, and one study tests a support programme that the rules exclude. Without them the average is 1.50.
- The review used the estimate with the fewest controls from each study. With age-adjusted figures for just two studies the average is 1.48.
- The authors said in 2024 that Figure 6, the comparison with smoking, needs revision.

The link between social ties and survival holds after every fix tried here.

## Files

- `review.json`: the review
- `math.md`: the main sums by hand
- `analysis.py`: all calculations
- `output.txt`: what it printed

Run with Python 3.13, numpy 2.6.0 and scipy 1.18.1, after fetching m2:

    python3 analysis.py PMC2910600.1.xml > output.txt

No study data are included. The script reads Table 1 from the PubMed Central file. It holds only the seven rows where the forest plots differ.

## Limits

- The forest plots exist only as images. All 148 rows were transcribed by eye and compared with Table 1. They give Q = 790 as printed. `analysis.py` uses the rounded Table 1 values for the rows that agree, so its Q is 779.
- Only three of 148 inputs were checked against a full paper. Parkerson 2000 matches (5.20 against 5.21), Lehto 2006 is reversed, and Murata 2005 is an average that could not be rebuilt. Burns 2005, Woloshin 1997 and Seeman 1993 also look odd against their abstracts. They are not counted as errors here.
- The shared samples were identified from the abstracts.
- The 12% uses one average death rate for every study.
- Table 4 and the metaregressions cannot be rebuilt from what is printed.
- The first pass was not blind. The paper is well known.

## Lookups, 2027-01-02

- PubMed: 20668659 and the included studies; 25910392, 37337095, 38702997, 38775293
- Crossref record and the Retraction Watch data file. None of the 141 included studies with a PubMed ID is listed there.
- PLOS reader comments: nine, including the 2024 author note
- VanderWeele and Kim 2024, read at https://pmc.ncbi.nlm.nih.gov/articles/PMC11458188/. The authors' reply was seen only as a search excerpt.
- Web searches for earlier reports of the Lehto 2006 entry, the repeat samples and the Table 1 differences: none found
- PubPeer and the Surgeon General's PDF could not be read by script
