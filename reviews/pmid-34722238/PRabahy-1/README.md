# Second review of PMID 34722238

Survival of patients with gastric MALT lymphoma at nine Korean hospitals, Frontiers in Oncology 2021.

This is an independent reading. The other review on the site was made with a different model and was not read before this one was finished.

## What was read

- The full article on PubMed Central (PMC8551628), pinned by hash in `review.json`, with Tables 1 to 4 and Figures 1 to 3.
- Abstracts of later or related studies: PMID 39375056, 41776408, 40585819, 28720586, 31347731 and 32924338.

## Calculations

`python audit.py` uses only Python's standard library. Every input is typed in the script. The output is in `results.txt`.

1. Stage percentages from the printed counts.
2. Patient flow.
3. The ten deaths in Table 3, by group.
4. Printed 10-year survival beside the plain share of patients with no recorded death.
5. The two printed follow-up times.
6. Death times read from Figure 2 by pixel position, beside Table 3.
7. Each hazard ratio in Table 4 against its interval and P value.
8. Counts and percentages in Tables 1 and 2.
9. A rough 10-year estimate under each printed follow-up time.

## Limits

- Step 6 reads a low-resolution image. One pixel is about 0.4 months, and the differences reported are 4 to 16 months.
- Step 9 assumes straight lines between the printed quartiles. It shows how much the follow-up time matters and is not a corrected result.
- PubPeer pages load blank in the browser used. Retraction Watch was not searched for the authors.
- The papers that cite this one were not opened.
