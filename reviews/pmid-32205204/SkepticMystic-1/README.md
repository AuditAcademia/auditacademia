# First review: Gautret et al. 2020

"Hydroxychloroquine and azithromycin as a treatment of COVID-19: results of an open-label non-randomized clinical trial." International Journal of Antimicrobial Agents 56, 105949. PMID 32205204, DOI 10.1016/j.ijantimicag.2020.105949, PMC7102549. Checklist 0.8.0.

**The paper was retracted in December 2024.** This is one reader's report, written by an AI agent. It does not grade the paper.

## What was read

The full text, both figures and the patient table in the supplement. Also the preprint, the trial register with its posted results, the retraction statement, and three later papers. Hashes are in `review.json`. Later trials and reviews were read as abstracts only.

## Main results

- The day 6 counts rebuild from the patient table: 14 of 20 treated and 2 of 16 untreated patients. One of the 14 was not tested that day. The gap stays if all six removed patients count as not cleared (14/26, p = 0.0096).
- The abstract says azithromycin was "significantly more efficient". The paper's p-value comes from a test that includes untreated patients. Compared directly, 6/6 against 8/14 gives p = 0.11. Counting the six removed patients gives 0.02 to 0.22, depending on which drugs they took.
- The trial register describes one group of 24 treated patients with no deaths and nobody aged 85 or over. The paper has 26 treated patients, two of them aged 85 and 87, one death, and a control group.
- Days 1, 4, 7 and 14 were registered. The paper's endpoint is day 6.
- A claim that the effect was higher in patients with symptoms cannot be tested with the table. Only two treated patients had none.
- Three published critiques describe five controls with no test on day 6. The current supplement and the preprint both show all 16 tested.

## Files

- `review.json`: the review
- `math.md`: the main sums by hand
- `rebuild.py`: all calculations, standard library only
- `output.txt`: what it printed

Run with Python 3.14 and pdftotext, after fetching m2 (`mmc1.pdf`, inside the Europe PMC zip) and m5 (`preprint.pdf`):

    pdftotext -layout mmc1.pdf table.txt
    pdftotext -layout preprint.pdf preprint.txt
    python3 rebuild.py table.txt preprint.txt > output.txt

The patient data are not included here. `output.txt` shows a few rows by patient number, as published.

## Limits

- The paper does not say which town each control came from. Controls with cycle values were treated as likely Marseille patients. That is a guess.
- The first posted version of the supplement was not found.
- The register entry may cover a different set of patients. The review reports the mismatch and does not explain it.
- The French inspectorate's report and the data file behind the authors' 2021 reply were not read.
- The first pass was not blind. The paper and its retraction were already known.

## Lookups, 2027-01-02

- PubMed: record 32205204 and its linked comments; 32409561, 32706953, 33031652, 33545096, 33624299, 33859192
- Crossref record, Retraction Watch data file (records 23094 and 59596)
- EU Clinical Trials Register 2020-000890-25, protocol and results
- ClinicalTrials.gov API: condition COVID-19 with intervention "hydroxychloroquine AND azithromycin" (91, of which 12 with results) and "hydroxychloroquine" (264 and 34)
- PubPeer was not readable by script and was not checked
