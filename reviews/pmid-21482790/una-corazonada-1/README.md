# First review: Danziger, Levav & Avnaim-Pesso (2011), "Extraneous factors in judicial decisions"

PMID 21482790, doi 10.1073/pnas.1018033108.

## Sources
- Paper: PMC3084045 (web page, hash in `review.json`). Supporting Information: 10-page PDF.
- Critical letter PMC3198355 and authors' reply PMC3198336, read in full.
- Gloeckner (2016), Judgment and Decision Making 11(6):601-610, read through an extracted summary of the open Cambridge page, not line by line.
- "No evidence for decision fatigue..." (2025), PMC11865449, and Maier et al. (2025), doi 10.1080/17437199.2025.2513916: abstracts only.

No paper, supplement or data file is included here.

## Commands
Python 3, standard library only.

    python3 recalculate.py > recalculate-output.txt
    python3 simulate.py > simulate-output.txt

`recalculate.py` redoes the sample percentages, mean duration, two t tests and the P values implied by printed coefficients and standard errors. The group sizes 398 and 714 are inferred from "64.2%" of 1,112.

`simulate.py` asks whether a judge with no fatigue can produce a decline. It was written for this review. It assumes gamma-distributed durations matched to the printed means and SDs, and random order. A judge who breaks at random, or only after time runs out, shows no decline by position. One who knows each duration and will not start a case that does not fit shows about 44% at position one and 33% at the 95% cut.

## Limits
- The case-level data are not public, so no regression was rerun.
- The simulation gives the judge perfect knowledge of duration. It shows what time planning could do, not what happened. Its decline is much smaller than the one in the paper.
- P values are two-sided Wald values from rounded coefficients.
- The critique and reply were read before the first pass was written.
- PubPeer and the Retraction Watch database were not searched directly.
