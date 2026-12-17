# Revised RECIST guideline (version 1.1), first review

Eisenhauer et al. 2009 sets the rules most cancer trials use to turn tumour measurements into response, stable disease or progression. This review reads it as a set of rules and asks whether they are complete, whether they overlap, and whether they ever point the wrong way. [Paper](https://doi.org/10.1016/j.ejca.2008.10.026) · [Copy on the RECIST group's site](https://project.eortc.org/recist/wp-content/uploads/sites/4/2015/03/RECISTGuidelines.pdf)

None of this shows that a trial result is wrong. The worked examples show what the printed rules allow. The trial data below gives a first idea of how often it happens.

## What still looks open

- **The 5 mm default.** Two lesions that shrink from 10 mm to 2 mm and then become too faint to measure are recorded as 2+2 and then 5+5. That is progression by the rule, although both shrank. The paper says the default prevents false progression. No answer was found in the 2016 update or on the group's page. It looks rare: see the trial data below.
- **Lesions that split or merge.** Adding diameters makes a lesion that splits look 59% larger with no change in volume (spheres assumed). A 2021 study saw the same direction of error in real lymph nodes.
- **"No loss of information."** Appendix I says this about following 5 lesions instead of 10. The abstract of the study it cites reports a changed best response in 3.2% of patients.
- **Confirmation in randomised trials.** Pages 236 and 239 describe the exception differently.

## What the RECIST group has already answered

These are gaps in the 2009 text. The answers are in the [2016 update](https://pmc.ncbi.nlm.nih.gov/articles/PMC5737828/) or on the [group's page](https://recist.eortc.org/recist-1-1/), and the 2009 PDF does not carry them.

| 2009 text | Later answer |
|---|---|
| Stable disease is read against the smallest sum for shrinkage as well as growth | Shrinkage is read from baseline, growth from the smallest sum |
| A visit can meet partial response and progression | The response continues unless progression is met |
| Nodes that stay under 10 mm can meet complete response and progression | A target node has reappeared only at 10 mm or more |
| Merged lesions get the longest diameter, nodes the short axis | Merged nodes get the short axis |

## Data and code

The paper names no supplement, data deposit or software, and the group's page says it provides no calculator. Two outside sources were used instead.

**Trial measurements.** A [2022 modelling study](https://doi.org/10.1371/journal.pcbi.1009822) published tumour sizes from five trials: one target lesion per patient, for patients with at least three measurements. Categories worked out from one lesion are not the patient's category in the trial, so these are indications only.

| In 1,471 patients | |
|---|---|
| Patients with a visit that meets partial response and progression | 39 (2.7%) |
| First progressions that also meet partial response | 37 of 644 (5.7%) |
| First progressions with the lesion still smaller than at baseline | 80 of 644 (12.4%) |
| Visits recorded as too small to measure | 54 |
| Of those, straight after a measured size under 5 mm | 0 |

So which category wins matters in about one first progression in 17 here, and the 5 mm problem did not turn up, though it needs two lesions and this data has one.

**Programs.** Four public programs that assign RECIST 1.1 categories from a smallest sum were read, not run. Three test progression before partial response. One R package, [CTutils](https://github.com/LisaHopcroft/CTutils/blob/f8c052f3e4d54038da644446fb3d8909cf64df49/R/calculate_RECIST_response.R#L99-L105), tests partial response first. With sums of 100, 50 and 65 mm it would return a partial response where the RECIST group's answer is progression. Nothing here shows it was used in a trial, and its author has not been contacted.

## Points in the supplied critique that did not hold

The review began from a critique written by Gemini. Its worked examples reproduce. These parts were left out:

- that the order between partial response and progression exists only in programmers' scripts: section 4.6.2 implies it and the group's page states it
- that the 2009 paper tells readers to use the short axis for merged nodes: that came later
- that dropping confirmation ignores bias in unblinded trials: page 236 raises it
- that the 20% and 5 mm conditions are redundant: each decides on its own side of 25 mm, which the paper explains as deliberate
- that scan frequency is ignored: page 236 warns about it
- figures of +121% and -66% for merged and split nodes: not in the abstract of the 2021 study, and its full text was not read
- claims about motive, regulators and commercial interest: nothing in the paper bears on them

## Repeat it

`python rules.py` needs no packages and prints `rules-output.txt`. Part 6 is an illustration with assumed measurement error, not an estimate for real scans. `python trial_data.py <file.xlsx>` needs the study's S1 Data and prints `trial_data-output.txt`.

## Not checked

The full text of the companion studies, the data warehouse, PubPeer, trial data with every target lesion, and whether the programs give these results when run. All 62 checks that apply to this paper are answered in [review.json](review.json).
