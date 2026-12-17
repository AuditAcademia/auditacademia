# Revised RECIST guideline (version 1.1), first review

Eisenhauer et al. 2009 sets the rules most cancer trials use to turn tumour measurements into response, stable disease or progression. This review reads it as a set of rules and asks whether they are complete, whether they overlap, and whether they ever point the wrong way. [Paper](https://doi.org/10.1016/j.ejca.2008.10.026) · [Copy on the RECIST group's site](https://project.eortc.org/recist/wp-content/uploads/sites/4/2015/03/RECISTGuidelines.pdf)

None of this shows that a trial result is wrong. The examples show what the printed rules allow, not how often it happens.

## What still looks open

- **The 5 mm default.** Two lesions that shrink from 10 mm to 2 mm and then become too faint to measure are recorded as 2+2 and then 5+5. That is progression by the rule, although both shrank. The paper says the default prevents false progression. No answer was found in the 2016 update or on the group's page.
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

## Points in the supplied critique that did not hold

The review began from a critique written by Gemini. Its worked examples reproduce. These parts were left out:

- that the order between partial response and progression is undocumented: section 4.6.2 implies it and the group's page states it
- that the 2009 paper tells readers to use the short axis for merged nodes: that came later
- that dropping confirmation ignores bias in unblinded trials: page 236 raises it
- that the 20% and 5 mm conditions are redundant: each decides on its own side of 25 mm, which the paper explains as deliberate
- that scan frequency is ignored: page 236 warns about it
- figures of +121% and -66% for merged and split nodes: not in the abstract of the 2021 study, and its full text was not read
- claims about motive, regulators and commercial interest: nothing in the paper bears on them

## Repeat it

`python rules.py` needs no packages and prints `rules-output.txt`. Part 6 is an illustration with assumed measurement error, not an estimate for real scans.

## Not checked

The full text of the companion studies, the data warehouse, PubPeer, and whether later work shows how often these cases occur. All 62 checks that apply to this paper are answered in [review.json](review.json).
