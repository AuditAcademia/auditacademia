# Five scholarly uses of Scott et al. (2011)

I checked each passage and its bibliography against [Scott et al., Cancer Cell 20, 92–103, PMID 21741599](https://pmc.ncbi.nlm.nih.gov/articles/PMC3176328/). These are examples selected for comparison, without an estimate of how often readers encounter each interpretation.

## Strongest example of a changed endpoint

[Reithmeier et al., BMC Cancer 17, 650 (2017)](https://link.springer.com/article/10.1186/s12885-017-3616-7), main-text Background, sentence starting “Moreover, high TRAP expression”, cites Scott alone as **reference 20** for “reduced tumor- and metastasis-free survival in malignant melanoma.” TRAP here is ACP5.

Scott measured distinct outcomes. Fig. 3B,D tracks tumor formation in mice. Fig. 4A reports metastases in 2/5 versus 0/5 melanoma-bearing mice. Fig. 4B's metastasis-free survival curve uses a mouse mammary adenocarcinoma. Fig. 5B tracks melanoma-specific survival in people. Fig. 7 presents breast cancer cohorts and an 18-gene signature. None supplies a human melanoma metastasis-free survival analysis for ACP5. Reithmeier’s wording omits species, so describe a conflation of endpoints and models without claiming they explicitly said “patients.” Their breast cancer cell experiments stand separately.

## The same wording appears again

[Hu et al. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7066063/), Discussion, paragraph on the location of the ACP5 gene, use the same nine words about survival quoted above. This study concerns lung adenocarcinoma. The melanoma sentence carries no inline citation. References 29–31 come at the end of the next sentence. Reference 26 points to Reithmeier in passages about p53 and signaling. Scott does not appear in the bibliography.

The first link is explicit. Reithmeier cites Scott for the melanoma clause. The next paper repeats the wording, but the immediate source of that sentence remains unknown. Counting the three papers as three melanoma survival studies would count a statement as new data. We found no return citation that would close a loop. These observations leave the later breast and lung experiments intact.

To find possible further uses, I looked up citations of PMID 28915803 in Europe PMC, then checked available full text for melanoma and survival terms. Coverage was incomplete. The accompanying trace_check.py checks the two specific open articles and their citation locations. Read the sentences in context because a reference in the same paragraph may refer to another claim.

## More qualified wording in a review

[Dutton-Regester and Hayward, Pigment Cell & Melanoma Research 25, 144–154 (2012)](https://onlinelibrary.wiley.com/doi/full/10.1111/j.1755-148X.2012.00975.x), subsection “Combining high-throughput data sets from multiple analytical approaches”, paragraph beginning “Candidate drivers”, cites **Scott et al., 2011** by name. They call the six “pro-invasive metastatic candidate drivers” and discuss ACP5 separately. This preserves the candidate qualification. Their designation of ACP5 as a prognostic marker still exceeds a narrow description of a survival association. Their 1,597 count refers to probe sets in Scott Fig. 2A.

## Three further distinctions

- [Gschaider et al., PLOS ONE 7, e49865 (2012)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0049865), Discussion, CD24 paragraph immediately before the EVL discussion, **reference 43**. Scott supports a general claim about early “genomic alterations predicting significant metastatic potential.” Their own human analysis concerns CD24 and EVL. It does not validate ACP5. Scott’s engineered-model expression comparison does not date somatic acquisitions in human primary melanomas.
- [Fiser and Muller, Cell Division 20, 11 (2025)](https://link.springer.com/article/10.1186/s13008-025-00153-1), “HSF1 promotes cancer development”, paragraph beginning “Support for the role of HSF1”, **references 109–110**. The review attributes enhanced invasion and migration to HSF1 in melanoma xenografts in vivo. Scott (110) reports cell invasion in vitro (Table 1) and tumor formation in mice (Fig. 3D). [Toma-Jonik et al. (109)](https://pubmed.ncbi.nlm.nih.gov/25435429/) separately report animal spread. The sentence cannot be attributed solely to Scott.
- [Wardwell-Ozgo et al., Oncogene 33, 1017–1026 (2014)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3982326/), opening Results and Fig. 1A–B, **reference 10**. This overlapping team credits Scott for HOXA1’s original screening rank, then adds an invasion assay and an experimental lung-seeding endpoint it calls a “surrogate assay for metastasis.” That later evidence strengthens a specific candidate. It does not retrospectively supply spontaneous metastasis tests for all six in Scott.
