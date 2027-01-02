# PCAWG 2020 L1 frequency trace

**Row check.** PCAWG Supplementary Table 7 row 24 (2q24.1, Plinian) gives insertion frequency **18.4872%**, activity among active tumors **1.7208%**, and transfers per active tumor **6.4444** (allele count 974). The paper’s page 91 prose describes the eight Plinian sources as rare with a MAF ceiling of 2%. Seven meet that description on MAF; row 24 is the visible exception in Extended Data Fig. 12c.

**Rebuilt labels and ranks.** All **114** non-reference source activity labels rebuild from the stated clustering rule (`no-hot` 98, `strombolian` 8, `plinian` 8; zero differences). Testing eight Plinian vs eight Strombolian loci on both scales:

| Scale | Mann–Whitney U | Asymptotic two-sided P | Exact label permutations |
|---|---:|---:|---:|
| Insertion frequency (plotted) | 63 | 0.001315 | 4 / 12,870 |
| Minor allele frequency (named in text) | 39 | 0.493563 | 6,488 / 12,870 |

All 12,870 eight-against-eight assignments were enumerated for each measure with tie adjustment.

**Figure and flow.** Figure 2a’s caption restricts squares to tumors with at least one event; page 84 says “per tumour”. The 91% positive and mean 4.6 are positive-only; coding point mutations are 76% positive with mean 2.6 (1.985 overall), noncoding 25% positive with mean 1.2 (0.304 overall from 785/5,913 calls across 2,583 tumors). The best bar-fit denominator is 2,577 (caption allows 2,583); no-call counts range from 220–245 (Fig. 2a rounded), 181 (page 86), 169 (Methods 7) to 136–138 (final 5.3%). A common patient-ID set through those stages was not recovered.

**Downstream use.** Das et al. (2020) repeat 91%/4.6 and leave the positive-only denominator implicit; Mirzadeh Azad and Atlasi (2021) repeat 785/5,913 and 4.6/2.6/1.2; Castro-Mondragon et al. (2022) repeat the averages as per-patient; Giunta et al. (2021) repeat 19,166 transductions across a different sample set. The 2023 correction addresses affiliations. No downstream correction to the L1 frequency wording was found in the targeted search. Full scripts/results are in `reviews/pmid-32025007/r3l1c7-1/`; independent checks in `peer-views/pmid-32025007/adavidzh-1/`.

Limits: a weak MAF result does not prove equality; the test assumes exchangeable labels and shared discovery cohort; the citation trace is not a complete census and does not infer historical selection or individual tumor causality.
