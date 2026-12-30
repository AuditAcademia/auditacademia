# Did displaced breast cancer cells survive?

The strongest observation in [Loughran and Keeling, 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3473763/) holds. After a needle biopsy, pathologists sometimes saw cancer cells along the needle path. The timing data did not establish what happened to those cells. The review presented their death as a possible explanation. One later review called it proven.

## How to reproduce the checks

Use Python 3.10 or later. Both programs use the standard library and work offline. No patient records, study software or article copies are included.

1. Run `python rebuild.py` here. Compare inventory.tsv, results.tsv and detection.tsv with the checked-in files. The program regenerates all three. Assertions check the table sums and the examples.
2. Run `python citations.py` for the citation list check. To verify the numbered references, obtain JATS XML for each of the eight PMC links in trace.tsv. Save each under its numeric PMC ID, for example `5769667.xml`, in one folder. Run `python citations.py folder`. Each article ID, reference and in-text link must match. Read the linked paragraph and the source to check meaning. An XML match alone verifies a link.
3. Check review.json for sources, hashes and individual answers. Material hashes refer to the supplied published PDF or the exact retrieved XML and JSON bytes. Bibliographic records can change. XML was obtained through Europe PMC fullTextXML or the PMC open data mirror. The source links for XML point to the human-readable article. No study raw data were available.

The review uses the systematic review checklist because the authors searched three databases and selected papers. Their synthesis is narrative. They did not calculate a pooled effect. A missing modern checklist item is a limit on what we can verify.

## Which numbers describe which patients?

Table 1 on pages 870–871 has 26 entries including commentaries. The first three section sums reproduce. They are sums of printed row sizes. They do not establish unique patients or a common outcome.

| Section | Sum | Interpretation |
| --- | ---: | --- |
| Histological evidence | 3,643 | 3,090 in three node papers, 44 in a blood paper and 509 in remaining numbered rows |
| Recurrent disease | 1,575 | Includes case reports and comparison groups such as 530 without preoperative core biopsy |
| Tumor type | 214 | 207 needle washes and a seven-case series |
| Discussion | >5,619 | 100 plus more than 150 plus 5,369. The last count is itself from a review. |

The [2010 meeting abstract](https://pmc.ncbi.nlm.nih.gov/articles/PMC2978860/) gave 1,046 in seven studies, 1,575 in nine and 258 in three. Of the seven-row subsets of the final first section, only one gives 1,046 when unstated values add nothing. Leaving out Hansen, Peters-Engl and Hu subtracts 663 + 1,890 + 44. The change in the third section is also 44. This is a possible reconciliation. Only the original extraction sheets could establish whether a study moved.

[Chao](https://pubmed.ncbi.nlm.nih.gov/11328321/) explains an apparent mismatch. Two cases were clinically evident and the third was microscopic. [Uriburu](https://pubmed.ncbi.nlm.nih.gov/16684314/) leaves a question. Its abstract gives 58 records, 11 needle diagnoses and three cases. The review lists 61. Replacing 61 with 58 would give 1,572, but the overlap is unresolved. Do not add the cases again or infer a risk of 3/11 without confirming the cohort. The source’s three printed times average 20.33 months to recurrence and 25 months afterward. It reports 23.6 and 24.3. The 2011 review does not use those means.

## What the timing study measured

[Diaz, PMID 10541110](https://pubmed.ncbi.nlm.nih.gov/10541110/) and page 871 give 76 + 38 = 114 of 352 excisions with displacement. Detection was 42%, 31% and 15% across the three time bands. We checked the printed percentages against the source abstract. We could not reproduce the original timing P value without counts per band. Removing Diaz removes this timing comparison from the review. Other studies still document displaced cells.

For a simplified illustration with no false positives, the probability of seeing displaced material equals the probability it is present times the chance it will be detected if present. Suppose 42% of specimens contain material at each time. Detection of 100%, 73.8% and 35.7% of that material produces the printed pattern. Perfect detection with a falling prevalence produces the same pattern. These are mathematical examples, not estimates of test performance. Even a real drop in material would not directly measure cell survival. A cell can be dead and still visible.

[Hoorntje](https://pubmed.ncbi.nlm.nih.gov/15135480/) found 22 tracks in 64 same-day samples, with cells in 11. The yield was 11/64 overall and 11/22 among located tracks. A separate targeted search found 11 tracks in 13 and cells in seven. Search methods and times differed. [Michalopoulos](https://pubmed.ncbi.nlm.nih.gov/18365811/) found no malignant displacement in 31 vacuum procedures. Solving (1 − p)^31 = 0.025 gives an upper two-sided 95% binomial limit of 11.22% for that pathology outcome.

[Uematsu](https://pubmed.ncbi.nlm.nih.gov/17674195/) counted atypical and suspicious washes as positive and 47 unsatisfactory washes as negative. The resulting 134/207 is below both reported pass rates. If the pass groups cover all 207 on the same basis, a weighted average cannot fall below both, even after rounding. Missing pass information could reconcile this. The group sizes are needed.

## What returned after surgery?

[Knight](https://pubmed.ncbi.nlm.nih.gov/12166757/) gives 11/297 versus 4/101 local recurrences after surgery. The crude risk difference is −0.26 percentage points. The Newcombe interval uses separate Wilson limits without a continuity correction and spans −6.26 to +3.44 points. The risk ratio is 0.935 with a log-scale interval of 0.305 to 2.872. The two-sided Fisher test sums tables with probability at most that of the observed table, giving P = 1. These patient counts do not permit a time-to-event reanalysis or establish equivalence. [Fitzal](https://pubmed.ncbi.nlm.nih.gov/16502019/) found no significant local difference with 189 exposed and 530 unexposed to preoperative core biopsy after surgery and radiation.

[Thurfjell](https://pubmed.ncbi.nlm.nih.gov/11016762/) gives 214 preoperative percutaneous biopsies among 303 cancers and 33 local recurrences overall. Three suspected events were assigned by location in 44 invasive cases without radiotherapy. Those cases do not establish how often the needle caused recurrence.

[McCarty, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10874194/) gives 54 adjacent and 35 distant macrophage-positive samples in 73 selected cases, with 31 positive at both locations. The discordant counts are 23 and 4. The two-sided exact paired test gives P = 0.000311. This is an independent choice of test. Inflammation near an injury is supported. The table does not identify a microbial cause, establish survival of displaced cells or explain recurrences.

## Citation audit, 30 December 2026

Europe PMC search `CITES:21933978_MED` returned 62 records, including one preprint record. PubMed ELink `pubmed_pubmed_citedin` returned 41, all in that set. Of 42 PMC identifiers, 35 papers had a retrievable passage linked to the review by reference ID. Unavailable or unlinked text remains unknown. The eight entries in trace.tsv were selected for contrasts in meaning, guidelines and independent evidence. They are not a random sample or an exhaustive classification. The published search list in screen.tsv contains identifiers and retrieval status.

* Compare the 2011 abstract with the dissemination section of [Łukasiewicz, ref 55](https://pmc.ncbi.nlm.nih.gov/articles/PMC5769667/). The later wording treats loss of survival as proved. No new cell test is cited for it.
* Compare page 872 with [Gmur, ref 14](https://pmc.ncbi.nlm.nih.gov/articles/PMC12415661/). The 2011 review declines to rank tumor types. In a separate [Santiago series](https://pubmed.ncbi.nlm.nih.gov/28730339/), five of eight detected cases were triple-negative. Risk by subtype would require the corresponding population denominators.
* [Caudill](https://pmc.ncbi.nlm.nih.gov/articles/PMC7339331/) cites this review in ref 18. The recurrence odds attributed separately to ref 19 were actually [sentinel node positivity](https://pmc.ncbi.nlm.nih.gov/articles/PMC2410051/) at surgery, adjusted OR 1.09 (0.85–1.40), 1,890 analyzed from 2,502. Removing this argument leaves the independent recurrence studies and the separate inputs to the cost scenario.
* [Bick, refs 82–85](https://pmc.ncbi.nlm.nih.gov/articles/PMC7002629/) uses this review for a possible mechanism. Its frequencies use [Brenner’s previous-year comparison](https://pubmed.ncbi.nlm.nih.gov/21906209/) and Santiago. The choice of all biopsies versus malignant results changes the first benchmark from 1.22 to 6.71 per thousand. The second counts eight cases in 4,010 patients. Neither estimates the risk of a later recurrence caused by biopsy.
* [Kong](https://pmc.ncbi.nlm.nih.gov/articles/PMC7015568/) reports a higher adjusted mortality hazard for core versus fine needle biopsy among patients without radiation, HR 1.57 (1.16–2.12). The observational groups differed and this analysis does not determine a cause or track-specific recurrence. This result deserves separate study. It does not depend on proving cell death.

Additional searches used Europe PMC titles and abstracts for breast, biopsy, seeding or displacement, and systematic review or meta-analysis. The directly relevant systematic review located was [Liebens 2009](https://pubmed.ncbi.nlm.nih.gov/19167175/). [Holmes 2024](https://pubmed.ncbi.nlm.nih.gov/38254806/) is a later narrative synthesis. ClinicalTrials.gov was queried with condition Breast Cancer and either “needle tract seeding” OR “needle track seeding”, then “tumor cell displacement” OR “tumour cell displacement”. Both returned zero records. These narrow searches can miss other terminology. No comprehensive registry or individual patient reanalysis is claimed.
