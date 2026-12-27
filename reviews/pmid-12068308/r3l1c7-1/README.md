# The BRAF paper reports 8% inhibition for MaWi. A related filing reports 80%.

Mutations of the BRAF gene in human cancer
[PMID 12068308](https://pubmed.ncbi.nlm.nih.gov/12068308/)

## What changed for the six lines?

The paper calls the six responses strong. Its 80% criterion applies to a different measurement used to select the lines. There is no numerical definition of strong for the final column. The qualifier is important in both directions. Reading 8% as an automatic exclusion would confuse the two measurements. Substituting 80% without evidence would suppress a real discrepancy.

| Last column of Table 3 | Mean | Median | At least 50% |
| --- | ---: | ---: | ---: |
| Printed values | 64% | 72% | 4/6 |
| Replace only MaWi with the related figure | 76% | 78% | 5/6 |
| Omit MaWi | 75.2% | 76% | 4/5 |

The 50% threshold is illustrative. The six measured lines labelled wild type for BRAF average 77.33% here. The eligibility and selection histories are incomplete, so this comparison cannot establish a genotype-specific benefit. The means are my summaries.

I checked the **image** of Table 3 in WO 2003/056036 A2, PDF p. 64. Six comparable responses match exactly. One WM entry combines two labels and prints a strict inequality. The MaWi row differs tenfold and has a separate ERK entry above 90%. The other response for MaWi is 5% in both accounts. The US and EP versions share the same family. These are parallel records. The 35% line is absent from that filing table. No one here has established whether a different run, different stock, transcription or other reporting issue produced any difference.

## The denominator is reproducible

The pooled melanoma percentage is 38/58. The independent-binomial intervals in the output are for scale only. There are just nine unambiguously primary melanoma entries. The workbook cannot verify those nine individually. The 545 screened lines have separate BRAF and RAS positive lists. For the join, the script ignores differences in case, whitespace and punctuation while retaining all digits. Only three of the five sheets hold the positive-case lists or roster used in this calculation. The remaining sheets describe assay inputs and polymorphisms.

BRAF matches to the roster rise from 38 to 41 of 43 with typographic normalization. RAS matches rise from 61 to 69 of 71. The unmatched names remain separate. Among positive labels in the functional panel, **MaWi, DLD1 and HMVII appear on the roster but lack the corresponding positive-list entry**. A positive list is insufficient to label any unlisted case negative. Two other BRAF panel names do not join the roster as written.

The three published BRAF/RAS line overlaps reappear after normalization. A fourth reported overlap is in a primary specimen. The article counts 43 lines plus 22 other positives available for screening, then reports 51 V599 and 12 others. Table 1 has 58 V599 and 13 others in all 71. A 65-case subset must include at least 52 V599 if drawn without repetition. Exclusions, inconclusive results or another source series would change the reconstruction.

I used the printed 63 as a subset of 65 and retained all four printed overlaps. There are two ways to restore the denominators without exceeding either total. Restoring both cases to V599 permits zero, one or two extra positives. Restoring one in each group permits four possible pairs of outcomes. The two-sided Fisher probabilities across all seven tables run from 0.000156 to 0.008777. These are post hoc sensitivities under independent sampling, without multiplicity adjustment. They do not establish a rule against co-occurrence.

## What the drawing can tell us

Both 12,000/180 and 9,200/138 give 66.67 for the Table 2 comparison. Even allowing rounding to the nearest 1,000 and ten in the first pair gives a minimum near 62.2. An unreported separate run could differ.

The script reads the original 470 × 687 image embedded on p. 951. It uses the tick marks to locate zero, 15 and 30, then measures broad horizontal strokes inside the bars, avoiding narrow error caps. Trimming zero, one or two columns from each side of the sampling windows leaves the direction unchanged. The smallest separation is about 17 pixels. A two-pixel displacement of each edge cannot remove it. The small reference bar reads around 0.58 on the printed scale. Its precise ratio is especially sensitive to where the baseline is drawn. The raw values would be needed for a numerical refit.

The [Sanger announcement](https://www.sanger.ac.uk/news_item/2002-06-09-scientists-identify-gene-involved-in-70-percent-of-melanomas/) describes loss of responsiveness. Each mutant bar rises under the added signal used in Figure 3a. A baseline increase, further stimulation by an altered signal, and growth under the Table 3 comparison are different outcomes. The experiment did not test ordinary signalling in patients.

## Follow the citation

McIntyre et al., [BRAF analysis and reference 12](https://pmc.ncbi.nlm.nih.gov/articles/PMC1501174/), associate three named controls with three different substitutions. Davies Table 3 gives all three the same designation. The record confirms the citation. It does not establish which stocks were measured by the later group or invalidate that study.

For Curtin 2005, I read all 126 cases in Supplementary Table 1. The non-chronic-damage group has 22 BRAF and eight NRAS calls among 37 with both outcomes. The 81% applies to either. The comparison of 22/37 with 3/27 on BRAF alone remains in the same direction under all 16 possible completed count pairs. The groups differ in other ways and the entries are from existing lesions. AM123 has a BRAF result without a recorded NRAS result. A recorded test attempt and a usable result are different.

The four cited papers in XML identify the original by its bibliographic identifier. The links in the output identify where to read the citation in context. Only the related patent family supplies the alternative 80% value in this comparison.

## Cross-check

The [independent R script](crosscheck.R) uses direct transcriptions and base R. Run `Rscript --vanilla crosscheck.R` and compare the [saved output](crosscheck-results.txt). Exact rank handling with tied values was checked using R 4.6.1. The 1/220 ordering calculation is descriptive for the selected 12 lines. It assumes exchangeable labels and does not adjust for choosing the comparison after inspection.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [davies02/article.pdf](https://eprints.gla.ac.uk/121/1/Davis%2CH_2002_pdf.pdf)
- [davies02/41586_2002_BFnature00766_MOESM1_ESM.xls](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fnature00766/MediaObjects/41586_2002_BFnature00766_MOESM1_ESM.xls)
- [davies02/wo.pdf](https://patentimages.storage.googleapis.com/7e/37/96/44981bc833f17d/WO2003056036A2.pdf)
- [davies02/us.pdf](https://patentimages.storage.googleapis.com/87/6e/a6/325cb19521e033/US20050186584A1.pdf)
- [davies02/ep.pdf](https://patentimages.storage.googleapis.com/7a/01/e8/531d1cb49f0d9c/EP1456364B1.pdf)
- [davies02/uk.html](https://patents.google.com/patent/GB0130796D0/en)
- [davies02/cellosaurus.txt](https://www.cellosaurus.org/CVCL_S810.txt)
- [davies02/sanger-2002.html](https://www.sanger.ac.uk/news_item/2002-06-09-scientists-identify-gene-involved-in-70-percent-of-melanomas/)
- [davies02/abstract-16354586.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=16354586&retmode=xml)
- [davies02/study-78.pdf](https://web.archive.org/web/20220616134646/https://www.nejm.org/doi/pdf/10.1056/NEJMoa050092?articleTools=true)
- [davies02/curtin-appendix.pdf](https://web.archive.org/web/20160629181333/http://www.nejm.org/doi/suppl/10.1056/NEJMoa050092/suppl_file/nejm_curtin_2135sa1.pdf)
- [davies02/study-6.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2821689.1/PMC2821689.1.xml)
- [davies02/study-71.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3724529.1/PMC3724529.1.xml)
- [davies02/study-18.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3549296.1/PMC3549296.1.xml)
- [davies02/study-76.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3724515.1/PMC3724515.1.xml)
- [davies02/abstract-9809040.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=9809040&retmode=xml)
- [davies02/abstract-28940260.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=28940260&retmode=xml)
- [davies02/abstract-16504380.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=16504380&retmode=xml)
- [davies02/abstract-12447372.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=12447372&retmode=xml)
- [davies02/abstract-42133201.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=42133201&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3, xlrd 2.0.2.

```sh
python -I audit.py davies02
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
