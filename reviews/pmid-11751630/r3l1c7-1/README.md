# Which early growths became lung cancer?

[Jackson et al., Genes & Development, 2001](https://pmc.ncbi.nlm.nih.gov/articles/PMC312845/) compared lungs from different mice at four times. The sections establish a change in the kinds of lesions observed across groups. They cannot tell us the fate of a particular growth. No rate of progression can be calculated. The same distinction applies to seeing two markers in one cell and establishing which cells gave rise to the later cancer.

## Read the original

Journal page numbers exclude the download cover. The manifest hashes the supplied copy. A different cover can change the PDF hash. No paper, images or animal records are redistributed.

- Pages 3243–3244 and 3248. Wild-type lungs looked normal after the delivery treatment. The paper reports molecular evidence of successful activation, including a DNA size difference of 305 − 265 = 40 bases. The protein result is described without the underlying blot. No section links a single founding cell to the later tumor.
- Page 3245. Table 1 counts visible lesions in spaced sections at six weeks. A lesion count cannot be read as a count of independent cancers. Figure 1D–G contains the four comparable sections. Panels A–C are surface views with differing conditions or times. The exposure endpoints span three orders of magnitude across four levels.
- Pages 3244–3246. The approximate 80% adjacency statement lacks the underlying count. The double stain in Figure 2 supports the observation of two markers together. Adjacency, shared markers and shared ancestry answer three different questions.
- Pages 3246–3247. The four time groups total 5 + 14 + 5 + 3 = 27. Only 11 mice appear in the count table at six weeks. The two series may overlap or be separate. Do not add them or infer exclusions. Results describe early lesions as rare at week 16. Discussion describes none. At 12 weeks some growths had features of malignancy. Overt cancer was reported at week 16. The first appearance was not dated.

## Run the arithmetic

Run `python recount.py` with Python 3.10 or newer and the standard library. It takes the Table 1 summaries transcribed at the top of the script and writes examples.tsv. No original study software was needed. The same mouse cannot contribute a terminal tissue sample at two different times.

The difference in medians is 451.5. The ratio is 539 / 87.5 = 6.16. Tenfold proportional scaling of the first median predicts 875, so the observed second median falls short by 336, or 38.4%. This checks the descriptive wording only. It cannot reject a proportional population model. Two levels could not be counted because tissue changes were diffuse.

**One direction is mathematically secure.** If the reported SDs summarize the same animals as the medians, even the sample means must be ordered. The distance from the mean to a median is at most the population SD of those observations. To see why, take the half or more on the other side of the median from the mean. If this fraction is f and the gap is d, its average deviation has magnitude at least d. The rest must average at least fd/(1−f) in the other direction to balance it. Averaging squared deviations gives variance at least f d²/(1−f), hence at least d². The all-equal case is immediate. Allowing 0.5 for rounding gives a first mean at most 87.5 + 253.5 = 341 and a second mean at least 539 − 168.5 = 370.5. Sample SD makes the bounds tighter. This says nothing about the size of the effect in future animals.

**The strength of an exact rank test is unknown.** Two invented examples hold both means, medians and SDs constant across examples. They give the published medians and both sample SDs after rounding. The first six values are the same in both examples and include two unusually large observations. None of the eleven values is claimed to be an observed mouse count.

| Example | Six hypothetical counts | Five hypothetical counts | U | Exact two-sided tail |
|---|---|---|---:|---:|
| A | 10, 30, 80, 95, 420, 626 | 407, 491, 539, 587, 851 | 25 | 38/462 = 0.08225 |
| B | 10, 30, 80, 95, 420, 626 | 427, 439, 539, 635, 835 | 27 | 14/462 = 0.03030 |

The second group wins U of 30 cross-group comparisons. Under exchangeability, enumerate all 462 choices of five ranks from eleven. Count allocations whose U differs from 15 by at least the observed distance. The script checks the tail a second way using direct comparisons. This is a test of distributional equality under exchangeability, not a test of a tenfold slope. Jackson reported no such P value. The examples demonstrate non-uniqueness. They do not estimate how often either answer occurs. For a continuous population the probability that the observed range brackets the population median is 1 − 2 × (1/2)^n, only 93.75% with five independent observations. Ties in count data can change coverage.

## Check the six direct citations

The selected examples cover cell origin, inflammation, progression and reuse of the model. They are a targeted sample of 1,310 PubMed linked IDs retrieved on 31 December 2026. The count can change. No inference about all other papers follows.

Use `python trace.py sources` with beautifulsoup4 installed. Save the [NCBI links](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=pubmed&db=pubmed&linkname=pubmed_pubmed_citedin&id=11751630&retmode=json) as sources/l11751630.json. Save [Mainardi](https://pmc.ncbi.nlm.nih.gov/articles/PMC3890787/) article HTML as sources/3890787.html. For each other entry in follow-up.tsv obtain the NCBI full-text XML, for example [Jin](https://pmc-oa-opendata.s3.amazonaws.com/PMC6691977.1/PMC6691977.1.xml), and save as the numeric PMC identifier plus .xml. Public article renderings and reference IDs can change. Input hashes are in review.json. The script checks the cited IDs, body tags and two specific phrases, then writes follow-up.tsv. Read the linked passages to judge the interpretations.

- [Ferone et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7397855/) describe cancer within 14 weeks. The 2001 series supplies no observation at that time. Earlier onset remains possible. The 14 in Jackson’s six-week paragraph counts mice.
- [Jin et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6691977/) cite Jackson 2001 for a combined model. [Jackson 2005](https://pubmed.ncbi.nlm.nih.gov/16288016/) explicitly reports combined Kras and p53 changes. Jin’s Figure 1A compares separate groups with the combined changes and reports lower tumor burden under germ-free conditions. That finding cannot be assigned to the mice in the 2001 paper. The experiments do not establish an intracellular bacterium or protozoan as the initiating cause.
- [Lin](https://pmc.ncbi.nlm.nih.gov/articles/PMC3527621/) and [Mainardi](https://pmc.ncbi.nlm.nih.gov/articles/PMC3890787/) give evidence from other mice on origins and inflammatory context. [Cicchini](https://pmc.ncbi.nlm.nih.gov/articles/PMC5405440/) and [Kortlever](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720393/) used related models and their own measurements. No corrected later numerical result was established.

No claim about misconduct or clinical treatment follows from these checks.
