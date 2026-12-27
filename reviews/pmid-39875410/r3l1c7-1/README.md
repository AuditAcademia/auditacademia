# The lung study enrolled 57 people. Only 31 archived samples fit its dates.

Association between airway microbiota and systemic inflammation markers in non-small cell lung cancer patients
[PMID 39875410](https://pubmed.ncbi.nlm.nih.gov/39875410/)

[Huang and colleagues](https://doi.org/10.1038/s41598-025-86231-4) examined spontaneous sputum from 51 people with non-small cell lung cancer and six with benign lung nodules. They compared bacterial profiles with three blood measures. CRP is C-reactive protein. NLR and PLR divide neutrophil and platelet counts, respectively, by the lymphocyte count.

## 57 participants, 31 matching dates

The data statement points to [PRJNA741774](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA741774). Its title describes tumor stage and EGFR mutation. So does [the group's earlier paper](https://doi.org/10.1111/1759-7714.14340), reference 21 here. Page 14 of its [November 2021 preprint](https://doi.org/10.21203/rs.3.rs-1033150/v1) gives the same accession and reports written consent. The accession is absent from the 2022 article XML.

The project contains 85 runs and 85 distinct BioSample accessions. I matched run identifiers, sample accessions, aliases, counts and bases between the NCBI and European records. All 85 collection dates also match between the two archives. They exchange records, so this is a cross-check of the data read from each, not independent patient documentation.

| Archived aliases | Before August 2018 | August 2018 through August 2019 | Later |
| --- | ---: | ---: | ---: |
| CA | 51 | 0 | 0 |
| LC | 0 | 31 | 3 |
| All | 51 | 31 | 3 |

The 85 dates range from 11 April 2017 to 23 September 2019. All fit the earlier study's recruitment window. Only 31 fit this paper's window. If sample collection dates track recruitment and each person provided a distinct sample, even assigning all 31 to cancer leaves 20 of 51 unaccounted for. Including the six other participants raises the shortfall to at least 26. Counting through September 2019 gives 34. Counting all of 2018 and 2019 gives 45.

Figure S1 labels 51 curves LC001 through LC051. Just 34 of those strings appear among the 85 aliases. A reused label alone cannot identify a patient. The downloaded BioSample attributes lack the clinical group key. The article describes paired 250-base reads. For 84 runs the archived bases divided by spots equal 602, above 500. Raw, processed and trimmed lengths can differ. The run statistics reinforce the need for a mapping.

The accession could be for a related dataset. Dates could have been shifted. A second deposit or sample key could resolve this. I found no verified alternate accession in the article, supplements or targeted catalogue searches. No calculation here establishes duplication of a particular participant. The 2019 clinicopathology study in reference 20 also recruited at the hospital. Its 52 sputum cases have a different stated window. I did not combine these cohorts.

## Two ways to count the platelet groups

Table S9 divides 51 cancer patients into groups of 25 and 26. The reported sex, smoking, pathology and antibiotic tests all fit Pearson calculations for those groups. The stage comparison fits after dropping unknowns. Moving one person from the 25 to the 26 would change each of those first four P values regardless of that person's category.

The two plots in Figure 5 suggest another split. In panel D, 25 separate red diamonds plus a touching pair give 27. In panel E, 20 individual red marks and clusters of two, three and two also give 27. Neither table group is that large.

I read the original 1,984-pixel-wide figure. At the middle color threshold, the largest connected red patch in D has 171 pixels. One diamond at the scale of the others leaves 49 pixels of disagreement. Two centered near (606, 1162) and (602, 1165) leave one. The largest patch in E has 362 pixels. Two templates leave at least 92 disagreements on the fitted grid. A three-template fit leaves eleven. The script repeats at three color thresholds. The results are approximate counts of marks. Exact overplotting, a duplicated mark or a different plotting population could defeat the inference about people.

Then I enumerated the exact rank distributions. This check assumes two-sided Mann–Whitney tests, no ties, no adjustment and ordinary rounding to three decimals. For group sizes n and m, count allocations for each U by appending the largest rank to either group. The integer counts sum to the binomial coefficient choosing n of n + m ranks. Double the smaller inclusive tail. The R check uses the independent built-in Wilcoxon distribution.

| Figure 5 measure | Printed P | 24/27 U and exact P | Closest 25/26 U and exact P |
| --- | ---: | ---: | ---: |
| Chao1 | .701 | 303, .701299 | 304, .701727 |
| Shannon | .084 | 232, .084235 | 233, .084722 |
| Simpson | .095 | 235, .095112 | 236, .095630 |

Of the 25 unordered splits of 51 people, only 24/27 reproduces all three by rounding. Truncating the digits instead makes 25/26 fit too. As controls, all three nodule comparisons and all three NLR comparisons fit their stated sizes by rounding. Truncation fails for each of the three nodule P values. No split matches every CRP value by this exact rule. Ties or a different test implementation matter. A second data release could distinguish a split at a tied median, a plotting error and a different analysis.

If a group of 24 has the lower ranks and one member of the 27 moves into it, a person at pooled outcome rank r changes U by r − 25. The script verifies that all 51 ranks are attainable in separate allocations consistent with each starting U. The exact P ranges are .3945–1 for Chao1, .0273–.2122 for Shannon and .0316–.2337 for Simpson. These are conditional scenarios. They are neither probabilities of a classification error nor one reconstructed patient. The direction of the smaller rank sum need not be known for the range because reversing the ranks reflects the calculation.

## How a digit could change a comparison

S9 reports ages 50.80 (SD 9.93) and 60.61 (8.01) in 25 and 26 people. Their pooled mean is 55.80. S1 gives 59.24, S3 pools to 59.236 and S6 to 59.233. Using the S9 values literally gives two-sided pooled t-test P = .000302 or Welch P = .000336. The reported P is .270. The original binary Word file itself contains 50.80.

Working backward from S1 and the second group gives (51 × 59.24 − 26 × 60.61)/25 = 57.8152. The illustration of age totals 1,445 and 1,576 gives means of 57.80 and 60.6154, overall 59.2353 and pooled P = .269626. The low mean would normally round to 60.62. Even with that repair, integer ages and the printed SDs do not reconcile every table. The audit checks possible sums of squares using the fact that each integer and its square have the same parity. The actual ages could include fractions. A transcription issue is a credible explanation. I would not claim an actual age imbalance without the source values.

S3 totals 23 men and 28 women. S1, S6 and S9 give 24 and 27. The three splits imply BMI means of 21.77, 21.77 and 21.83, compared with 22.07 in S1, and SDs near 2.66 compared with 2.20. The script checks smaller BMI denominators as a sensitivity analysis. The other count margins agree. For 14 of the 15 categorical comparisons, Pearson reproduces the printed value after omitting unknown stage. The remaining S3 antibiotic counts give .682 versus .771. S3 and S4 name NLR where the article points to them for CRP. S6 and S7 also name NLR.

## Recombining the same people

For one unchanged score per cancer patient, the group means weighted by group size must return the overall mean. The article gives Chao1 values of 731.2 and 903.7 by CRP, 476.2 and 522.6 by NLR and 509.31 overall. Weighting by the cited table sizes gives 839.44 versus 498.95. Interpreting every value as a median also fails for the CRP split. Both subgroup medians would be above the overall median.

A second check uses Figure 3A. On the original raster, the 0 and 2,500 ticks lie at rows 462 and 106. Bar tops near rows 369 and 321 give about 650 and 990. Those differ markedly from 476.2 and 522.6. Supplementary Figure S2A puts the cancer bar near 824. If the bars are means, the three splits recombine to about 824, 817 and 815, much closer to each other than the text. The script samples black outline centers across each bar, moves the measured heights two pixels either way and changes color thresholds. A mix of means and medians or separate processing runs could explain some of these differences. The authors could resolve this with the plotted numbers and summary definitions.

Three Venn diagrams total 6,798 sequence variants each. Equal totals alone do not guarantee identical feature tables. The Bray–Curtis first-axis labels in Figures 1D, 3D and 5D are 12.69%, 12.65% and 12.64%. The second-axis labels for weighted UniFrac in panels E are 14.22%, 13.17% and 15.11%. Relabeling the same principal coordinate analysis cannot change those eigenvalue shares. Repeated resampling, preprocessing or a changed matrix could do so. The Methods specify unweighted UniFrac and Results report weighted UniFrac. The Figure 3 prose also swaps D and E relative to the drawing and caption.

## What holds under correction?

All three reported weighted UniFrac P values (.009, .040, .023) pass Holm within those three (.027, .046, .046). All three Bray–Curtis P values exceed .05. Across the two distances and three markers the smallest adjusted value is .054. Among nine within-sample tests, NLR and Simpson give .036 after Holm. Across all 15 comparisons the smallest becomes .060. Each choice answers a different question. I found no prespecified priority.

In S4, S7 and S10, the common Spearman approximation uses t = r × sqrt(49/(1 − r²)) for 51 complete observations. All six P values of .05 or more are compatible after allowing for rounding of both inputs. All nine smaller P values are larger than this calculation gives. For example, r = −.347 gives .0126 versus .049. This discrepancy goes toward weaker evidence. Tied ranks, missing pairs or an adjustment could matter. The R script also checks the AS 89 approximation at nearby untied ranks. The smallest printed P of .003 gives .045 over the 15 reported correlations, with rounding alone allowing .0375 to .0525. The taxa were already selected.

S5, S8 and S11 contain 32, 25 and 31 predicted pathway contrasts. Holm within each displayed list gives minimum adjusted P values of .160, .175 and .093. The two propionate entries become .360 and .437 using table precision. The shared labels include a pathway named for H. pylori infection. A predicted category does not establish that organism in a patient. No propionate concentration, infected tumor cell or prior cause of inflammation was measured here.

## What happened downstream?

The labels in S4A identify both patient groups. Matching circle shapes at radii 12 to 14 pixels finds 51 blue cancer marks and six orange benign-nodule marks. Their combined center lies within a pixel of the plotted origin. The first two axes show 2.592% and 1.149%. The NLR and CRP arrows are both longer than PLR after accounting for the unequal axis scales. A cancer-only ranking needs its own analysis.

I checked the 67 PubMed references and seven available citing full texts. [Ma et al., Discussion](https://doi.org/10.3389/fimmu.2025.1615962) cite studies 37–42 for prognosis across six cancers. Reference 37 is Huang. The other five concern renal, colorectal, gastric, liver and ovarian cancers. Huang mentions prognosis while discussing cutoffs. There is no patient follow-up endpoint. This citation cannot supply the lung prognosis result. It is background in Ma, so I would leave their esophageal cancer estimates unchanged on this evidence.

[Ninkov et al., ref. 57](https://doi.org/10.1038/s41467-026-76051-z) preserve the distinction between predicted functions and measurements. Their wording about recent antibiotics needs a time window. Huang excludes treatment in the prior 14 days and reports 17 of 51 with prior use without specifying the table window. [Zhang et al., ref. 156](https://doi.org/10.1002/mco2.70754) preserve the sputum source. [Kanteres et al., ref. 109](https://doi.org/10.1099/mgen.0.001509) summarize a diversity association. The difference by marker and distance matters. No cited result here establishes that bacteria caused cancer.

## Software for these checks

The binary Word file requires LibreOffice for conversion. I used 25.8.6.2. The script creates an isolated temporary profile and reads the tables and four embedded figures from the converted file. The tests use public metadata and summaries only. A second calculation in base R uses the dated records and manually entered margins. Run `Rscript --vanilla crosscheck.R adirect15` and compare [its results](crosscheck-results.txt). The t-test vectors are constructed to have the printed moments. They are not individual records.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [adirect15/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11775180.1/PMC11775180.1.pdf)
- [adirect15/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11775180.1/PMC11775180.1.xml)
- [adirect15/41598_2025_86231_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11775180.1/41598_2025_86231_MOESM1_ESM.docx)
- [adirect15/41598_2025_86231_MOESM2_ESM.doc](https://pmc-oa-opendata.s3.amazonaws.com/PMC11775180.1/41598_2025_86231_MOESM2_ESM.doc)
- [adirect15/prsummary0.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=bioproject&id=823005,741774,660392&retmode=xml)
- [adirect15/prsummary1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=bioproject&id=751376&retmode=xml)
- [adirect15/subset-pr.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=bioproject&id=1497725,1254708,1582825,1299414,1133780&retmode=xml)
- [adirect15/bioproject.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=bioproject&id=741774&retmode=xml)
- [adirect15/study.xml](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA741774)
- [adirect15/runinfo.csv](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA741774)
- [adirect15/sampleinfo.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=19903441,19903442,19903443,19903444,19903445,19903446,19903447,19903448,19903449,19903450,19903451,19903452,19903453,19903454,19903455,19903456,19903457,19903458,19903459,19903460,19903461,19903462,19903463,19903464,19903465,19903466,19903467,19903468,19903469,19903470,19903471,19903472,19903473,19903474,19903475,19903476,19903477,19903478,19903479,19903480,19903481,19903482,19903483,19903484,19903485,19903486,19903487,19903488,19903489,19903490,19903491,19903492,19903493,19903494,19903495,19903496,19903497,19903498,19903499,19903500,19903501,19903502,19903503,19903504,19903505,19903506,19903507,19903508,19903509,19903510,19903511,19903512,19903513,19903514,19903515,19903516,19903517,19903518,19903519,19903520,19903521,19903522,19903523,19903524,19903525&retmode=xml)
- [adirect15/extra-run.tsv](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA741774&result=read_run&fields=study_accession,secondary_study_accession,run_accession,sample_accession,secondary_sample_accession,sample_alias,experiment_title,instrument_model,library_layout,instrument_platform,library_name,read_count,base_count,first_public,collection_date,center_name&format=tsv)
- [adirect15/egfr-pre.pdf](https://assets-eu.researchsquare.com/files/rs-1033150/v1/d72eec7e-e3e0-40f3-b60d-5e94715f8595.pdf?c=1636580785)
- [adirect15/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=35020204,35323350,35323350,34036468,34036468,36986550,28838390,28838390,32350592,32350592,32010567,32010567,34970277,34970277,36059629,36059629,36006483,36006483,35882258,35882258,20052417,20052417,22683412,22683412,36385637,36385637,27987594,27987594,28542458,28542458,32676331,32676331,34763672,34763672,36816941,36816941,31598405,31598405,35142041,35142041,29197615,29197615,12507844,12507844,34552981,23034650,23034650,30712876,30712876,31341288,31341288,27214047,27214047,37166960,37166960,32483366,32483366,30935945,30935945,10592173,10592173,31441146,31441146,36300620,36300620,21998577,21998577,26064198,26064198,21868550,21868550,33401598,27703265,27703265,26273373)
- [adirect15/reference2.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=26273373,34639212,24895247,24895247,27468850,27468850,33303906,33303906,29075294,33766858,24706787,24706787,17392195,17392195,32920149,32920149,26641451,26641451,31148278,31148278,27572644,27572644,35307617,35307617,12734376,12734376,36674552,33177060,33177060,33454779,33454779,18356148,18356148,32041942,32041942,35734856,35734856,36975840,36975840,36421419,7981094,7981094,33616513,24226773,24226773,26541096,26541096,29885665,29885665)
- [air/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8930493.1/PMC8930493.1.xml)
- [huang19/article.pdf](https://e-century.us/files/ajcr/9/9/ajcr0098037.pdf)
- [infair1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13559253.1/PMC13559253.1.xml)
- [infair2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13396195.1/PMC13396195.1.xml)
- [infair3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13422148.1/PMC13422148.1.xml)
- [infair4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13139771.1/PMC13139771.1.xml)
- [infair5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12696171.1/PMC12696171.1.xml)
- [infair6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12535995.1/PMC12535995.1.xml)
- [airf7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12503387.1/PMC12503387.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1, Pillow 12.0.0.

```sh
python -I audit.py adirect15 air huang19 infair1 infair2 infair3 infair4 infair5 infair6 airf7
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
