# 280 of 879 control samples came from cancer patients. Separating them raises the odds ratio from 2.54 to 3.27.

Prevalence of enterotoxigenic Bacteroides fragilis in patients with colorectal cancer: a systematic review and meta-analysis
[PMID 40125515](https://pubmed.ncbi.nlm.nih.gov/40125515/)

## Who provided the 879 control samples?

Three groups supplied two kinds of tissue from people with colorectal cancer. Xia et al. distinguish those groups in Table 2. The abstract Methods also allow both comparisons. The abstract Results and Figure 2 call the entire comparison group healthy controls.

| Study | Tumor | Neighboring tissue |
| --- | ---: | ---: |
| Matsumiya | 12/197 | 11/197 |
| Shariati | 5/30 | 3/30 |
| Viljoen | 14/54 | 15/53 |

These 280 comparison samples account for 31.9% of the entries and 24.6% of the modeled weight. They tell us whether detection differs by tissue in the same patient. The other studies ask how detection differs across groups of people.

| Rows in Figure 2 | Odds ratio with random effects | 95% interval |
| --- | ---: | ---: |
| All 13 | 2.54 | 1.63–3.98 |
| Three neighboring comparisons using the plotted totals | 1.07 | 0.61–1.87 |
| Ten other comparisons | 3.27 | 2.03–5.25 |
| Seven after also setting aside Jasemi, Boleij and Toprak | 2.88 | 1.58–5.25 |

The ten-study result is 3.12 (2.25–4.32) if I reapply the article’s model rule at I² = 45%. The stronger result does not turn these studies into a screening trial. Some sources include mixed diagnoses or count isolates. The separate tissue and stool subgroups also support higher detection in the cancer group. Neither result establishes where bacteria were located within a tissue or what caused cancer.

The three neighboring rows reproduce using group margins. Their proper paired uncertainty requires the outcomes in each pair. In Viljoen S1 there are 53 complete pairs, of which 12 are positive in both, 2 only in tumor and 3 only in neighboring tissue. Shariati describes 2 tumor-only and 0 neighbor-only. Combining those discordances with every feasible overlap of the Matsumiya margins gives a descriptive matched odds ratio between 1.14 and 1.67 under a common-pair model. No scenario gives a clear departure from equal directions. This exercise assumes independent pairs and discards the unmatched Viljoen reading.

## The total needs an accounting

Table 1 sums to 1,503. The Results say 1,692 patients. The 13 prevalence rows contain 812 + 879 = 1,691 observations. Subtract the 280 neighboring entries and add the 92 people from the stage-only Zhou study. This recovers 1,503. It reconciles two displayed sources without verifying a unique patient count.

## A larger stage comparison was available by the cutoff

[PROSPERO](registration.md) describes random effects. The article applies a threshold and uses fixed effects for stage. The authors themselves call that result unreliable. A targeted check of PubMed identified [Takashima et al.](https://pubmed.ncbi.nlm.nih.gov/38266708/), indexed in January 2024. Table 1 gives a comparison larger than the full 659-observation forest. Of 1,232 cases with a tissue result, 1,132 have a stage. Adding low and high detections gives (15 + 8 + 10 + 24)/641 early and (11 + 12 + 7 + 6)/491 late. Takashima’s regression instead contrasts high with lower levels.

[Viljoen S1](https://doi.org/10.1371/journal.pone.0119462.s001) supplies 1/24 and 12/24 for the same stage split. Xia uses Viljoen elsewhere. I could not tell whether the reviewers considered these stage data or why they were left out. Lack of a complete extraction log, the dates of full text access, unreported overlap or other criteria could change eligibility. These are sensitivity analyses, not a replacement systematic review.

| Stage I–II against III–IV | Fixed odds ratio | Random odds ratio, 95% interval | Random P |
| --- | ---: | --- | ---: |
| Eight published | 0.61 | 0.62 (0.36–1.06) | .082 |
| Add Viljoen | 0.53 | 0.52 (0.28–0.97) | .039 |
| Add Takashima | 0.84 | 0.71 (0.43–1.17) | .176 |
| Add both | 0.76 | 0.60 (0.34–1.06) | .077 |

The original fixed P is .014. The separate R implementation confirms the model differences. The published Zhou entry corresponds to a metastasis split. Removing it after both additions gives 0.66 (0.37–1.19) under random effects.

## What the source checks change

- All 129 Périchon records reconcile both comparisons. The three-study stage row labeled Europe uniquely matches the USA, Canada and France. The real-time PCR row repeats a tissue interval. The prose has the correct wide interval. The adjacent-tissue prose has a different error, a lower limit of 1.61 above the estimate of 1.07.
- Oliero reports 30 positives among 94 cancer cases and 28 among 93 staged cases. One unstaged person cannot account for both absent positives. Varying the missing counts leaves the original fixed result below .05 and the random result above it.
- Jasemi counted 11 and 2 positive isolates. Distinct positive biopsy counts are unavailable. Allowing one to eleven and one to two positive biopsies respectively gives overall odds ratios from 2.29 to 2.57. Toprak reports both screened and isolate denominators. Boleij includes adenomas. Omitting all three rows is a stress test.
- The 21 study markers and their interval endpoints reproduce within 0.003 PDF point, allowing for clipping. The 21 funnel dots reproduce within 0.34 point. Unadjusted asymmetry diagnostics vary by method. For 13 studies, Egger gives .031, Harbord .250 and Peters .0498. Their assumptions differ, especially for odds ratios. Study composition itself varies with precision. These tests cannot identify missing papers. See [Cochrane Handbook, chapter 13](https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-13).

## Recalculation decisions

I transcribed events and denominators in figure order. The script uses Mantel–Haenszel fixed odds ratios, adding 0.5 to all four cells of the one study with a zero. The random calculation uses inverse log-odds variance plus a DerSimonian–Laird variance component with Q centered on the Mantel–Haenszel estimate. It checks all 21 published omissions and compares each of 18 subgroup rows to both models. The extra Hartung–Knapp intervals use the same variance component. [Base R code](crosscheck.R) takes counts entered separately as column vectors. Compare [its results](crosscheck-results.txt).

The targeted PubMed search used English, human indexing, colorectal terms, cancer terms and the organism name or ETBF through the Entrez date of 15 May 2024. Its full query is in the search link below. The two fixed PMID sets include 185 records at retrieval. Indexing changes can alter a repeat search. These files support a focused eligibility check only. I verified the stage counts from the open manuscript. A full audit of Takashima and its supplements is outside this calculation.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [metaet/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/PMC11926129.1.pdf)
- [metaet/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/PMC11926129.1.xml)
- [metaet/DataSheet1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/DataSheet1.docx)
- [metaet/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=34966694,34708063,15481314,25305284,37644520,31915144,21876161,31488085,29160902,32518594,27166180,34937552,35069592,31766592,1287741,33974994,19621070,21647227,37806638,35255786,36578036,35360109,34437440,34895176,35461079,19366918,34108031,10789670,28078319,33538338,16842574,16842574,25751261,19701202,32010637,37362927,35055034)
- [metaet/toprak.pdf](https://openaccess.marmara.edu.tr/server/api/core/bitstreams/b351c3fb-5bea-42f6-aa8d-e2adcbe7f313/content)
- [b20/pone.0119462.s001.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/pone.0119462.s001.docx)
- [sam2/Table_1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC8963412.1/Table_1.docx)
- [sam11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8191199.1/PMC8191199.1.xml)
- [sam75/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6727388.1/PMC6727388.1.xml)
- [sam76/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7273666.1/PMC7273666.1.xml)
- [sam53/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8693489.1/PMC8693489.1.xml)
- [sam69/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9798702.1/PMC9798702.1.xml)
- [iet23/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8402601.1/PMC8402601.1.xml)
- [sam77/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6978650.1/PMC6978650.1.xml)
- [sam72/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10289161.1/PMC10289161.1.xml)
- [etcmp/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11043012.319/PMC11043012.319.xml)
- [ietc1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13707697.1/PMC13707697.1.xml)
- [ietc2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13413513.1/PMC13413513.1.xml)
- [ietc5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12153598.1/PMC12153598.1.xml)
- [sam69/13099_2022_523_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC9798702.1/13099_2022_523_MOESM1_ESM.docx)
- [sam72/Presentation_1.PPTX](https://pmc-oa-opendata.s3.amazonaws.com/PMC10289161.1/Presentation_1.PPTX)
- [metaet/scan.json](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmax=500&retmode=json&term=%28colorectal%5BTitle%2FAbstract%5D%20OR%20colon%5BTitle%2FAbstract%5D%20OR%20rectal%5BTitle%2FAbstract%5D%29%20AND%20%28%22Bacteroides%20fragilis%22%5BTitle%2FAbstract%5D%20OR%20%22B.%20fragilis%22%5BTitle%2FAbstract%5D%20OR%20ETBF%5BTitle%2FAbstract%5D%29%20AND%20english%5BLanguage%5D%20AND%20humans%5BMeSH%20Terms%5D%20AND%20%28cancer%5BTitle%2FAbstract%5D%20OR%20carcinoma%5BTitle%2FAbstract%5D%20OR%20tumour%5BTitle%2FAbstract%5D%20OR%20tumor%5BTitle%2FAbstract%5D%20OR%20CRC%5BTitle%2FAbstract%5D%20OR%20neoplasia%5BTitle%2FAbstract%5D%29%20AND%20%28%221900%2F01%2F01%22%5BEntrez%20Date%5D%20%3A%20%222024%2F05%2F15%22%5BEntrez%20Date%5D%29)
- [metaet/candidates1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=38726597,38649355,38609782,38395750,38366793,38363784,38273425,38266708,38244157,38200234,38156313,37997816,37936694,37828235,37806638,37612266,37579540,37574481,37566155,37554340,37548332,37482657,37380012,37263983,36927206,36845160,36790675,36724265,36717332,36596411,36415093,36303164,36173175,36157114,36116790,36037202,35766483,35701733,35701595,35567912,35493741,35461079,35404220,35360109,35312122,35255786,35167406,35167015,35166235,35151278,35104632,35090978,35007370,34995318,34966694,34937552,34906686,34896161,34855639,34844611,34781821,34748126,34747413,34696475,34639088,34627951,34606367,34536346,34437440,34371001,34307189,34273006,34159520,33874856,33824205,33742371,33686787,33618627,33492552,33432015,33408241,33381121,33329610,33255933,33180176,33052764,32923141,32695120,32684087,32677955,32604093,32523307,32475520,32451498,32433701&retmode=xml)
- [metaet/candidates2.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=32198788,32038097,32017196,32010637,31874963,31857085,31796466,31791356,31709196,31693169,31653078,31578306,31554963,31515468,31488085,31428633,31311881,31035942,30885929,30776583,30759848,30439465,30376889,30302904,30279518,30142468,29773837,29729257,29705028,29642940,29573336,29420293,29420132,29398651,29134546,28943327,28904330,28669749,28257448,28216966,28151975,28106826,28018861,27846243,27821805,27607555,27433286,27323816,27301879,27166180,26908749,26880802,26811603,26691472,26556271,25751261,25305284,25015032,24169729,24145028,23933929,23538057,23534358,22138361,21876161,21850056,20697287,20163261,19925668,19701202,19366918,19188353,17176365,16842574,16701617,16142428,15776295,11702814,10535643,8921768,7661182,8556504,8556487,7997905,1607610,2746627,7129639,7199237,447500,1127736&retmode=xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1, beautifulsoup4 4.14.3, lxml 5.3.0.

```sh
python -I audit.py metaet b20 sam11 sam2 sam75 sam76 sam53 sam69 iet23 sam77 sam72 ietc1 ietc2 ietc5 etcmp
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
