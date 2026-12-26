# Lin’s CDH1 plot uses fixed weights and counts 36 younger patients where two source tables agree on 46.

Molecular features of early- vs. late-onset gastric cancer: a systematic review and meta-analysis
[PMID 41535782](https://pubmed.ncbi.nlm.nih.gov/41535782/)

## Which CDH1 estimate did the eight studies produce?

The eight numbers beside the squares in Figure 3 give the published 3.44 (2.85–4.16) with fixed inverse-variance weights. Lin calls that a random-effects result. There is a short test for the width. Each weight is at most 1/0.556 under the reported between-study variance. With eight estimates, a conventional 95% log half-width must therefore be at least 1.96 × √(0.556/8) = 0.517. The observed half-width is log(4.16/2.85)/2 = 0.189. All eight square areas and both diamond ends agree with the fixed calculation.

| Change one thing at a time | Younger versus older OR | 95% interval |
| --- | ---: | ---: |
| Eight rows as drawn, fixed | 3.44 | 2.85–4.16 |
| Same rows, REML | 3.53 | 1.93–6.46 |
| Same rows, DerSimonian–Laird | 3.50 | 2.17–5.65 |
| Same rows, REML with modified Knapp–Hartung | 3.53 | 1.44–8.67 |
| Replace 36 with 46 in Cho, REML | 3.73 | 2.11–6.59 |
| Also omit Hakkaart, Choi and Machlowska 2020, fixed by rule | 2.93 | 2.37–3.63 |

For Cho, count distinct patient IDs in S3 with CDH1, cross-check nonempty TargetSeq cells in S4 and get sex from S1. The 57 younger rows belong to 46 people. Seven KRAS rows belong to six. The published log odds and standard errors match 36 and seven, respectively. The reasons are unknown. Hakkaart reports inherited mutations. Choi includes inherited findings. All 18 older patients in Machlowska have a listed synonymous variant. Dropping these cohorts tests sensitivity to definitions. It does not certify a uniform definition in the rest.

## A version check with an independent observable

Lin’s Supplement 3 removes Choi and Hakkaart and uses six revised estimates. For Supplement 5, Figure S4B, compare the six points with Figure 3 on page 15 of the [preprint](https://doi.org/10.21203/rs.3.rs-6435874/v1). Map 1/SE and log(OR)/SE onto the original image using the tick marks. Every point falls within 0.7 pixel for the preprint. Three miss by 11–55 pixels for the journal inputs. The corresponding two-sided intercept tests give P = 0.12089 and 0.04507. The journal's full eight give 0.95221. Small sets make the results fragile. [Cochrane Handbook, section 13.3.5](https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-13) discusses why asymmetry tests with fewer than ten studies need caution.

## How to check the checks

The Python file contains the transcribed log odds ratios and SEs, the eight earlier entries and the published summary values. Inspect the labels next to each square, then check its PDF coordinates. Areas are normalized within outcome. Registry entries were read on the rendered [PROSPERO page](https://www.crd.york.ac.uk/PROSPERO/view/CRD420251011066). See also [Qu Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9251691/), [Lumish Figure 2](https://doi.org/10.1093/jnci/djad186) and [the separate Zhou count of 1,688 columns](https://auditacademia.org/reviews/pmid-35498538/r3l1c7-1/). The latter supplies sex-specific counts for comparison with Cho.

The count search holds cohort totals fixed and searches for event counts within displayed rounding, with a half added to all cells if any are zero. A match can be circumstantial. A miss can reflect tested subsets, rounding, a different effect measure or an adjusted estimate. Results labelled SOURCE distinguish reported counts and alternatives in their labels. Marker recoding and all subgroup analyses are exploratory.

Use `Rscript --vanilla crosscheck.R results.txt` to independently refit the means, restricted likelihood and regression intercepts in base R from only the 62 INPUT lines. The secondary script transcribes the three changed preprint pairs separately. See [R output](crosscheck-results.txt). Numerical optimization, PDF libraries and display precision can affect final digits. Neither reconstruction establishes which software commands produced the publication.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [zhfw5/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/PMC12888746.1.pdf)
- [zhfw5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/PMC12888746.1.xml)
- [zhfw5/12885_2026_15567_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM1_ESM.docx)
- [zhfw5/12885_2026_15567_MOESM2_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM2_ESM.docx)
- [zhfw5/12885_2026_15567_MOESM3_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM3_ESM.pdf)
- [zhfw5/12885_2026_15567_MOESM4_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM4_ESM.docx)
- [zhfw5/12885_2026_15567_MOESM5_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM5_ESM.docx)
- [zhfw5/12885_2026_15567_MOESM6_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM6_ESM.docx)
- [zhfw5/12885_2026_15567_MOESM7_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12888746.1/12885_2026_15567_MOESM7_ESM.docx)
- [zhfw5/lin-pre.pdf](https://www.researchsquare.com/article/rs-6435874/v1.pdf)
- [zhfw5/choi-pre.pdf](https://www.researchsquare.com/article/rs-13908/v1.pdf?c=1585624513000)
- [zhfw5/lin-stat1.pdf](https://article.accscience.com/journal/EJMO/online_first/ejmo026180197/article_ejmo0261801971_de8540.pdf)
- [zhfw5/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=38572751,38572751,32861308,32861308,32001553,32001553,39335135,39335135,36068272,36068272,30733056,30733056,37653814,37653814,28522256,28522256,26424758,26424758,39586373,39586373,33777198,33777198,38717039,38717039,33048355,33048355,37699004,37699004,32708070,32708070,10639599,10639599,31937281,31937281,35498538,35498538,25556597,25556597,19347884,19347884,35812046,35812046,33782057,33782057,16474375,16474375,21394646,21394646,21181464,21181464,24037722,24037722,29589180,29589180,34513668,34513668,37664047,37664047,38253255,38253255,32241597,32241597,24797991,24797991,33747205,33747205,39109684,39109684,28567184,28567184,25184143,25184143,21106365,21106365,40585607)
- [zhfw5/reference2.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=40585607,31853199,31853199,29570681,29570681,34257587,34257587,26937135,26937135,39689429,39689429,38256137,38256137,28129524,28129524,35267574,35267574,16134765,16134765,11140703,11140703,11668499,11668499,31938305,31938305,35318527,35318527,24816253,24816253,1891020,1891020,31822580,31822580,18311113,18311113,32983960,32983960,29342273,29342273,19399343,19399343)
- [zcho/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/PMC6863080.1.xml)
- [linr15/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7409326.1/PMC7409326.1.xml)
- [zmoore/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6961297.1/PMC6961297.1.xml)
- [hpcr14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.xml)
- [linr24/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3063579.2/PMC3063579.2.xml)
- [linr27/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6323075.1/PMC6323075.1.xml)
- [linr28/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8426597.1/PMC8426597.1.xml)
- [linr29/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10473466.1/PMC10473466.1.xml)
- [linr33/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7967923.1/PMC7967923.1.xml)
- [linliu/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12789716.1/PMC12789716.1.xml)
- [linfw1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13765215.1/PMC13765215.1.xml)
- [linfw2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13704902.1/PMC13704902.1.xml)
- [zcho/NIHMS1058936-supplement-Table_S1.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S1.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S3.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S3.xlsx)
- [zcho/NIHMS1058936-supplement-Table_S4.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6863080.1/NIHMS1058936-supplement-Table_S4.xlsx)
- [linr15/cancers-12-01981-s001.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7409326.1/cancers-12-01981-s001.pdf)
- [hpcr14/1498053.f1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/1498053.f1.docx)
- [hpcr14/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.pdf)
- [linliu/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12789716.1/PMC12789716.1.pdf)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, PyMuPDF 1.25.1, Pillow 12.0.0.

```sh
python -I audit.py zhfw5 zcho linr15 zmoore hpcr14 linr24 linr27 linr28 linr29 linr33 linliu linfw1 linfw2
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
