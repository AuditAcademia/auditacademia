# Tsuyuki’s chart says 5.2-fold for ERBB2. Its two lines give 1.56.

Comparable genetic alteration profiles between gastric cancers with current and past Helicobacter pylori infection
[PMID 34873204](https://pubmed.ncbi.nlm.nih.gov/34873204/)

The paper shows seven plots of gene amplification in gastric cancers. Each bears a number. You can reproduce all seven numbers from the supplement. You can also reproduce every line in the plots. They require different regressions.

## Start with the two lines

In Figure 2 divide the slope for a gene by the slope for the entire panel. A ratio of three or more is the stated cutoff. Both slopes have the same axis scaling, so that scaling cancels. In B-GC45 the two slopes are 2.34354 and 1.50447 in the data units. Their ratio is 1.558. The label reads 5.2.

|Case|Gene|Printed|Ratio of drawn slopes|Both lines fixed through zero|
|---|---|---:|---:|---:|
|B-GC1|ERBB2|7.7|8.180|7.693|
|B-GC45|ERBB2|5.2|1.558|5.186|
|B-GC73|ERBB2|6.7|9.711|6.679|
|B-GC43|KRAS|3.3|3.338|3.342|
|B-GC88|KRAS|4.8|5.067|4.773|
|B-GC38|PIK3CA|7.9|8.177|7.892|
|B-GC91|MET|4.8|2.789|4.761|

For a line through the origin, I divide the sum of x times y by the sum of x squared. For an ordinary line with a free intercept, I replace x by x minus its mean in both sums. In each calculation I do this once for all measurements and again within a gene. The second choice measures how y varies across the gene’s regions even when their baseline is high. The first measures the scale of y relative to x. They answer different questions.

The two disputed specimens provide a useful safeguard. After scaling each region by the overall through-zero fit, all four ERBB2 ratios in B-GC45 lie between 4.82 and 5.80. All five MET ratios in B-GC91 lie between 4.46 and 5.29. The individual regions support elevated depth. A disagreement between the drawn lines and labels does not establish a false biological call.

## Count what went into each plot

Tables S7 and S8 contain 42 and 32 columns of specimens with 190 measurements each. The two sets of region identifiers match. Selecting genes with at least three regions gives 26 genes covering 160 of the 190 rows. That is the number stated for each plot.

The PDF instead has 190 filled markers per panel. It overlays open circles to highlight the selected gene. The script separates fills from outlines and distinguishes each marker from text. It compares all 1,330 marker centers in drawing order with the expected positions in supplement order. It also checks the 30 open circles separately. Maximum absolute coordinate errors are below 0.4 PDF point. Counting only visible dots would miss overlaps.

The first run has two samples that fail the authors’ coverage rule. B-GC4 has 90 low-coverage regions and B-GC7 has 119. The printed averages in S7 agree within one read with averages across all 42 samples. The plotted horizontal coordinates agree with the 40 retained samples. All 32 remain in the second run. This distinction and the regression convention are both needed to recover all labels.

The code checks all 72 × 26 patient and gene pairs under eight combinations of intercept, row selection and reference average. Only the through-zero fit with 190 regions and retained reference means reproduces all seven labels at the stated precision among these settings. Restricting to 160 regions while retaining the zero intercept changes some ratios but leaves the seven threshold calls intact.

Free intercepts using the plotted background drop B-GC45 ERBB2 and B-GC91 MET. Four other pairs cross above three in B-GC6, B-GC19 and B-GC87. Some have very uneven region depths. The paper’s argument that amplification appeared only in oncogenes also depends on the fit. The free lines put CDH1 and STK11 over three in B-GC6. This is a sensitivity analysis. These extra calls are unvalidated.

Retaining only the original four amplified genes, keeping the three older calls fixed and using the drawn regression rule gives an activation comparison of 11/55 against 8/35, Fisher P = 0.795. An intentionally broader rule that accepts any of the 26 genes produces a union of 13/55 versus 9/35, P = 1. That broader endpoint includes tumor suppressors and is not an oncogene activation count.

I also excluded each patient from the background used for their own comparison. The zero-intercept analysis then adds one call. B-GC87 FLT3 moves from 2.885 to 3.040. A threshold near the observed value can depend on whether the observation helps set its own baseline.

## Trace all 90 patients

The flowchart starts with 117 tissue pairs. Seven failed DNA quality checks, 15 had discordant infection tests, three lacked the stipulated atrophy and two failed coverage. The final cohort contains 72 newly analyzed and 18 older specimens.

The government-hosted scan of [Yoda et al.](https://doi.org/10.1007/s10120-014-0348-0) contains the earlier Table 1 and Figure 1 on PDF pages 6–7. After removing the TP suffix, all 18 older identifiers match. All 14 point entries agree on gene, coding change, depth and frequency. The three reused ERBB2 amplification estimates also match. The authors disclose reuse. These are not independent replications.

Figure 1 has 62 black cells representing 68 point mutation entries because multiple changes in one gene and person occupy one cell. Ten red positions identify amplifications. One red rectangle spans two adjoining cells. I compared the full collection of 90 column profiles by infection group since the chart lacks individual labels. The profiles, totals above the matrix, frequencies beside it and all 38 group positions in Figure 3 agree with the tables. The later [Kodama paper](https://doi.org/10.1159/000543645) describes 15 mutations. Fifteen counts genes. There are 36 and 32 entries in 28 and 19 patients.

|Subset|Current infection, TP53|Past infection, TP53|Current, activation|Past, activation|
|---|---:|---:|---:|---:|
|All|21/55|11/35|11/55|10/35|
|Newer cases|15/43|10/29|7/43|6/29|
|Earlier cases|6/12|1/6|4/12|4/6|

The overall TP53 difference is 6.75 percentage points, with a 95% Newcombe interval from −13.50 to +25.20. In the newer cases the difference is 0.40 points. The activation difference is −8.57 points with a 95% interval from −27.09 to +8.83. Similar observed proportions and an equivalence test are separate matters. Age differs between groups by 5.6 years. The groups also differ in the mix of the two new runs and the older material.

The Discussion gives approximately 47% and 46% with no reported genetic alteration. Counting people without either a point entry or an amplification yields 24/55 and 15/35, or 43.6% and 42.9%. Counting only the absence of point mutations gives 27/55 and 16/35, or 49.1% and 45.7%. That recovers the second percentage alone. Another definition would need to identify which events were excluded.

## People or allele copies in Table S1?

The case frequencies for all 18 markers match division by 72, the number of newer cases. The first twelve rows add to 47, exactly the reported count of confirmed SNP entries. The reference panel [contains 4,773 individuals](https://www.amed.go.jp/news/release_20190902-02.html). At a fully called autosomal site this means 9,546 allele copies. The [jMorp guide](https://jmorp.megabank.tohoku.ac.jp/docs/guide-en/website_usage/snvindel/) distinguishes allele frequencies from genotype information.

Using 9,546 for all rows reproduces 17 of 18 displayed P values. The remaining CDKN2A row gives P = 0.46546. Its frequency and P = 0.466 can both round as printed using 9,530–9,540 copies in even steps. All 18 results can be reconciled allowing site-specific denominators near 9,546. Using 4,773 throughout without converting the numerators matches only one P value. This reconstructs units, not a unique set of original counts.

For KDR the reported P = 0.001 follows from 43/72 versus 3,819/9,546. If the 43 are people carrying the marker and 3,819 counts copies, those fractions measure different events. The same 3,819 copies could occur in as few as 1,910 people or as many as 3,819. At an allele frequency near 40%, Hardy–Weinberg proportions predict about 64% carriers, or 3,055 people. That gives 43/72 versus 3,055/4,773 and P = 0.460. This is an illustration, not an observed carrier count.

An independent example needs no assumption about genotype proportions. The [Ensembl GRCh37 record for rs1870377](https://grch37.ensembl.org/Homo_sapiens/Variation/Population?v=rs1870377) reports 51 TT, 38 AT and 15 AA people in the 1000 Genomes Japanese sample. The gene is on the reverse strand. The variant A on the genomic strand occurs 68 times in 208 copies but in 53 of the 104 people.

|Comparison holding 43/72 fixed|Fisher P|
|---|---:|
|68 of 208 allele copies|0.0000794|
|53 of 104 carriers|0.282919|

This population is a sensitivity check only. The original case and reference genotype counts and the number of called chromosomes at each site would resolve the intended comparison. None of the mismatched-unit probabilities should be used as evidence about individual risk.

The other prominent entry is PIK3CA p.Glu707Lys. With 36 entries against zero, changing denominators alone does not remove the numerical contrast. There is a separate question about classification. The paper separates changes registered in dbSNP build 137 from the first twelve rows. The [current RefSNP history](https://www.ncbi.nlm.nih.gov/snp/rs3729687) associates the G-to-A observation with build 107. Historical placement, filtering and the exact file supplied to the caller are unresolved. I could not verify the authors’ historical lookup. A [ClinVar record](https://www.ncbi.nlm.nih.gov/clinvar/variation/948059/) for another condition also illustrates why a database annotation cannot establish inherited gastric cancer risk. The paper used paired gastric tissue. Constitutive status and predisposition are untested here.

The script does not download data. The study cited the 4.7KJPN panel. I used the published counts, public documentation and an independent population example. I did not access restricted genotype data.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [tsuyuki/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8648804.1/PMC8648804.1.pdf)
- [tsuyuki/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8648804.1/PMC8648804.1.xml)
- [tsuyuki/41598_2021_2761_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8648804.1/41598_2021_2761_MOESM1_ESM.pdf)
- [tsuyuki/41598_2021_2761_MOESM2_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8648804.1/41598_2021_2761_MOESM2_ESM.pdf)
- [tsuyuki/yoda.pdf](https://mhlw-grants.niph.go.jp/system/files/2014/147021/201438019A/201438019A0005.pdf)
- [tsuyuki/origin.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=24510342&retmode=xml)
- [tsuyuki/kdr37.json](https://grch37.rest.ensembl.org/variation/human/rs1870377?pops=1;population_genotypes=1;content-type=application/json)
- [tsuyuki/citation2.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11458588.1/PMC11458588.1.xml)
- [tsuyuki/conbrasau.pdf](https://ime.events/conbrasau2023/pdf/18922)

Tested with Python 3.10.11, numpy 1.26.4, pandas 2.2.3, scipy 1.15.3, PyMuPDF 1.25.1.

```sh
python -I audit.py tsuyuki
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
