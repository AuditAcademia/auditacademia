# The French study found 57 positive cancer patients. The pooled analysis counts 12.

Global prevalence of Fusobacterium nucleatum and Bacteroides fragilis in patients with colorectal cancer: an overview of case reports/case series and meta-analysis of prevalence studies
[PMID 39930345](https://pubmed.ncbi.nlm.nih.gov/39930345/)

The input and the calculation deserve separate checks. France provides a particularly clear example. Reference 2 gives 12 positives among 25 controls and 57 among 81 patients with cancer. The synthesis computes 12/81. In the original Word supplement, select the 81 rows whose phenotype starts with CRC and count the plus signs in the FN column. There are 57. The estimate for that study moves from 14.8% to 70.4%. The pooled estimate moves 1.61 percentage points.

## Follow a row back to its source

The first part of each block in [results.txt](results.txt) is a source-by-source record keyed to the reference numbers in Sameni et al. F means F. nucleatum and B means B. fragilis. There are 60 rows and 53 unique citations. The article does not supply its original extraction sheet.

* K means that I could trace the count to the named source. It does not guarantee a representative sample, independence, viable infection or common measurements.
* C gives a reproducible alternative for the named cancer endpoint. For F the substitutions are 12/81 to 57/81, 37/184 to 37/97, 15/22 to 13/15 and 40/177 to 33/70. They use the cancer group, evaluated specimens and the source-specific threshold. For B the substitutions are 25/81 to 50/81, 32/68 to 15/26 and 13/18 to 14/18. The first two target the whole species rather than just the toxin-associated subset. The last follows from 77.8% in 18 people.
* S marks a population, measurement or sampling problem without a single adequate substitute here. Reference 78 reports 53/99 for a different bacterium. Reference 55 includes 212 healthy people among 499. The 147 positives among the healthy in its Table S1 happen to equal the pooled numerator. This does not establish how the authors selected 147.
* U leaves the row unresolved. For example, a sequencing fraction above zero is not a clinical cutoff. A usable threshold could identify a subgroup among the 51 tumor fractions in reference 44. Several studies have only an abstract or index record in this audit.

I read the primary articles and supplements where available. The record is a manual assessment, with executable checks against selected tables and patient files. It is neither a new literature search nor a claim to have obtained all raw data. The material list gives a link and digest for each supporting file, including abstracts 31, 46, 49, 55, 59, 62, 71 and 79. Reference 61 as cited is a review. The possible alternative linked separately has matching group sizes but needs confirmation. The paper numbered 67 also has a [dedicated check](https://auditacademia.org/reviews/pmid-37468740/r3l1c7-1/).

## Recreate the model

For a positive count a and a negative count b, I used y = log(a/b), sampling variance v = 1/a + 1/b and weight w = 1/v. Estimate the weighted mean m and compute Q = sum of w times (y − m) squared. Divide the excess of Q over k − 1 by sum(w) − sum(w²)/sum(w) and truncate below at zero to estimate between-study variance. Refit with weights 1/(v + between-study variance). The standard error on the log scale is 1/sqrt(sum of weights). Transform the estimate and both limits back with the inverse logit. Only the added or hypothetical rows with a zero cell get a half added to each cell of that row.

I read the figure values from the article and the two embedded regional images in the supplemental Word file. Figure 3 has five numbers per row and two summary lines, or 310 numbers. Its caption says random effects. Its diamonds correspond to fixed effects. For B. fragilis the bottom line gives Z = −4.3026 and a rounded P = 0.0000. The random-effects values are −1.706 and 0.088. This discrepancy affects how tightly the data locate the pooled proportion. The global percentages in the abstract use random effects. Regional assignments follow the printed totals, including Turkey in Europe. The script gives exploratory between-region Z tests from separate random-effects fits. They assume independent rows and independent regions and ignore uncertainty in the variance estimates. Statistical significance of a logit different from zero asks whether prevalence differs from 50%. It says nothing about a comparison against people without cancer.

The intervals for a new study add the estimated between-study variance to the squared standard error and use a t multiplier with k − 2 degrees of freedom. They illustrate model spread under an assumption of exchangeable underlying log odds. I also reran every single deletion and every combination of the seven specified replacements within each organism, with and without the less comparable rows. None is a new worldwide prevalence estimate. Alternative rows at references 78 and 81 assume no overlap with included patients. The different analyses of the Brazilian material in references 12 and 48 make independence uncertain.

## Which sex had more positive tests?

If a study lists M men, W women and A positive tests, the number of positive men can range from max(0,A − W) to min(A,M). Add those bounds only for rows whose two sex counts sum to the sample size. These are logical limits, not confidence intervals. They show how much information the tables leave out.

Eight original sources provide examples of cancer-specific F results by sex. For sources with separately reported high and low positive groups I combined both positive groups. Reference 40 uses the authors’ positive classification and reference 67 includes the two cancer groups only. These examples are a selected subset with different assays. I convolved the exact hypergeometric probabilities for the number of positive men in each study, conditional on its margins. The two-sided test adds probabilities of totals no more likely than the observed total. The common odds ratio uses the Mantel–Haenszel cross-products. Each omission is shown. The subset cannot settle the question for the entire literature.

## Did a later article measure both bacteria together?

Paduraru et al. cite this synthesis for joint enrichment, particularly in advanced cancers. The two prevalence summaries do not contain that comparison. In reference 54 the first workbook encodes positive tests in green. Read the two mean-result cells per tumor, match patient identifiers to nonmalignant tissue and compare the counts of tumors positive for both by stage. The paired test conditions on the number of discordant pairs. It examines a different question from a Fisher test of co-occurrence within tumors.

In reference 2 the patient supplement records the toxin-associated subset of B. fragilis. It does not give each person’s result for the entire species. I kept that comparison separate. All these checks are exploratory, use the printed classifications and lack adjustment for the many possible comparisons. Co-detection alone does not locate the organisms in the same cells or establish a cooperative biological effect.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [drev/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11808969.1/PMC11808969.1.pdf)
- [drev/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11808969.1/PMC11808969.1.xml)
- [drev/12876_2025_3664_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11808969.1/12876_2025_3664_MOESM1_ESM.docx)
- [sam2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8963412.1/PMC8963412.1.xml)
- [sam5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10701916.1/PMC10701916.1.xml)
- [sam37/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5458249.1/PMC5458249.1.xml)
- [sam39/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9615364.1/PMC9615364.1.xml)
- [sam40/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9576466.1/PMC9576466.1.xml)
- [sam44/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8628381.1/PMC8628381.1.xml)
- [sam48/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6727361.1/PMC6727361.1.xml)
- [sam54/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/PMC6489238.1.xml)
- [sam58/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8511250.1/PMC8511250.1.xml)
- [sam65/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11234499.1/PMC11234499.1.xml)
- [drprev/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10356651.1/PMC10356651.1.xml)
- [sam69/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9798702.1/PMC9798702.1.xml)
- [sam70/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9198081.1/PMC9198081.1.xml)
- [sam73/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11093030.1/PMC11093030.1.xml)
- [sam77/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6978650.1/PMC6978650.1.xml)
- [sam81/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7859180.1/PMC7859180.1.xml)
- [sam2/Table_1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC8963412.1/Table_1.docx)
- [sam44/12967_2021_3154_MOESM2_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC8628381.1/12967_2021_3154_MOESM2_ESM.xlsx)
- [sam54/12885_2019_5571_MOESM1_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/12885_2019_5571_MOESM1_ESM.xlsx)
- [drev/narii22535156.pdf](https://ndownloader.figshare.com/files/39998441)
- [drev/narii22535153.pdf](https://ndownloader.figshare.com/files/39998438)
- [drev/narii22535150.pdf](https://ndownloader.figshare.com/files/39998435)
- [drev/narii22535147.pdf](https://ndownloader.figshare.com/files/39998432)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, scipy 1.15.3, numpy 1.26.4, openpyxl 3.1.5, PyMuPDF 1.25.1.

```sh
python -I audit.py drev sam2 sam5 sam37 sam39 sam40 sam44 sam48 sam54 sam58 sam65 drprev sam69 sam70 sam73 sam77 sam81
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
