# Does the difference between low and high grades pass the paper’s test?

Detection of Fusobacterium nucleatum in Patients with Colitis-Associated Colorectal Cancer
[PMID 37468740](https://pubmed.ncbi.nlm.nih.gov/37468740/)

The study detects bacterial DNA in colon specimens. UC denotes ulcerative colitis without dysplasia in this comparison. LGD and HGD are low- and high-grade dysplasia. CAC is cancer associated with colitis and sCRC is sporadic colorectal cancer. Each row below describes different patients.

## One probability, two comparisons

Six of 31 dysplasia samples are positive. Under equal detection probabilities and conditioning on the margins, the number k in low grade has weight C(16,k) times C(15,6−k). For k from zero through six the weights are 5,005, 48,048, 163,800, 254,800, 191,100, 65,520 and 8,008. The observed k is one. Add the weights no larger than 48,048 and divide by 736,281 to get 0.08293. A one-sided test in the reported direction uses only k of zero or one. The program also gives two unconditional tests and uncorrected Pearson probabilities. Its test of a single changed label is hypothetical.

The contrast against CAC instead gives 0.02079. A misplaced label could explain 0.021. Neither the calculation nor a visual inspection of Figure 3 locates the source of the error. The printed P of 0.000 for LGD against CAC also conflicts with that comparison. I read 0.000 as a rounded value. Other comparisons including UC versus CAC really do round that low. I used Holm adjustment across all 15 possible pairs as a sensitivity check. That family does not include the secondary age and sex comparisons.

## How strong is the broader association?

I assigned scores 0, 1, 2 and 3 to UC, LGD, HGD and CAC. I kept the number positive and each diagnosis count fixed within each stratum. A dynamic program sums the number of ways to assign the observed number of positives to each possible score. It then convolves those counts across strata. The two-sided P sums both tails at least as far from the conditional mean in absolute score units. I also dropped UC and scored the other groups 0, 1 and 2. The assumptions are independent patients, exchangeability within strata under the null and equal score spacing. A score step represents a change in category. It has no units of elapsed time.

Table 1 supplies the age-by-sex counts in groups 2 to 6. The control margins for age and sex separately follow by subtraction. No joint control distribution is needed. For the age check I assign 0 to ages through 40 and 1 to older ages and repeat the test within each diagnosis. The older count is almost exactly its conditional expectation. Five patients aged 40 or younger are in groups 3 to 6, so this is weak evidence about age within those groups.

## Figures and supplement

The program uses the two grayscale images on PDF page 7. I read the x coordinates of the bars and y coordinates of the tick marks. A one-pixel adjustment puts the edge near the center of the ink line. In Figure 3 the sCRC bar rises 205 pixels over a 386-pixel interval. The distance from 18/32 is about 12 pixels. Even changing the estimated height and the axis span by two pixels each gives 52.3% to 53.9%. The first five bars differ from the table by less than two pixels. The printed sex denominators in Figure 4A give an alternative allocation of one LGD sample. Both alternatives in the sex check are arithmetic illustrations.

Table S1 contains nine percentages. Tables S3 to S5 use standard deviations consistent with dividing by the number of observations. The S5 all-sample signal mean for the positive tests differs from weighting each group mean by its number of positives. That assumes equal weight per patient and the Table 1 counts. The lab export could show a different weighting.

For each Table S2 comparison the script uses independent binomial samples and an exact one-sided Fisher rejection region at 0.05. It sums the probability of rejection at the printed size per arm and one smaller. Using Table 1's rounded rates, all 15 rows cross 80% at this local step. This checks numerical compatibility. It does not date the choice of alternatives, establish a global minimum in a discrete test or supply new information about an observed P value.

## Changing one row in a later review

Sameni et al. Table 1 lists 40/177 for reference 67. The Results count 40 positives in the full tissue series. The Discussion explicitly counts 33/70 among cancers. I fit a logit inverse-variance random-effects model with a DerSimonian–Laird variance estimate to the 40 printed rows. It matches Figure 2A. I then replaced only this one row. The fixed-effect output is provided separately. The remaining inputs are held as printed for this calculation. It estimates the influence of one extraction decision and does not validate other source rows.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [drprev/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10356651.1/PMC10356651.1.pdf)
- [drprev/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10356651.1/PMC10356651.1.xml)
- [drprev/284_2023_3398_MOESM1_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10356651.1/284_2023_3398_MOESM1_ESM.docx)
- [drev/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11808969.1/PMC11808969.1.xml)
- [drev/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11808969.1/PMC11808969.1.pdf)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1.

```sh
python -I audit.py drprev drev
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
