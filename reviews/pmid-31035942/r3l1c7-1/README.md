# B. fragilis appeared in 40 adjacent samples and 27 tumors from the same 76 people

The presence of bacteria varies between colorectal adenocarcinomas, precursor lesions and non-malignant tissue
[PMID 31035942](https://pubmed.ncbi.nlm.nih.gov/31035942/)

The strongest internal comparison uses 76 people who each provided tumor and adjacent tissue. The authors saw more B. fragilis detections in adjacent tissue and said so in Results. The abstract groups those rates together. A separate issue concerns how a 2021 survival synthesis used the Danish data.

## From calls to paired counts

F denotes F. nucleatum and B denotes B. fragilis. In File 1 green indicates a positive call. Yellow denotes a nonspecific result counted as negative. I took the recorded means and flags and matched the labels across Files 1–3. File 1 lists 99 tumors, 76 eligible adjacent samples, 96 adenomas and 104 diverticular samples. The script compares chart pixels with flags in Figures 1 and 5. On PDF page 10 the B call for K016R differs from both spreadsheets. I test that change separately. Four complete triplets have means equal to the mean of the lower two readings. The worksheets do not explain each decision.

For paired binary calls I conditioned on the number of discordant pairs and used two equal tails. The independent comparisons use Fisher's exact test. For strata I convolved the conditional hypergeometric distributions and counted deviations at least as far from the null expectation as observed. Sparse overlap changes the comparison. These exploratory contrasts do not give a common treatment effect. Figure 1c uses the difference in mean reference minus target among detections. I show paired and unpaired summaries separately.

## Abundance and selection

File 4 is checked for its number of records only. File 5 supplies the processed counts. I excluded controls from patients and reconstructed the five low-count exclusions. Both axes of the constrained ordination are also expressed as fractions of total variation. Count the ten selected tumor and adjacent pairs once for the sampling calculation. The all-right probabilities assume uniform draws without replacement from two hypothetical lists. The authors' sampling frame and strata are unknown. I noticed the imbalance after examining the file.

Run the independent abundance sensitivity analysis with R 4.6.1 and DESeq2 1.52.0 after saving the same inputs.

```sh
Rscript --vanilla abundance.R sam54
```

[Code](abundance.R) and [results](abundance-results.txt) compare named genera with unassigned rows retained separately, alternate scaling, removal of all units seen in either blank and six matched pairs. No row is positive in all 35 specimens. I use positive-count or library-size factors, local dispersion, no independent filtering, no outlier exclusion and Benjamini–Hochberg adjustment within a contrast. In the same six pairs the number of rows with adjusted P below 0.01 changes from 63 to 2 when a patient term is added. The exact sign swaps in Python test differences in proportions and ask a different question. These are new fits. The published design, filtering and software environment are incompletely specified. Shared labels alone cannot prove contamination.

## Time to death

Follow File 1 to month 60. I used a dash for no recorded event, excluded unknown follow-up and checked the curves against the last visible lines in Figure 2a. For new lesions I tried alternative definitions including and excluding deaths. One blank adenoma entry gets a separate omission check. The script implements the log-rank statistic, two tie rules for the Cox partial likelihood and all single-person omissions for tumor F and death, with a cross-check in lifelines. With no early losses, at every event the smallest possible positive fraction at risk is 24/94, after five positive deaths and no other deaths. Under equal hazards the total expected positive deaths must exceed five. The unadjusted direction therefore cannot come from the order of those deaths alone.

For Huangfu et al., copy the log hazard ratios and standard errors from Figure 2 in printed order. A is overall survival. The body and panels B and C disagree on the other endpoints. I combine the printed values by inverse variance and change only the Danish entry. I use the unadjusted Efron estimate for A. Alternatives for C illustrate sensitivity only. This does not identify which data the later reviewers extracted or validate the other rows.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [sam54/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/PMC6489238.1.pdf)
- [sam54/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/PMC6489238.1.xml)
- [sam54/12885_2019_5571_MOESM1_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/12885_2019_5571_MOESM1_ESM.xlsx)
- [sam54/12885_2019_5571_MOESM2_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/12885_2019_5571_MOESM2_ESM.xlsx)
- [sam54/12885_2019_5571_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/12885_2019_5571_MOESM3_ESM.xlsx)
- [sam54/12885_2019_5571_MOESM4_ESM.fa](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/12885_2019_5571_MOESM4_ESM.fa)
- [sam54/12885_2019_5571_MOESM5_ESM.txt](https://pmc-oa-opendata.s3.amazonaws.com/PMC6489238.1/12885_2019_5571_MOESM5_ESM.txt)
- [fnprog/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.pdf)
- [fnprog/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.xml)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, openpyxl 3.1.5, PyMuPDF 1.25.1, Pillow 12.0.0, pandas 2.2.3, scipy 1.15.3, numpy 1.26.4, lifelines 0.30.0.

```sh
python -I audit.py sam54 fnprog
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
