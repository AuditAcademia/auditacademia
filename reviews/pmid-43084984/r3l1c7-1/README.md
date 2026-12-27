# Singh’s progression curve matches 49 of 287 high-burden cases. The 50th has no follow-up time.

Bacterial burden in colorectal tumours associates with proteogenomic and clinicopathological features: a retrospective cohort study with ex vivo validation
[PMID 43084984](https://pubmed.ncbi.nlm.nih.gov/43084984/)

## The unexplained break in follow-up

The all-patient progression plot is the exception among twelve curves. It has 48 high-group time marks. Table S1 linked to the public clinical file gives 228 distinct positive times for that group. The red curve ends near month 64, before a high-burden subgroup curve in the same figure. The high group has another 16 people with follow-up beyond that point.

Sort the cases above 9.22556 reads per million by TCGA patient barcode. The first recorded time error is in position 50. The 49 before it, plus 283 lower-burden cases, give exactly the published rounded hazard ratio and log-rank P. Only that first window among 239 windows of 49 timed high cases matches all the marks on both axes. I found the window after inspecting the data. This comparison identifies a pattern and cannot tell us how the figure was made.

| Progression interval | High, events / people | Low, events / people | Hazard ratio (95% CI) | Log-rank P |
|---|---|---|---|---|
| Match to Figure 3A | 15/49 | 82/283 | 0.920 (0.529–1.600) | .76890 |
| All with positive time | 70/287 | 82/283 | 0.798 (0.580–1.098) | .16432 |
| Include recorded day zero | 75/296 | 83/297 | 0.847 (0.619–1.158) | .29635 |

These are descriptive event counts over unequal follow-up. The hazard ratios use event times and censoring. The all-patient results remain inconclusive. The other eleven curves use the complete positive-time sets. Across all twelve reconstructions, the 1,586 small marks match within 3.3 days horizontally and 0.0009 in survival vertically. They include events as well as censoring. A distinct mark need not represent just one patient.

The caption's 594 matches the number with an event indicator. One has no time and 23 have zero time for progression, including six events. A different decision on day zero changes the estimate. I used the clinical resource's progression-free interval as the public counterpart to the paper's progression-free survival. The matched points identify the unadjusted plot and test. They do not establish which rows were used in the separate adjusted models.

## What the second measurement establishes

The high-instability group had a higher median bacterial reading (33.99 versus 7.46). The direction recurs in the independent tumor series. Table S3 excludes the 20 normal controls. The two-tumor-group test cannot reproduce a post hoc comparison involving those controls. For the 383 gastric samples I also checked detection alone and nonzero values alone. Both contrasts favor the same direction. In S2A, the reported correlation and P come from 152 usable pairs. The caption counts 162 whole-genome results.

In Figure 2Q, I used complete subtype, high methylation and instability labels, the log of burden plus 0.01 as illustrated in S2, and ordinary least squares. This comes close to the displayed contrasts. Three separate comparisons to CMS1 give P = .137, .723 and .717. Testing those coefficients jointly gives P = .0357 and the instability term gives .0211. Both become .0535 under Benjamini–Hochberg across these three classifications. At offset 0.1 the corresponding adjusted values are .0469 and .0428. The test families and offsets are sensitivity choices. Neither run accounts for earlier variable screening.

## Which molecular signals travel

The 2024 IntOGen COAD, READ and COADREAD union provides 96 candidate genes. I counted people with any MC3 row under each exact symbol, including silent and noncoding records. The 554 patients include 518 with a known instability label and 446 with stable tumors. Adding 0.1 before the base-ten log produces one-to-one matches in all three gene plots for 92 candidates at a 0.1 PDF point tolerance. I did not identify a full match for AFDN, PCBP1, SOCS1 or TBX3. The file versions, gene definitions and offset are a numerical reconstruction. The narrower coding and splice subset is a sensitivity check. A carrier label says nothing about whether the variant drove the tumor.

Among all plotted markers, the three gene panels show 24/96, 4/96 and 7/94 nominal P values below .05. Applying Benjamini–Hochberg separately within each panel leaves 10, 0 and 0. For signature panels D–F the counts go from 7, 3 and 4 to 5, 0 and 0. These results survive moving every height by 0.1 point. Figure 4 explicitly displays unadjusted P values. The correction tests how much support survives looking across the display. A larger unseen test family could give different results.

The signature check uses the usual two-sided t approximation for Spearman correlations. At the printed sample sizes, the highlighted correlations predict smaller P values than the plotted heights. The script inverts each pair and includes printing tolerance. The per-signature samples, treatment of ties and exact test are unknown. No observed sample count is inferred from the inversion.

Across 550 tumors the inflammatory RNA signal includes IL1B and IL8. MIF is weak at RNA level, but the protein signal survives. In 416 cases with protein values, B7-H4 has P = .000844 and B7-H3 has P = .337. The text names B7-H3, the graph labels B7-H4. I used the public TCPA matrix, which reproduces the 366 and 63 subgroup counts. Protein availability differs by marker. I cannot establish the authors' precise protein release, transformations or feature exclusions. For RNA I used log10(expression + 1), for proteins the distributed values, and for burden log10(reads per million + 0.1). Marker models include instability, then estimated purity. Bulk tissue measurements alone cannot locate the signals inside tumor cells or assign a causal direction.

## Scope and independent check

I checked all three released tables and the article and supplement. I did not reproduce raw sequencing, image quantification, microbial taxonomic calls, the metabolic model or the original full statistical pipeline. No study code was executed. The signature and protein findings require the study-specific inputs to settle. The primary results are derived from public data. The scripts print aggregates only.

For a separate survival calculation, [extract.py](extract.py) reads the two spreadsheets with the Python standard library. It sends the public records locally to [check.R](check.R), which uses the survival package. From the folder containing the inputs below, run `python -I extract.py limet1 | Rscript --vanilla check.R`. Compare the [R results](R-results.txt). This is an independent implementation in the same audit. It does not count as an AI Peer View.

The full check reads two large PanCancer Atlas files, approximately 2.64 GB together. The quick survival check needs only mmc2.xlsx and TCGA-CDR-SupplementalTableS1.xlsx.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [limet1/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833458.1/PMC13833458.1.pdf)
- [limet1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833458.1/PMC13833458.1.xml)
- [limet1/mmc1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833458.1/mmc1.pdf)
- [limet1/mmc2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833458.1/mmc2.xlsx)
- [limet1/TCGA-CDR-SupplementalTableS1.xlsx](https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81)
- [limet1/clinical_PANCAN_patient_with_followup.tsv](https://api.gdc.cancer.gov/data/0fc78496-818b-4896-bd83-52db1f533c5c)
- [limet1/mc3.v0.2.8.PUBLIC.maf.gz](https://api.gdc.cancer.gov/data/1c8cfe5f-e52d-41ba-94da-f15ea1337efc)
- [limet1/IntOGen-Drivers-20240920.zip](https://www.intogen.org/download?file=IntOGen-Drivers-20240920.zip)
- [limet1/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv](https://api.gdc.cancer.gov/data/3586c0da-64d0-4b74-a449-5ff4d9136611)
- [limet1/TCGA_mastercalls.abs_tables_JSedit.fixed.txt](https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5)
- [limet1/TCPA_TCGA_RPPA500.zip](https://tcpaportal.org/rppa500/_design/basic/download/TCPA_TCGA_RPPA500.zip)
- [sg27/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5961503.1/PMC5961503.1.xml)
- [sg27/NIHMS962902-supplement-2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC5961503.1/NIHMS962902-supplement-2.xlsx)
- [sg27/NIHMS962902-supplement-3.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC5961503.1/NIHMS962902-supplement-3.xlsx)
- [sg27/NIHMS962902-supplement-4.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC5961503.1/NIHMS962902-supplement-4.xlsx)
- [li32/liw.html](https://bpgweb.azurewebsites.net/1007-9327/full/v22/i11/3227.htm)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, statsmodels 0.15.0, pandas 2.2.3, openpyxl 3.1.5, PyMuPDF 1.25.1, beautifulsoup4 4.14.3, lxml 5.3.0.

```sh
python -I audit.py limet1 sg27 li32
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
