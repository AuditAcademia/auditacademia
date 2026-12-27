# The paper says 52%. Its own analysis notebook gives 63.9%.

Comprehensive Characterization of Cancer Driver Genes and Mutations
[PMID 29625053](https://pubmed.ncbi.nlm.nih.gov/29625053/)

## Count the pairs first

Use the [authors’ 2017 repository](https://github.com/vanallenlab/2017-tcga-mc3_phial/tree/5c5d704f43f2ae3ec51fd916c6022ed823650885). The last cell of the combined notebook divides the sum of samples with a putatively actionable finding by 8,775. Its stored result is 0.639. Separately sum the two specific fields for small changes and copy number per row and count positive sums. The three disjoint counts are 2,510, 1,774 and 1,325. Total 5,609. Counting biological relevance as well gives 7,031. The paper distinguishes an alteration-type match from a gene-only match.

The notebook filters three sequence categories and explicitly counts two in its sample loop. The README groups a third category under potential actionability. In all 8,775 released rows the two assigned counts add up to the sequence total. This leaves no visible residual to resolve the percentages. The database and raw variant-by-variant assignment files would be needed to verify upstream labelling. I inspected stored notebook cells as text and did not run them.

The sample summary, its independent recount by cohort, the tissue table, the article's 99 rectangle heights and all 33 truncated labels agree. For the heights, read the published vector PDF using the axis ticks for scale. Multiply each height by that cohort’s n. Recover each stack both as a whole and component by component. Every component is within 0.021 of an integer. With just truncated labels L and n the allowable counts run from ceil(nL/100) through ceil(n(L+1)/100) minus one. The range across cohorts is 5,582–5,639.

The unweighted mean across the 33 underlying fractions gives 57.35% with sample SD 26.74 percentage points. Using displayed labels gives 56.88% and 26.73. Neither calculation estimates how many people respond to treatment. A resistance prediction can count as actionable. The May 2017 TARGET list, Figure 6 and the August correction to Figure S7 have different functions.

## Cross-checks independent of the chart

1. Compare the NCI identifiers through participant, specimen type and vial, reporting totals only. Inspect the cohort flow from 10,295 inputs and 10,224 participant prefixes through 9,423 quality-eligible samples and 9,079 discovery samples. Count exclusions according to Table S6. Recover the tissue-specific high mutation cutoffs, compare 344 observed counts with Table S5, and independently match the seven-table workbook and mutation counts to MC3. The tables and variant counts use distinct definitions of a qualifying mutation.
2. Compare eight gene-caller result archives and the printed weights. The initial model uses the paper’s thresholds, the e-Driver archive instructions and the MuSiC PASS field, the larger weighted COAD or READ score and no CompositeDriver UCEC vote when no tissue file was identified. The variations are exploratory. Seven official scores remain unmatched even in the closer reconstruction. A unique historical run cannot be inferred. For the erratum, compare the original labels and manual transcription of the corrected graphic. The complete names and differences are in the output.
3. Keep the updated sequence and structure flags fixed when varying the list of eligible genes. Match the resulting distinct candidates by gene, transcript and protein change to the public mutation file. For Figure S5E tabulate explicit positives, likely neutral, inconclusive and missing OncoKB labels separately. The small neutral-only interval assumes independent records and illustrates the available precision. These labels are neither a random population nor definitive biological truth.
4. For the assay comparison use the Mutations sheet of Ng et al. Match gene and protein change exactly after adding the p. prefix. No aliases or inferred transcript shifts. Of 1,049 entries, 923 are missense. There are 354 exact matches and no duplicate matching keys. Count the consensus activating category separately from non-informative or conflicting readouts. The paper may have used a different transfer file or rule. The crossed labels do not establish that a specific published result was wrong.
5. Compare nonoverlapping groups with exactly one, two or three approach flags. Condition on the gene, group sizes and number with an activating call within that gene. Sum hypergeometric distributions by convolution. Use probability ordering for the two-sided tail. This sensitivity test treats labels as exchangeable within gene. Selection of tested changes, correlated tools, related positions and multiple exploratory comparisons constrain interpretation.
6. The later pancreatic study cites Bailey at reference 32. Intersect exact symbols with its 250-gene list. Combine the recorded census membership, the reference 32 flag and either Broad list at q ≤ 0.10. Then replace the flag with the stated pancreatic, lung adenocarcinoma or pan-cancer contexts. Count all and functional calls as defined in the script. The 2016 Broad tables recover the stated list sizes. This reconstruction need not be the original list. The original workflow, release, alias map and treatment of zero-count genes remain unresolved.
7. For the 15 primary tumours read the six short-survival columns from the left of Figure 2B. Their two S5A totals are 428 and 105, and their S5B totals are 844 and 235. Exactly one of 5,005 splits is consistent with those totals. Reuse that split without publishing any patient codes. Compare the absolute group mean difference with every allocation of six of 15, including ties. Also compare above-median proportions with two-sided Fisher tests. These are descriptive, post hoc sensitivity checks. No survival model was refitted.

The release includes several hundred MB of compressed aggregate research inputs. Only the calculations and aggregate results are distributed here. Source and downstream observations, corrections and ratings are in review.json. The correction changed the reference to Figure S6 and the Figure S7 display. No correction to Figure 6A was identified.

## NCI data files

Place the files below in a separate journal directory next to bailey18, without unpacking the archives. The script reads tabular contents. It does not import or run the downloaded tools.

- [journal/gdc-manifest.tsv](https://gdc.cancer.gov/system/files/public/file/PanCan-Driver_Open_GDC-Manifest.txt)
- [journal/Mutation.CTAT.3D.Scores.txt](https://api.gdc.cancer.gov/data/6c84b360-04d5-4985-a1a7-c0117222d60c)
- [journal/CHASM.tar.gz](https://api.gdc.cancer.gov/data/69e12079-9fc0-4fe4-9c09-1ed5b8c8e29d)
- [journal/CanDrA.tar.gz](https://api.gdc.cancer.gov/data/eea71a34-07b9-4225-9909-6ce90e16dae1)
- [journal/CompositeDriver.tar.gz](https://api.gdc.cancer.gov/data/bee64811-952a-4fac-b011-9cd28c0bd8d1)
- [journal/DriverNet.tar.gz](https://api.gdc.cancer.gov/data/d665ddfb-8caf-46bf-ad6a-c0ccaa16f502)
- [journal/HotMAPS.tar.gz](https://api.gdc.cancer.gov/data/b9207940-3463-4b2d-b3e7-d8043d5fcee5)
- [journal/HotSpot3D.tar.gz](https://api.gdc.cancer.gov/data/5609e89c-7935-427b-a828-3aa3ff814cee)
- [journal/MuSiC.tar.gz](https://api.gdc.cancer.gov/data/3b75b24b-4618-48bb-89fd-1bcae54934d7)
- [journal/MutSig2CV.tar.gz](https://api.gdc.cancer.gov/data/2e8d4650-5498-4288-a461-23667ff553e2)
- [journal/MutationAssessor.tar.gz](https://api.gdc.cancer.gov/data/f90cf077-9281-4897-8575-c63194b93b80)
- [journal/OncoIMPACT.tar.gz](https://api.gdc.cancer.gov/data/006ce014-e113-4d61-a944-bcc03661a84a)
- [journal/OncodriveCLUST.tar.gz](https://api.gdc.cancer.gov/data/bea607fe-0d7e-4a7a-a839-84f5ba0ee4ff)
- [journal/OncodriveFML.tar.gz](https://api.gdc.cancer.gov/data/12c99bfe-ec49-4c99-994a-1000a33280c9)
- [journal/PolyPhen2.tar.gz](https://api.gdc.cancer.gov/data/94901535-5cd3-437a-8c6e-807d6f303d70)
- [journal/SIFT.tar.gz](https://api.gdc.cancer.gov/data/5931690d-73ad-40b8-9b01-8f6509dd9900)
- [journal/VEST.tar.gz](https://api.gdc.cancer.gov/data/0f67d35e-47ad-40fa-95ec-5fe5759f4b1e)
- [journal/e-Driver.tar.gz](https://api.gdc.cancer.gov/data/5bd22660-40a1-42ac-a791-0a8c5ef8f978)
- [journal/e-Driver3D.tar.gz](https://api.gdc.cancer.gov/data/bc3f758e-3576-419e-b5eb-1c7d223976c9)
- [journal/fathmm.tar.gz](https://api.gdc.cancer.gov/data/5789de17-caf6-443b-a5d8-203de70ccb60)
- [journal/transFIC.tar.gz](https://api.gdc.cancer.gov/data/a42322df-6550-4bfd-b7d6-fe47d17857f6)
- [journal/2020plus.tar.gz](https://api.gdc.cancer.gov/data/5fa7121d-2f4b-40e5-822d-7b5c037a7641)
- [journal/3DHotSpots.org.tar.gz](https://api.gdc.cancer.gov/data/376050a4-3997-4d8f-8038-b509164ca3b7)
- [journal/ActiveDriver.tar.gz](https://api.gdc.cancer.gov/data/357d9cf5-b0ee-4a6e-851f-a58ff9ec716d)
- [journal/gdc-general-open.tsv](https://gdc.cancer.gov/system/files/public/file/PanCan-General_Open_GDC-Manifest_2.txt)
- [journal/mc3.v0.2.8.PUBLIC.maf.gz](https://api.gdc.cancer.gov/data/1c8cfe5f-e52d-41ba-94da-f15ea1337efc)
- [journal/merged_sample_quality_annotations.tsv](https://api.gdc.cancer.gov/data/1a7d7be8-675d-4e60-a105-19d4121bdebf)
- [journal/gdc-tissue-source-site-codes.html](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tissue-source-site-codes)

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [bailey18/article.pdf](https://repositori.upf.edu/bitstreams/b731f06a-da17-46bf-ad46-e4f38289dd39/download)
- [bailey18/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6029450.1/PMC6029450.1.xml)
- [bailey18/NIHMS948705-supplement-1.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-1.pdf)
- [bailey18/NIHMS948705-supplement-2.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-2.pdf)
- [bailey18/NIHMS948705-supplement-3.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-3.pdf)
- [bailey18/NIHMS948705-supplement-4.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-4.pdf)
- [bailey18/NIHMS948705-supplement-5.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-5.pdf)
- [bailey18/NIHMS948705-supplement-6.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-6.pdf)
- [bailey18/NIHMS948705-supplement-7.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-7.pdf)
- [bailey18/NIHMS948705-supplement-8.xlsx](https://www.ebi.ac.uk/biostudies/files/S-EPMC6029450/NIHMS948705-supplement-8.xlsx)
- [bailey18/erratum.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8045146.1/PMC8045146.1.pdf)
- [bailey18/synthesis.pdf](https://compbio.hms.harvard.edu/publications/pdf/1-s2.0-s009286741830237x-mainext.pdf)
- [bailey18/pmid-29533785.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5926201.1/PMC5926201.1.xml)
- [bailey18/NIHMS940011-supplement-2.xlsx](https://www.ebi.ac.uk/biostudies/files/S-EPMC5926201/NIHMS940011-supplement-2.xlsx)
- [bailey18/ph17-TCGA_Cohort_Combined_-_PA.ipynb](https://raw.githubusercontent.com/vanallenlab/2017-tcga-mc3_phial/5c5d704f43f2ae3ec51fd916c6022ed823650885/TCGA%20Cohort%20Combined%20-%20PA.ipynb)
- [bailey18/ph17-sample_summary.txt](https://raw.githubusercontent.com/vanallenlab/2017-tcga-mc3_phial/5c5d704f43f2ae3ec51fd916c6022ed823650885/reference/summary/sample_summary.txt)
- [bailey18/ph17-tissue_summary.txt](https://raw.githubusercontent.com/vanallenlab/2017-tcga-mc3_phial/5c5d704f43f2ae3ec51fd916c6022ed823650885/reference/summary/tissue_summary.txt)
- [bailey18/ph17-TARGET_db_v1.4.2_05312017.txt](https://raw.githubusercontent.com/vanallenlab/2017-tcga-mc3_phial/5c5d704f43f2ae3ec51fd916c6022ed823650885/reference/target/TARGET_db_v1.4.2_05312017.txt)
- [bailey18/ph17-README.md](https://raw.githubusercontent.com/vanallenlab/2017-tcga-mc3_phial/5c5d704f43f2ae3ec51fd916c6022ed823650885/README.md)
- [bailey18/barcodes.html](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)
- [bailey18/codes.html](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes)
- [bailey18/cambridge.html](https://www.cambridge.org/core/journals/philosophy-of-science/article/concepts-of-actionability-in-precision-oncology/1647196A542DBA7084C9B75BC61C1D30)
- [bailey18/pdac.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7760784.1/PMC7760784.1.pdf)
- [bailey18/pdac.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC7760784.1/genes-11-01391-s001.zip)
- [bailey18/PAAD-2cv.html](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/PAAD-TP/MutSigNozzleReport2CV/nozzle.html)
- [bailey18/LUAD-2cv.html](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/LUAD-TP/MutSigNozzleReport2CV/nozzle.html)
- [bailey18/PAAD-sig.tsv](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/PAAD-TP/MutSigNozzleReport2CV/sig_genes.txt)
- [bailey18/LUAD-sig.tsv](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/LUAD-TP/MutSigNozzleReport2CV/sig_genes.txt)
- [bailey18/PMC6070353.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6070353.1/PMC6070353.1.xml)
- [bailey18/review-pm.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=41101085&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3, openpyxl 3.1.5, pandas 2.2.3.

```sh
python -I audit.py bailey18 journal
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
