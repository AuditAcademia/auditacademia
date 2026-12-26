# Greathouse reports seven never-smokers. The squamous lung cancer plot alone shows ten.

Interaction between the microbiome and TP53 in human lung cancer
[PMID 30143034](https://pubmed.ncbi.nlm.nih.gov/30143034/)

Start with Figure 3. If the overall plot includes every never-smoker, every point in its histology split has to fit there. The NCI labels fail both a count check and a height check.

## How to inspect the figures

The script counts each filled blue marker once. It ignores the separate outline. I used the centers of the marker boundaries and the axis ticks for each plot, since the scales differ. The ten blue markers in Figure 3b's never-smoker panel occupy distinct positions. The highest two are near 0.039 and 0.192. The largest of the nine overall never-smoker markers in Figure 3a is near 0.002. None of the corrected file's 47 squamous tumors is within 0.020 of the first high value. For comparison, all 36 current and former squamous markers match the sorted corrected values within 0.00074. The 0, 1, 2 interpretation of smoking codes is conditional on the table totals, pack-years and these matches. I left 3 and 7 separate.

For the Figure 4 heatmaps I inferred a uniform grid from the PDF rectangles and their widths. Some parts of the page are gradient fills. I sampled the centers of grid cells at two resolutions and checked each color against the legend. Both readings agree on all 11 tracks. Color bins lose information. Rank tests of bin numbers cannot recover ranks within a bin. Columns with recorded smoking status or complete covariates could be a subset.

## What can fit the corrected file

The authors report a depth of 5,500 per sample. In the replacement file all five abundance columns in 47 squamous tumors fall on this exact grid. Comamonas has 712 units in total. A finite ratio with the paper's 35 and 11 subjects requires at least one unit in the denominator group. The largest possible ratio is (711/35)/(1/11) = 223.457. That is 7.804 on the log₂ scale. An all-zero denominator gives no finite ratio. The code takes each possible omission, then uses a bit for every reachable total in 11 records to test both ordinary and log ratios. The five individual best matches need not use the same membership.

The raster edge and the vector start of the error bar give slightly different readings because of stroke thickness. The Comamonas bar is about 14 on either reading. A plain ratio comes closer. Read that way, the Klebsiella and Polaromonas bars below one would indicate lower mean abundance. Neither scale resolves all the text. An omitted transformation, different input file or different number of subjects would change the bound.

## What a public TP53 check can recover

For each cBioPortal study I limited eligibility to its sequenced list, matched the patient portion of the public identifiers to the tumor rows of Additional file 6 and counted a person once. The primary reconstruction uses the profile for reference 31 and the adenocarcinoma publication profile. The duplicate tumor person's two values were averaged. Both single-record choices are also shown. An absent event in these files is a non-call, without a guarantee that the tumor is wild-type. These downloads are versioned here by date and digest. Later API queries can return revised records.

I tested all 255 nonempty include/exclude combinations of the eight TP53 event classes in each historical squamous profile. The four class rules in the publication profile and three in the legacy profile that yield 118 calls fail to reproduce five significant increases. The code also bounds every possible restriction of the 148 publication-profile calls to 118. To maximize the Klebsiella ratio, place the 30 lowest available values from those calls in the comparison group. The mean ratio is at most 3.342, while a log₂ bar above 3 requires more than eight. Even that threshold needs at least nine people without current calls reclassified as positives, under the same matched population. An unrestricted group allocation can reach eight.

When I combine 177 squamous and 230 adenocarcinoma patients, five two-sided Mann–Whitney comparisons pass Benjamini–Hochberg at 0.05 across the five groups. The largest adjusted P is 0.0491. The squamous fractions are 148/255 and 29/152 by TP53 call. Assigning every patient the average for their histology alone gives an Acidovorax mean ratio of 2.38. The measured pooled ratio is 2.16. The paper itself goes on to report a stronger comparison within squamous tumors. The public reconstruction fails to reproduce that step. It does not establish that the authors pooled by mistake.

## A different way to group the same samples

The NCI Genomic Data Commons barcode guide identifies the penultimate field as plate. Among 34 tumor plate codes, only six contain both histologies. Within each of these six plates, I computed each observation’s midrank, doubled it and subtracted n + 1, with n equal to that plate’s size. I summed those centered scores for squamous tumors. I enumerated the null distribution by counting subsets of the right size on each plate and multiplying the six count polynomials. The two-sided P value counts all assignments at least as far from zero. It presumes exchangeability within plates. The output includes a normal approximation and separate corrections across the eight named genus columns and ten Table S6 species. These post hoc tests do not reproduce the original multivariable adjustment.

The plate comparison changes which patients can be compared. Removing one plate, A262, raises the restricted mean ratio from 0.90 to 1.16. Removing only the five highest-average plates by design also leaves a pooled rank difference. These are sensitivities, with no evidence sufficient to attribute the entire result to processing.

## Other checks

The replacement spreadsheet belongs to the [2020 correction](https://doi.org/10.1186/s13059-020-01961-0). I kept the earlier file for comparison only. All nine Table S7 means and frequencies reproduce using the 343 rows including background. I transcribed the Table S5 intervals and checked the displayed P values against two possible nulls. For Table S6 I compared the direction of each printed odds ratio to the text and located all ten species columns. The script also decodes the supplement movie. Red pixel counts are a stream check, with no inference about cell infection from a pixel threshold.

The study has no published row-by-row TP53 key in those workbooks. The supplementary S11 coefficient check uses the printed standard error. Patient-level adjustment and a replay of the original sequencing pipeline are outside what the files support. For the citation check, compare Leng et al. reference 8 with the [Robles abstract PR07](https://doi.org/10.1158/1557-3265.aacriaslc18-pr07) and the patient study.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [lgt/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/PMC6109311.1.pdf)
- [lgt/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/PMC6109311.1.xml)
- [lgt/13059_2018_1501_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/13059_2018_1501_MOESM1_ESM.pdf)
- [lgt/13059_2018_1501_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/13059_2018_1501_MOESM3_ESM.xlsx)
- [lgt/13059_2018_1501_MOESM4_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/13059_2018_1501_MOESM4_ESM.xlsx)
- [lgt/13059_2018_1501_MOESM5_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/13059_2018_1501_MOESM5_ESM.xlsx)
- [lgt/13059_2018_1501_MOESM6_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/13059_2018_1501_MOESM6_ESM.xlsx)
- [lgt/13059_2018_1501_MOESM2_ESM.mp4](https://pmc-oa-opendata.s3.amazonaws.com/PMC6109311.1/13059_2018_1501_MOESM2_ESM.mp4)
- [lgerr/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7033853.1/PMC7033853.1.xml)
- [lgerr/13059_2020_1961_MOESM1_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7033853.1/13059_2020_1961_MOESM1_ESM.xlsx)
- [lgt/lusc_tcga_pub.json](https://www.cbioportal.org/api/studies/lusc_tcga_pub)
- [lgt/lusc-samples.json](https://www.cbioportal.org/api/sample-lists/lusc_tcga_pub_sequenced)
- [lgt/lusc-tp53.json](https://www.cbioportal.org/api/molecular-profiles/lusc_tcga_pub_mutations/mutations?sampleListId=lusc_tcga_pub_sequenced&entrezGeneId=7157&projection=DETAILED)
- [lgt/legacy-samples.json](https://www.cbioportal.org/api/sample-lists/lusc_tcga_sequenced)
- [lgt/legacy-tp53.json](https://www.cbioportal.org/api/molecular-profiles/lusc_tcga_mutations/mutations?sampleListId=lusc_tcga_sequenced&entrezGeneId=7157&projection=DETAILED)
- [lgt/pan-samples.json](https://www.cbioportal.org/api/sample-lists/lusc_tcga_pan_can_atlas_2018_sequenced)
- [lgt/pan-tp53.json](https://www.cbioportal.org/api/molecular-profiles/lusc_tcga_pan_can_atlas_2018_mutations/mutations?sampleListId=lusc_tcga_pan_can_atlas_2018_sequenced&entrezGeneId=7157&projection=DETAILED)
- [lgt/luad-samples.json](https://www.cbioportal.org/api/sample-lists/luad_tcga_pub_sequenced)
- [lgt/luad-tp53.json](https://www.cbioportal.org/api/molecular-profiles/luad_tcga_pub_mutations/mutations?sampleListId=luad_tcga_pub_sequenced&entrezGeneId=7157&projection=DETAILED)
- [lgt/p320838.xml](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA320838)
- [lgt/p320383.xml](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA320383)
- [lgt/runs.tsv](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA320383&result=read_run&fields=run_accession,sample_accession,instrument_platform,instrument_model,experiment_title,sample_title,library_layout,library_strategy,read_count,base_count,fastq_bytes&format=tsv)
- [lgt/p320383runs.csv](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA320383)
- [lgt/conference.json](https://api.crossref.org/works/10.1158/1557-3265.aacriaslc18-pr07)
- [lgt/gdc-barcode.html](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)

Tested with Python 3.10.11, beautifulsoup4 4.14.3, lxml 5.3.0, PyMuPDF 1.25.1, scipy 1.15.3, numpy 1.26.4, pandas 2.2.3, openpyxl 3.1.5, opencv-python 4.12.0.88.

```sh
python -I audit.py lgt lgerr
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
