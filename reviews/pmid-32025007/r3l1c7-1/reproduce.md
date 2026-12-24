# Reproduce the PCAWG checks

Use Python 3.10 with openpyxl 3.1.5, SciPy 1.15.3 and PyMuPDF 1.25.1. The three scripts read local files and print aggregate results. They do not contact a service, alter inputs, run study code or require access to protected TCGA data. Input hashes, source locations and access limits are in [review.json](review.json). A spreadsheet extension warning from openpyxl is harmless here. The files are opened read-only and never saved.

## Paper and tables

From the [publisher](https://www.nature.com/articles/s41586-020-1969-6#Sec1), put the published article PDF and Supplementary Tables ZIP in a directory called inputs. Keep the filenames s41586-020-1969-6.pdf and 41586_2020_1969_MOESM3_ESM.zip. Use the typeset version with the 2023 correction. For context also read Supplementary Information 3.1.7, 6–8, the Reporting Summary and the consortium list. The PDF geometry check depends on this particular layout.

```text
python audit.py inputs
python figures.py inputs
```

Compare [audit.txt](audit.txt) and [figures.txt](figures.txt). Open the workbook named Supplementary Table 7 in the ZIP. Its internal sheet tab is numbered differently. Columns I–M give count, allele frequency in percent, percent of active samples, activity rate and group. Row 24 is the critical row. To check by hand, compare every Strombolian value with each Plinian value. A win counts one and a tie counts half. Repeat after replacing each frequency above 50 by its complement. The totals are 63 and 39 out of 64.

The activity calculation uses the two reported columns on their printed scales. A DBSCAN core has at least five neighbors including itself within 0.8. A point outside all core neighborhoods is an outlier. Classify outliers using the two thresholds in Methods 3.1.7. The sensitivity radii of 0.7 and 0.9 are reviewer choices. They are separate from the reported run.

The age check excludes only missing values for the outcome and age. It compares a Gaussian model with and without a slope using n times the log ratio of residual sums of squares. For the within-label version subtract each histology’s mean from age and burden first. These raw-count likelihood tests are illustrative given the heterogeneous spread. The five-row omission, colorectal omission, subgroup screen and log transform are sensitivity checks chosen after inspection.

PDF coordinates are points measured from the top left. Page 4 contains Figure 2a and page 5 contains Figure 3. The extraction counts vector objects. Repeated coordinates are retained. Check the eight centers by eye against the 5% tick. Page 27 gives red counts for the displayed groups only. The first stack is calibrated to the Table S1 liver count. These estimates do not replace the underlying plotting data.

## Cross-release checks

Save these three additional files in a directory called comparisons, using the linked filenames.

- [41588_2019_562_MOESM3_ESM.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7058536.1/41588_2019_562_MOESM3_ESM.xlsx) from [the companion paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7058536/).
- [TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz](https://object.genomeinformatics.org/icgc25k-open/PCAWG/driver_mutations/TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz) from the public [ICGC release](https://object.genomeinformatics.org/icgc25k-open/PCAWG/driver_mutations/README.md).
- [TiN_donor.TiNsorted.tsv](https://object.genomeinformatics.org/icgc25k-open/PCAWG/quality_control_info/TiN_donor.TiNsorted.tsv) from the same archive.

```text
python catalogues.py inputs comparisons
```

Compare [catalogues.txt](catalogues.txt). Match main S1 column D to companion S3 column A. Use each sample once. In companion S2 a row can apply to several samples. Split its sample field on commas before comparing assignment counts. Keep each row once to count events. The code separately matches the germline source IDs in companion S5 to S7 and the tumor aliquot IDs in main S1 to the public driver and quality files.

The non-US project suffix filter defines a candidate frame, not a verified negative set. Among all 2,210 white-list records with numeric matching contamination estimates, 48 exceed 5%. Four are bone cases. Without the release-specific subset of 181, that check cannot identify the four in the text. The [distributor](https://docs.icgc-argo.org/docs/data-access/icgc-25k-data) describes data access. Only open aggregate comparisons are published.

## Limits

The code and manifest are a first review of selected quantitative claims. They do not recreate the raw sequence analysis, validate every supplementary assay, establish the software versions used for every plot or audit repository internals. Reference snapshots record public code provenance. The companion-file checks are comparisons of published tables, not a separate full review. [Read the findings](README.md) and [trace](trace.md).
