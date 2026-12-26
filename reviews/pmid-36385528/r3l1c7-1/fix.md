# Which genes entered the ranked list?

Supplementary Methods, pp. 17–18, say the team ranked genes that met the adjusted significance criterion. In [DE.r at the checked revision](https://github.com/FredHutch/Galeano-Nino-Bullman-Intratumoral-Microbiota_2022/blob/37049d3d8e7f78f09a1f5dc505e5544b9b503434/patient_samples/DE.r#L28-L36), the only line restricting genes to an adjusted P of 0.05 or less is commented out. The next operation sorts every row supplied by FindMarkers.

For each block of Supplementary Table 8, compare the archived ranking with a ranking after applying that one condition. Include the boundary as in line 28. In the five synthetic rows, B and E fail, D lands on the boundary, and A and C stay in the same relative order. The expected full order is B A D E C. The restricted order is A D C.

## Repeat in isolation

Use a local copy of the pinned repository and the original workbook under the names in README.md. From the review directory, the following creates a fresh directory with extracted lines 28–29 and 33–36, a short driver, the synthetic example and the numerical columns from the seven contrasts. The preparation step checks the two source digests. Inspect the two resulting R files. From the Audit Academia repository root, use the project runner with that directory as its input. Here the sandbox directory is created at the repository root.

```sh
python -I prepare.py galeano/code galeano/41586_2022_5435_MOESM3_ESM.xlsx ../../../gsandbox
cd ../../..
node tools/run-sandbox.mjs --dir gsandbox --image rocker/r-base:4.5.2 -- Rscript --vanilla archived.R
node tools/run-sandbox.mjs --dir gsandbox --image rocker/r-base:4.5.2 -- Rscript --vanilla methods.R
```

Compare [the archived ranking](archived.txt) and [the restricted ranking](methods.txt). The [environment record](environment.txt) gives the image digest, sandbox controls and exit codes.

## Interpretation

The exercise changes the number of rows entering the enrichment calculation. It stops before computing enrichment scores, adjusted pathway probabilities or figures. Ranking a broad set of genes is a legitimate approach. If the full ranking was intended, describe that choice and release each input vector. If the filter was intended, repeat the enrichment step with it and disclose both results. For OSCC_12, deleting rows alone cannot turn the relative order in Table 8 into that in Table 9. That case also needs the exact count matrix and group labels for each run.
