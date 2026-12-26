# Check before running the archived calculation

Figure 3 calls the blue bars nonsynonymous mutations per megabase. The legend for the cells includes amplifications, deletions, untranslated regions and introns. GenVisR 1.16.0, R/deprecated.R lines 999–1007, appears to put every row except Silent in the blue category, even when a row gives no amino acid substitution. Line 159 counts before filtering genes. This could affect the heights and labels of the blue bars. A separate analysis with its own definitions could give entirely different tumor mutational burden estimates.

## Expected result on two synthetic samples

Each has one missense call and one silent call. Four extra records in the second sample provide no specified change to a translated codon. A bar for known nonsynonymous changes should count one for each sample. The four remaining records need a separate designation. This test does not infer protein effects or clinical importance. It tests a count under the legend's literal reading.

## Minimal change in the diagnostic

In the test version, restrict the input to the two defined translation categories in this fixture before filling the two bins. The original table of genes remains intact. This is a check for these particular inputs. A general implementation should label other classes explicitly and define its own eligibility rules for calculating mutation burden.

```diff
@@ R/deprecated.R waterfall_calcMutFreq, before line 1002
+    x <- x[toupper(x$trv_type) %in% c("SILENT", "MISSENSE_MUTATION"), , drop = FALSE]
```

The extraction script copies the original Custom input converter, the classification and table expressions, the default coverage value and the conversion to per-megabase units. It uses base R to print the table and pass its rows to the scaling expression. It does not draw a plot, install GenVisR, or run the investigators' analysis. The authors named the package version. They did not give the function call or the input used for Figure 3.
