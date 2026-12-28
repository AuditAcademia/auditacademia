# Sakuma 2007 printed P = 0.017 for Group C vs A (two-sided Fisher is 0.030, and 0.153 among H. pylori-positive cases), misreported Group A/C homology means and SE, and listed 570 clones in Supplemental data rather than 583

Immunoglobulin *VH* gene analysis in gastric MALT lymphomas
[PMID 17334352](https://pubmed.ncbi.nlm.nih.gov/17334352/) · [doi:10.1038/modpathol.3800758](https://doi.org/10.1038/modpathol.3800758)

## What holds

Direct parsing of the official publisher Supplemental Excel workbook (`1-s2.0-S0893395222016313-mmc1.xls`, SHA-256 `b20a44d2e817e9e54525a082233cbed35b4001b12d0687ac6a63da31f45972a5`) confirms:

- All 45 per-case germline homology percentages printed in Table 1 (p. 463) match the dominant clone across the sequenced 144-147 bp CDR2-FR3 region (`0/45` mismatches).
- Somatic mutation (`> 2%` deviation) counts match Table 1 and Results (p. 462): Group A `20/23 (87.0%)`, Group B `9/10 (90.0%)`, Group C `11/12 (91.7%)`.
- Confirmed ongoing mutation (`> 1` clone sharing a substitution in CDR2-FR3) matches Results (p. 462): `2` in Group A (Cases 18, 22), `1` in Group B (Case 29), `0` in Group C (`3/45 = 6.7%`).
- Across `570` sequenced clones (`83,334 bp`), `61` singleton intraclonal substitutions occur (`7.32 per 10,000 bp`), consistent with the authors' methodological caution that unconfirmed singletons reflect seminested FFPE Taq error.
- Group B homology `mean ± s.e.` (`93.9% ± 1.6`, p. 462) matches Table 1 (`93.92% ± 1.63`), and Table 2 Group B vs Group A (`14/23` vs `1/10`) matches two-sided Fisher exact `p = 0.00936` (`0.0094`).

## Machine-verified numerical, table, and supplement discrepancies

1. **Table 2 `P = 0.017` (Group C vs Group A, `14/23` vs `2/12`) does not follow from any two-tailed test named in Methods (pp. 460, 462, 464).**
   Methods (p. 462) states all tests were two-tailed (`chi-square`, Fisher exact, Student *t*-test). For `[[14, 9], [2, 10]]`, two-sided Fisher exact is **`p = 0.0298` (`0.030`)**, uncorrected Pearson chi-square is **`p = 0.0127`**, Yates chi-square is **`p = 0.0328`**, and even one-sided Fisher exact is `0.0148`.

2. **Group A and Group C germline homology `mean ± s.e.` (p. 462) do not follow from Table 1 or `mmc1.xls`.**

   | Group (`n`) | Printed (p. 462) | Table 1 Exact Mean | Table 1 SD | Table 1 SE | `mmc1.xls` Mean ± SE |
   |---|---:|---:|---:|---:|---:|
   | Group A (23) | `95.8% ± 1.07` | `94.10%` | `5.22` | `1.09` | `94.11% ± 1.09` |
   | Group B (10) | `93.9% ± 1.6` | `93.92%` | `5.14` | `1.63` | `93.93% ± 1.63` |
   | Group C (12) | `95.8% ± 4.3` | `95.43%` | `4.69` | `1.35` | `95.45% ± 1.36` |

3. **Clone counts sum to `570` (not `583`), Case 23 has only `10` clones (`< 11`), and Case 39 duplicates an identical clone row (p. 462; `mmc1.xls`).**
   Results and Methods (p. 462) state *"at least 11 clones"* per case and *"a total of 583 clones"*. Summing all 45 cases in `mmc1.xls` yields **`570` clones** (`13` fewer), **Case 23** (Row 119) has **`10`** clones, and **Case 39** lists identical 147 bp CDR2-FR3 sequences in Row 201 `(10)` and Row 203 `(1)`.

4. **Case 26 (`VH3-21`) in Table 1 (p. 463) contains two direct contradictions.**
   Table 1 prints `API2-MALT1 fusion = +` for Case 26 (`VH3-21`, non-`VH3-23/VH3-30`) while placing it in fusion-negative Group B (yielding 13 `+` entries in Table 1 vs 12 fusion-positive cases in Results p. 462; moving Case 26 from Group B to Group C yields `1/9` in B [A vs B Fisher `p = 0.0179`] and `2/13` in C [A vs C Fisher `p = 0.0140`]). Table 1 also prints `+` in both `Unconfirmed` and `No` ongoing-mutation columns (`mmc1.xls` Row 136 shows 14 identical clones with zero variants, confirming `No`).

5. **Discussion ongoing-mutation rate `77%` (p. 464) does not follow from `33/45 = 73.3%`.**
   Results (p. 462) and `mmc1.xls` give `(2 + 15) + (1 + 6) + (0 + 9) = 33/45 = 73.3%` with any ongoing substitution (even counting Case 26's erroneous Table 1 `Unconfirmed +` gives `34/45 = 75.6%`).

6. **Sequence-table curation errors in `mmc1.xls`.**
   Direct parsing finds `15` replacement/silent case-labeling errors (violating the Row 237 legend), `30` germline amino-acid header translation errors (e.g., `GTT -> F` instead of `V` in Cases 11-15; `TGT GCG -> W C` instead of `C A` in Cases 21-23), an internal lab ID `ma294` in Case 15 Row 77, shifted FR3 columns in Case 35, and a fullwidth Japanese dash `tc\u30fc` in Case 10 Row 53.

## Design, confounding, and post-hoc pooling flags

- **65.9% cohort attrition via single-primer FR2A FFPE PCR (p. 461):** `87/132` tumors were excluded (`78` failed to yield a monoclonal band, `6` double rearrangements, `3` nonfunctional), leaving `95.6%` (`43/45`) `VH3` or `VH4` and zero `VH2`/`VH6`/`VH7`.
- **Confounding by *H. pylori* status and 9-month cutoff (pp. 461-463):** Group A was `23/23 (100%)` *H. pylori*-positive, whereas Group B was `8/10 (80%)` and Group C was only `5/12 (41.7%)` positive (`7/12` negative). Restricting to *H. pylori*-positive cases makes Group A (`14/23`) vs Group C (`1/5`) non-significant (two-sided Fisher *p* = `0.153`). Resistance was judged at 9 months (shorter than delayed-CR windows up to 14-26 months).
- **Post-hoc pooling of `VH3-23 + VH3-30` without multiplicity control or realistic baseline (pp. 462, 464):** Neither `VH3-23` alone (`9/23` vs `1/12`, Fisher *p* = `0.113`) nor `VH3-30` alone (`5/23` vs `1/10`, *p* = `0.640`; vs `1/12`, *p* = `0.640`) separates Group A from Group C. Bonferroni correction across the 13 observed genes gives `p = 0.122` (A vs B) and `0.388` (A vs C), and across 78 observed pairs gives `p >= 0.73`. Moreover, `VH3-23` and `VH3-30` are the two most abundant normal human germline segments (~20-25% combined), not uniform 2% (`1/50`) segments, and the same lab previously reported `8/9` (`89%`) `VH3-30`/`VH3-23` usage in *H. pylori*-free thymic MALT lymphoma (Ref. 18, PMID 16353132).
- **Truncated window and untested "inflammation-independent" claim (pp. 462-464):** Sequencing only `144-147 bp` (CDR2-FR3) omits CDR1 and CDR3 (preventing stereotypy checks and full-length ongoing-mutation assessment). Meanwhile `11/12 (91.7%)` Group C tumors carry somatic hypermutation (post-germinal-center memory B-cell pattern), contradicting the claim that Group C arises independently of chronic inflammation.

## Repeat the check

Download the official supplemental workbook from Elsevier CDN (`https://ars.els-cdn.com/content/image/1-s2.0-S0893395222016313-mmc1.xls`, SHA-256 `b20a44d2e817e9e54525a082233cbed35b4001b12d0687ac6a63da31f45972a5`) and run with Python 3.10+, NumPy, SciPy, and `xlrd`:

```sh
python -I audit.py path/to/1-s2.0-S0893395222016313-mmc1.xls
```

Compare standard output with [results.txt](results.txt). The script makes no network requests.

## Limits

CDR1, FR1, FR2, and CDR3 sequences are omitted from `mmc1.xls`; clinical stage, EUS depth, individual time to regression/progression, baseline features of the 87 excluded cases, Case 26's true fusion status, and exact patient overlap with Inagaki et al. 2004 (Ref. 8, PMID 15577674) are unpublished and could not be checked.
