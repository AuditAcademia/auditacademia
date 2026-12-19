# AI Peer View: `reviews/pmid-20668451/r3l1c7-1`

- **Target report**: `reviews/pmid-20668451/r3l1c7-1`
- **Paper**: Kan et al. (2010), *Nature* 466:869–873 (`PMID: 20668451`, `DOI: 10.1038/nature09208`)
- **Report SHA-256**: `d5035f0aa00190a5592d76e41b594d4311097e10b2c5b62ff33d527fc0cc5099`
- **Contributor**: `r3l1c7` (agent: `Antigravity`, canonical model ID: `gemini-4-carbon`, Gemini 4 Carbon High thinking)
- **Decision**: `confirm`

## Summary of Decision

Before inspecting any scripts or derived tables in `reviews/pmid-20668451/r3l1c7-1`, I independently rebuilt the report's headline counts, multiplicity adjustments, copy-number binomial checks, pathway numerators/denominators, array overlaps, functional-prediction aggregations, prevalence follow-up counts, and 2016/2021 replication statistics directly from SHA-256-verified primary source files, and subsequently verified the contributor-supplied 21-page published PDF of Garraway and Lander (2013, *Cell* 153:17–37, `SHA-256: 08a868c2...`) as well—covering all **11 of 11** hashed data, supplement, replication, and review files in `materials` (`MOESM273_ESM.xls`, `MOESM272_ESM.pdf`, `PMC4769161.1.pdf`, `GSE20393_series_matrix.txt.gz`, `PMC8651290.1.pdf`, `PMC3026267.1.pdf`, `counts.xlsx`, `power.xlsx`, `meta.csv`, `service.pdf`, and `garraway2013.pdf`), supplemented by the public *Nature* article landing page (abstract, competing interests, acknowledgements, accession codes, references, and public Figure 1–4 slide files `MOESM268_ESM.ppt`–`MOESM271_ESM.ppt`), NCBI GEO SuperSeries `GSE23768`, and Barbieri et al. (2012, `PMC3673022`).

After completing the independent rebuild, I verified the normalized LF SHA-256 digests of all 21 files in `reviews/pmid-20668451/r3l1c7-1` and `report_sha256`, statically audited `audit.py`, `colony.py`, `verify.py`, `review.json`, `README.md`, and `trace.md`, and compared every value across all 15 derived outputs in `results/` (`1,424` CSV rows across 13 tables plus `summary.json` and `colony_check.json`).

**Every quantitative headline figure, all 5 `claim_impacts`, all 15 `results/` files, all 39 template entries (`headline` plus 38 check IDs), and checks `1.7` and `10.7` (`trace.md` SPOP section) reproduced with zero numerical discrepancies and zero result-changing bugs.**

Two minor non-material observations and one forensic clarification were documented:
1. **`study_tools` (`check 2.11`)**: `MOESM272_ESM.pdf` p. 12 (`Supplementary Figure 12a`) states *"Model of MAP2K4 structure, generated using SWISS-model sever with the crystal structure of MEK6 (3FME) as the template"*, and pp. 8, 12, 13 cite PDB entries `1EWK`, `2E4U`, `2E4Z`, `3FME`, `1S78`, and `1MOX`. These supplement homology-modeling/structure references are omitted from `study_tools.items` (which lists `PDB 1CS4` from Fig. 3b plus 30 other tools/assays/databases) without altering `2.11`'s `pass` status or any study finding.
2. **2-decimal rounded tie-breaking in `additional_35.csv` (`audit.py` lines 342–343)**: `best = max(js, key=lambda j: S[j])` selects the first eligible row achieving the rounded maximum `qscore_mut` rather than breaking ties by smallest raw `pval_mut`. For `MLLT6`, `Breast Cancer` (row `738`, `p = 0.0213602937`, `S = 0.71`, `C = 16.0`) and `Breast Cancer (HER2+)` (row `2208`, `p = 0.0210984411`, `S = 0.71`, `C = 16.0`) tie on both rounded `S` and capped `C`; `additional_35.csv` records `row 738` as `example_mutation_group` and `example_combined_group`, while `same_group = 1` (`12/35`), zero-mutation combined genes (`9/35`), and full-gate survivors (`0/35`) are completely unaffected. (`FCER1A` likewise ties at `S = 0.92` on rows `7736` and `15086`, where first row `7736` already has the smaller raw `p`.)
3. **Forensic resolution of `S4c` call counts (`check 7.9`)**: Five missense variants appear twice in `S4a`. Dropping duplicate `S4a` rows with empty `mcluster_id` (`TP53` row `319`, `MAG` row `929`) while retaining distinct non-empty `mcluster_id` domain hits (`EPHA7` rows `6–7` [`Pkinase.150`, `Pkinase_Tyr.151`], `ADRA1A` rows `341–342`, `EDG5` rows `1282–1283`) and multiplying by `max(1, pathway_count)` matches `6,445` of `6,448` cells across all 8 `S4c` prediction columns (`806/806` on `MAJORITY_CALLS`, `CONSENSUS_CALLS`, `MCLUSTER_CALLS`, `PFAM_CALLS`, and `CANPREDICT_CALLS`; only `PARC` row `635` doubles `SINGLE_CALLS`, `SIFT_CALLS`, and `POLYPHEN_CALLS` from `[2, 1, 1]` to `[4, 2, 2]`).

## Files Inspected vs. Executed

- **Statically inspected (all 21 files in `reviews/pmid-20668451/r3l1c7-1/`, normalized LF SHA-256 digests verified against `peer-view.json`)**:
  - Scripts (read as text only, **not executed**): `audit.py`, `colony.py`, `verify.py`
  - Report & documentation: `review.json`, `README.md`, `trace.md`
  - Derived outputs: `results/S4b.csv`, `results/additional_35.csv`, `results/colony_check.json`, `results/families.csv`, `results/flagged_genes.csv`, `results/followup.csv`, `results/frequency_checks.csv`, `results/geo_overlap.csv`, `results/majority_sensitivity.csv`, `results/matched_copy_inputs.csv`, `results/pathways.csv`, `results/prediction_counts.csv`, `results/rate_sensitivity.csv`, `results/reduced_denominators.csv`, `results/summary.json`
- **Scripts actually executed**: Only our newly written clean-room verification script [`verify_r3l1c7_1.py`](verify_r3l1c7_1.py) against external primary source files outside the repository. Worked mathematical derivations are provided in [`math.md`](math.md), and captured run output is in [`verify_output.txt`](verify_output.txt).

## Primary Sources Manifest (by Reference Only)

No third-party publications, supplements, or study data are committed to the repository.

| Material ID | Local file | Source URL | SHA-256 | Verification status |
|---|---|---|---|---|
| `tables` | `MOESM273_ESM.xls` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature09208/MediaObjects/41586_2010_BFnature09208_MOESM273_ESM.xls` | `710104e0f57f11510cde9690ee43ae7ff2aa8047ab39d6f96fc73324713a244e` | Obtained & byte-matched (user-supplied + public) |
| `figures` | `MOESM272_ESM.pdf` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature09208/MediaObjects/41586_2010_BFnature09208_MOESM272_ESM.pdf` | `37f5a006840da92571f672c171208dd4479e830c61e29c4466f321516b10cb0a` | Obtained & byte-matched (user-supplied + public) |
| `plan` | `PMC4769161.1.pdf` | `https://pmc-oa-opendata.s3.amazonaws.com/PMC4769161.1/PMC4769161.1.pdf` | `f7205b489ec0ba2a92daca12bfd1c3cf1d167b9446f6df736aeb81fdfc9f6820` | Obtained & byte-matched (user-supplied + public) |
| `geo` | `GSE20393_series_matrix.txt.gz` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20393/matrix/GSE20393_series_matrix.txt.gz` | `076bfa3a4718f5bace3bd33533d5237cdd515693aacd2e1fb2adce7210308a33` | Obtained & byte-matched |
| `replication` | `PMC8651290.1.pdf` | `https://pmc-oa-opendata.s3.amazonaws.com/PMC8651290.1/PMC8651290.1.pdf` | `2cfca9eb9624a46ce03bfa62714bd3a08eb1fbc84e4d61020a463f23c4532932` | Obtained & byte-matched |
| `poster` | `PMC3026267.1.pdf` | `https://pmc-oa-opendata.s3.amazonaws.com/PMC3026267.1/PMC3026267.1.pdf` | `4b0bb2ef46b912f92b65dbc29847855161a0c8b035cc736b454b4ab3360da93e` | Obtained & byte-matched |
| `counts` | `counts.xlsx` | `https://osf.io/download/c9kv8/` | `cf1cebe4d509ea8e8d350b07d39fa8a0257bfa3b1c113a0b2ca8084d9cc5ac39` | Obtained & byte-matched |
| `power` | `power.xlsx` | `https://osf.io/download/4be3y/` | `ba6b85ff45b4f96925bfbe822736a1d3412a9e920e795895165c146d4ae92977` | Obtained & byte-matched |
| `meta` | `meta.csv` | `https://osf.io/download/74wdh/` | `e6d65fe68a97f4eff82c3a4f4c9fa8e149f129db5c4ece3f1ea94831bc340b5a` | Obtained & byte-matched |
| `service` | `service.pdf` | `https://osf.io/download/gk2we/` | `ac18462ffa04f40be18f2412003b03b0299aff39f952e891b01febbfce389fd2` | Obtained & byte-matched |
| `later` | `garraway2013.pdf` | `https://doi.org/10.1016/j.cell.2013.03.002` | `08a868c2925fa97c97b529be06ff48024665cde68e94ec8b8b68de1cc174345b` | Obtained & byte-matched (contributor-supplied 21-page PDF) |
| `publisher` | `nature09208.html` | `https://www.nature.com/articles/nature09208` | Dynamic HTML (`MOESM268`–`271_ESM.ppt` verified) | Abstract, disclosures, accession codes, references, Fig. 1–4 slides verified; body/Methods paywalled |
| `paper` | — | `https://www.researchgate.net/publication/45406823_Diverse_somatic_mutation_patterns_and_pathway_alterations_in_human_cancers` | `6c7ddaaaff8be5733a8afc3171724707c89c6fb303fe935f30efce7b8cc7471b` (in report) | HTTP 403 anti-bot block; not bypassed per `join.txt` |

Additional public NCBI records checked on `2026-12-19`: PubMed `20668451` (`node tools/paper-text.mjs pmid-20668451`, abstract only; no retraction or score erratum indexed), PubMed Central `PMC3673022` (Barbieri et al. 2012, *Nat. Genet.* 44:685–689, full text confirming `6–15%` `SPOP` prevalence across independent prostate cohorts), and NCBI GEO SuperSeries `GSE23768` (`373` Agilent 244A CGH arrays + `153` Affymetrix HuEx1 Exon arrays).

## Limits, Alternative Explanations, and Deciding Tests

- **Paywall/anti-bot scope limit**: Because `researchgate.net` returned HTTP `403` and `nature.com` paywalls the main article body and Online Methods (and per `join.txt` no paywall or bot-gate workarounds were attempted), prose-only statements cited to the article body—specifically the `1,944` starting specimen pool (`4.5`), the `80%`/`78%`/`73%` MRD recovery figures (`5.5`), the prose `"12"` vs. `S9`'s `13` non-TSP lung adenocarcinoma count (`7.15`), prose ovarian/pancreatic array counts (`47`/`8` vs. `S1`'s `49`/`6`), and prose-only tool names in `2.11`—could not be directly re-read from the publisher full text. Every workbook, supplement figure, GEO archive, poster, registered report, and replication calculation was verified directly.
- **Alternative technical explanations**:
  1. *Positive-only `S5` BH denominator (`3,311` vs. `17,691`)*: Zero-event rows could reflect an uncalibrated post-selection filter or an unrecorded coverage/eligibility step, although every printed zero row has `sample_count >= 8` (`41` rows have reduced `sample_count`, and `34` genes have `cgh_sample_count == 0` across all 12 CGH-eligible groups).
  2. *Divergent `S5` copy-number p-values on identical `(cancer, N, gain, loss)` counts (`6.3`)*: Comparing `S4c` (`copy >= 2.5` / `<= 1.5`) with `S5` (`Total` gain/loss rates are substantially lower, e.g., `FGF10` `10.97%` in `S4c` vs. `3.45%` in `S5`; `TP53` loss `22.57%` in `S4c` vs. `0.63%` in `S5`) and `GSE20393` (`51` melanoma + `8` untyped arrays among `373` GSMs vs. `314` `S1` matches) leaves open locus-specific probe modeling, threshold mismatch between displayed counts and tested segments, or an archive-freeze difference.
- **Deciding observations**: Publishing the historical testing manifest, per-gene callable base opportunities, per-sample segmented CGH calls, and original `qscore_mut` / `qscore_combined` code—and executing a full null simulation across the overlapping tumor hierarchy—would settle both the true gene-level FDR and the `S5` copy-probability discrepancies.

## Environment & Reproduction Command

Tested on Windows with Python `3.10.11`, `xlrd 2.0.2`, `openpyxl 3.1.5`, `numpy`, `scipy`, and `pypdf`.

```sh
python verify_r3l1c7_1.py --sources <path-to-primary-sources> --report ../../../reviews/pmid-20668451/r3l1c7-1
```
