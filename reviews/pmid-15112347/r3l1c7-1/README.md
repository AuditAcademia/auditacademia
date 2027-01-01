# Audit of Wang & Chen (2004), *World Journal of Gastroenterology* (PMID 15112347)

- **Target paper:** Wang KX, Chen L. *Helicobacter pylori L-form and patients with chronic gastritis.* World J Gastroenterol. 2004;10(9):1306–1309. PMID `15112347`, PMCID `PMC4622771`, DOI `10.3748/wjg.v10.i9.1306`.
  - Published PDF (`WJG-10-1306.pdf`): `https://pmc.ncbi.nlm.nih.gov/articles/PMC4622771/pdf/WJG-10-1306.pdf`
  - SHA-256: `7b13c4cbecf5ce6f81b91d8f32c1f1def53f6c2afc944dc978c5dcb3dc24b122`
- **Cross-checked companion paper (unreferenced in Wang & Chen 2004):** Wang KX, Li CP, Cui YB, Tian Y, Yang QG. *L-forms of H. pylori.* World J Gastroenterol. 2003;9(3):525–528. PMID `12632511`, PMCID `PMC4621575`, DOI `10.3748/wjg.v9.i3.525`.
  - Published PDF (`WJG-9-525.pdf`): `https://pmc.ncbi.nlm.nih.gov/articles/PMC4621575/pdf/WJG-9-525.pdf`
  - SHA-256: `779ed2e64264bd3f341e5b9d31ade7f59873ced4b133fe8671000d809f6e77c9`
- **Traced citing full texts checked via Europe PMC:**
  - Lei S et al., *Indian J Microbiol* 2026;66(3):574–586 (PMID `42325468`, `PMC13280103`)
  - Zhong W et al., *Medicine (Baltimore)* 2025;104(42):e44911 (PMID `41189151`, `PMC12537235`)

## Files in This Folder

- `review.json` — Full first review against Audit Academia checklist v0.8.0 (`cross_sectional`, all 106 applicable checks answered).
- `audit_wang_2004.py` — Standalone zero-dependency Python 3 script reproducing every count, chi-square test, McNemar test, subgroup weighted mean, pooled SD, two-sample Student and Welch *t*-test, and the 35-cell 2003-vs-2004 comparison.
- `audit_output.txt` — Exact stdout captured from running `audit_wang_2004.py`.

## Command & Environment

```bash
python audit_wang_2004.py
```

Tested on Python 3.14.2 (stdlib only: `math`, `decimal`). All distribution functions were independently cross-checked against `scipy.stats`.

## Key Verified Findings

1. **Prevalence and staining methods (Tables 1–2):**
   - Overall dual-stain positivity `209/428 = 48.83%`, male `136/235 = 57.87%`, female `73/193 = 37.82%`, and sex Pearson $\chi^2 = 17.05$ reproduce from Table 2 (Abstract misprints female prevalence as `37.28%` and male as `57.8%`).
   - Biopsies were fixed in `40 g/L` formaldehyde and paraffin-embedded for Gram staining and an unvalidated in-house `1:80` IHC stain—with no culture, viability assay, reversion test, PCR, or eradication-therapy cohort.
   - Table 1's $\chi^2 = 0.46779$ (`P > 0.05`) reproduces an **unpaired** Pearson $\chi^2$ (`226/428` vs `216/428`); a paired McNemar test on the discordant biopsies (`17` vs `7`) gives $\chi^2 = 4.17, P = 0.0412$ uncorrected (Yates $\chi^2 = 3.38, P = 0.0662$; exact binomial `P = 0.0639`). Table 2's 4-group age $\chi^2$ recalculates to `30.65` (`30.22` for `<40` vs `>=40`), not the printed `33.74` (still `P < 0.01`).
   - Text (pp. 1307–1308) states `226` patients were positive for both forms and *"other 17"* for vegetative forms only (`243` total), whereas Tables 1, 3, and 4 place those `17` inside `Hp(+) = 226` (`209 + 17`) and place `7` IHC-positive biopsies inside `Hp(-) = 202`.

2. **Internal mathematical inconsistencies in Tables 3–4:**
   - **All 7 `Total` (`n = 428`) means fail** weighted reconstruction from `Hp(-)` (`n = 202`) + `Hp(+)` (`n = 226`) (`CD3`: 52.20 vs 53.78; `CD4`: 34.31 vs 30.62; `CD8`: 23.49 vs 24.21; `CD4/CD8`: 1.16 vs 1.49; `IL-2`: 3.27 vs 3.72; `IL-6`: 81.83 vs 72.09; `IL-8`: 87.53 vs 80.79) and also fail from `202 + 17 + 209`. `Total CD4/CD8` (`1.16`) is strictly lower than every subgroup mean (`1.32–1.68`).
   - **All 7 `Hp(+)` (`n = 226`) means fail** reconstruction from `Hp-L(-)` (`n = 17`) + `Hp-L(+)` (`n = 209`); **`Hp(+)` `CD4+` (`25.51%`) is strictly lower than both of its own subgroups (`33.74%` and `30.75%`, rebuilt `30.97%`)**.
   - **Impossible pooled SDs in Table 4:** `IL-2` Total SD is printed as `0.52` (pooled SD required: `2.36`), `IL-6` as `4.73` (`33.72` required), and `IL-8` as `5.68` (`31.25` required).
   - **Two Table 3 *t*-tests fail recalculation:** `CD4+` `Hp-L(-)` vs `Hp-L(+)` prints `t = 7.78, P < 0.001` but recalculates to Student `t = 2.41` (`df = 224`, `P = 0.0169`) and Welch `t = 2.23` (`df = 18.2`, `P = 0.0382`); `CD4+/CD8+` `Hp(-)` vs `Hp(+)` prints `t = 4.36, P < 0.001` but recalculates to Student `t = 2.59` (`df = 426`, `P = 0.0098`) and Welch `t = 2.65` (`P = 0.0084`).

3. **Unreferenced cross-paper numerical relationship with Wang et al. (2003, PMID 12632511):**
   - Unlike 2004, all 7 `Total` (`n = 228`) and `Hp(+)` (`n = 148`) means in Wang et al. (2003) reproduce to `0.00–0.01`.
   - Across all 35 cells of the immune tables (`2004` vs `2003`):
     - **Means (`35/35` strictly lower in 2004; `0` equal, `0` higher):** `23/30` non-ratio means differ by an exact integer (binomial tail `P = 1.90e-40` under uniform hundredths), plus `3` more in `IL-2` by exact `-1.10`; `Total CD4/CD8` transposes `1.61 -> 1.16`. Key between-group differences are preserved identically (`CD4+` `Hp(-)` vs `Hp(+)` `+10.82` in both; `IL-2` `+4.58` in both; `CD8+` L-form `+2.89` in both; `IL-8` L-form `-36.31` in both; `CD3+` `+13.13` vs `+13.14`).
     - **SDs (`20/35` identical, `15/35` lower, `0` higher):** All `20/20` SDs in the last 4 columns (`CD4/CD8`, `IL-2`, `IL-6`, `IL-8`) are identical (including 3-decimal `0.466`); in the first 3 columns (`CD3`, `CD4`, `CD8`), `7/15` SDs shift by exact `-1.00` and `5/15` shift by `-1` with transposed decimal digits (`4.86->3.68`, `6.43->5.34`, `7.39->6.93`, `8.64->7.46`, `11.84->10.48`).
     - **Why simple benign explanations do not fit the math:** Adding 200 patients and changing group ratios (`80/148` -> `202/226`, `32/116` -> `17/209`) cannot leave 20/20 SDs across four columns identical to 2–3 decimal places while shifting 23/30 means by exact whole integers. Nor can a uniform assay/calibration offset explain different integer shifts on different rows of the same column (e.g., `CD4+`: `-10`, `-10`, `-4.53`, `-4`, `-5`), which directly caused `Hp(+)` `CD4+` (`25.51%`) to fall below both of its own subgroups (`33.74%` and `30.75%`).
   - **Provenance and reporting overlap:** Same lead author, hospital, and office phone/fax (`+86-554-6658770` / `+86-554-6662469`); overlapping recruitment (`Aug 2000–Apr 2002` vs `Sept 2000–Dec 2002`, 20 months overlap); identical age range (`14–67`); identical 4 reagent batch numbers (`011215`, `1002-21`, `1006-32`, `1008-25`); near-verbatim Methods/Discussion text (`sheep anti-guineapig IgG` -> `sleep anti-guineapig IgG`); 2004 drops all four 2003 coauthors (including corresponding author Chao-Pin Li), credits a 2003 provincial grant (`No. 2003kj111`) that post-dates the reported Dec 2002 enrollment end, never cites the 2003 paper, and duplicates Reference 15 as Reference 32 (`Touati et al. 2003`).

### Full 35-Cell Comparison (`2004` minus `2003`)

| Marker | `Hp(-)` ΔMean / ΔSD | `Hp(+)` ΔMean / ΔSD | `Hp-L(-)` ΔMean / ΔSD | `Hp-L(+)` ΔMean / ΔSD | `Total` ΔMean / ΔSD |
|---|---|---|---|---|---|
| **CD3+** | **−5.00** / **−1.00** | −5.01 / **−1.00** | −5.06 / −0.03 | −5.02 / −0.07 | **−5.00** / −0.22 |
| **CD4+** | **−10.00** / **−1 & swap** (`.86→.68`) | **−10.00** / **−1.00** | −4.53 / **−1 & swap** (`.43→.34`) | **−4.00** / **−1.00** | **−5.00** / **−1.00** |
| **CD8+** | **−4.00** / **−1 & swap** (`.39→.93`) | **−5.00** / **−1 & swap** (`.64→.46`) | **−5.00** / **−1 & swap** (`.84→.48`) | **−5.00** / **−1.00** | **−5.00** / **−1.00** |
| **CD4/CD8** | −0.19 / **0.00** | −0.12 / **0.00** | −0.18 / **0.00** | −0.16 / **0.00** | **swap** (`1.61→1.16`) / **0.000** (`0.466`) |
| **IL-2** | **−1.10** / **0.00** | **−1.10** / **0.00** | **−1.10** / **0.00** | **−1.00** / **0.00** | **−1.00** / **0.00** |
| **IL-6** | **−4.00** / **0.00** | **−5.00** / **0.00** | **−6.00** / **0.00** | **−3.00** / **0.00** | **−3.00** / **0.00** |
| **IL-8** | **−4.00** / **0.00** | **−6.00** / **0.00** | **−5.00** / **0.00** | **−5.00** / **0.00** | **−6.00** / **0.00** |

## Scope & Limits

This audit is based solely on the published articles and public citation databases; no individual-level hospital, pathology, or ELISA records are available. It documents verified methodological limitations and mathematical/table discrepancies without inferring intent or alleging misconduct; resolving how Tables 3–4 were produced requires independent review of original raw records.
