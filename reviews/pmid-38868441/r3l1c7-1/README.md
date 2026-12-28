# Xue 2024 printed a stoichiometrically invalid ammonium mass-balance ODE (-r_degr * Amm), tuned its "R^2 = 0.98" model post-hoc with an arbitrary 1/3 factor, reported zero 250L runs approaching 1e12 GC/mL, mixed qPCR and dPCR on Figure 7D, and showed a 4.2x jump in bulk host-cell DNA per 1E12 GC

Adeno-associated virus perfusion enhanced expression: A commercially scalable, high titer, high quality producer cell line process
[PMID 38868441](https://pubmed.ncbi.nlm.nih.gov/38868441/) · [PMC11166877](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166877/) · [doi:10.1016/j.omtm.2024.101266](https://doi.org/10.1016/j.omtm.2024.101266)

## What holds

- **Short-window perfusion enables higher infection VCD without severe qP collapse:** In bench-scale and 250L runs, abbreviated perfusion (`2–48 hpi`) supported `3x` to `6x` higher infection cell densities while maintaining roughly batch-level cell-specific productivity (`qP`), raising volumetric harvest titer across tested clones (`3.11x` to `8.74x` over batch controls in Figs. 5D, 6D, and 7D).
- **CSPR unit conversion and CCD run count check out:** `3.5 VVD / 7e6 vc/mL = 500.0 pL/cell/day` (p. 11), and a 6-factor half-fraction central composite design (`2^(6-1) + 2*6 + 4 = 48` runs = 2 blocks of 24 Ambr250 reactors, p. 11) supports all 28 quadratic model terms plus 1 block effect.
- **Fig. 5D and Fig. 6D hu37-clone 1 ratio agrees:** `5.07e11 / 1.63e11 = 3.11x` matches the `3.11x` fold-change bar in Fig. 5D.
- **Impurity clearance across the reported downstream step:** In Table S1 (Document S1), AEX reduced bulk host-cell DNA from `264` to `0.51 ng/1E12 GC` (`2.71` LRV) and clarified-harvest HeLa HCP from `2.8e5` to `<6 ng/mL` (though final Drug Substance impurity levels are not reported).

## Machine-verified mathematical, assay, and reporting discrepancies

1. **The printed ammonium mass-balance ODE (p. 11, PDF and PMC XML) is stoichiometrically invalid, the "R^2 = 0.98" model was tuned post-hoc, and citations 25 and 27 are swapped.**
   - Page 11 prints `q_Amm = (1/Cv) * (D*(Amm - Amm_medium) + dAmm/dt - r_degr * Amm)`, multiplying the glutamine degradation constant (`r_degr = 0.08/day`) by `Amm` instead of `Gln` (`- r_degr * Gln`, cf. Clincke et al. 2013, Ref. 27). Rearranged for `dAmm/dt`, the printed formula creates ammonium autocatalytically from ammonium itself: in a 5-day cell-free incubation (`Gln0 = 6 mM`, `Amm0 = 0 mM`), correct stoichiometry gives `1.981 mM` ammonium (analytical `1.978 mM`), whereas the printed ODE gives `0.000 mM`; in a 3-day depleted-glutamine / high-ammonium window (`Gln0 = 0.5 mM`, `Amm0 = 4.0 mM`), it introduces a `+0.976 mM` spurious error; and when extracting `q_Amm` from batch data (`Gln = 5 mM`, `Amm = 1 mM`, `dAmm/dt = 1.5 mM/day`, `Cv = 1.3e6`), it biases `q_Amm` upward by `+29.1%`.
   - Results (p. 4) reports `"overall R^2 = 0.98"` for VCD and metabolites, but Discussion (p. 8) admits *"We selected an arbitrary factor of one-third to better align the data values with the model"* after day 2, and Methods (p. 11) uses an exponential plus 4-parameter cubic regression for VCD with no held-out test set. Moreover, Results (p. 4) states lactate and ammonium stayed `"up to approximately 2.5 g/L and 2.5 mM"`, whereas Fig. 5C shows lactate hitting `~6.5 g/L` (`72 mM`) and ammonium hitting `~5.4 mM` at `72–120 hpi` after perfusion stops.
   - Citations 25 and 27 are swapped on p. 11: Ref. 25 (Jagušić et al. 2016, PMID 25904557) studies L-glutamine decomposition in liquid MEM rather than perfusion mass balances, whereas Ref. 27 (Clincke et al. 2013, PMID 23436789) contains the CHO perfusion mass-balance equations (with `- r_degr * Gln` and measured `r_degr = 0.046/day`, not `7–10%/day`).

2. **No large-scale (250L) run approached `1 x 10^12 GC/mL`, Figure 7D mixes qPCR and dPCR on a dPCR-labeled axis, and Figure 7D contradicts Figure 6D's assay label.**
   - Abstract (p. 1) claims `"demonstrated across multiple serotypes in large scale cell culture with titers approaching 1 x 10^12 GC/mL"`. In Fig. 7D, all four 250L runs sit below half that figure: `hu37-clone 1` (APEX P1 only, `n = 1`) `~4.94e11`, `hu37-clone 2` (APEX P2, `n = 2`) `~4.58e11` and `~4.39e11`, and `AAV8-clone 3` (APEX P2, `n = 1`) `~2.80e11 GC/mL`. The only run approaching `1e12` is a single (`n = 1`) 3L bench-scale confirmation of `hu37-clone 1` (`9.5e11 GC/mL`, qPCR, Fig. 6D), which was never shown at 250L in APEX P2.
   - In Fig. 7D (`Y-axis: AAV Titer (GC/mL, dPCR)`), `AAV8-clone 3` mixes qPCR (`3L Batch = 3.96e10`, `Ambr250 ~ 5.07e11`) with dPCR (`3L ~ 2.30e11`, `250L ~ 2.80e11`) into one pooled `"3.46e11"` mean, concealing a `-45%` to `-55%` drop from Ambr250 to 3L/250L. Furthermore, `hu37-clone 1` 3L Batch (`1.63e11`) and 3L APEX P1 (`~5.04e11`) in Fig. 7D (labeled dPCR) match the qPCR numbers in Fig. 6D (`1.63e11`, `5.07e11`), contradicting Fig. 7D's caption.

3. **DoE prediction ratios (p. 5), Figure 2 fold-drops (p. 2), and Table S1 impurity/potency claims (p. 4, Document S1) do not follow from the printed numbers.**
   - Against Fig. 6D's Batch (`1.63e11`) and APEX P1 (`5.07e11`), the predicted `1.2e12 GC/mL` is **`+136.7%`** above APEX P1 and **`7.36-fold`** above Batch (not `"89% increase"` or `"6-fold"` as stated on p. 5; those figures roughly match the `n = 1` observed `9.5e11` run at `+87.4%` and `5.83-fold`, which fell **`-20.8%` below** the `1.2e12` prediction). Four of five DoE factors hit design-space boundaries (`35 C`, `MOI 100`, `7e6 vc/mL`, `3.5 VVD`), and `1.2e12` in Fig. 6C is evaluated at `MOI = 100` rather than the selected `MOI = 50`.
   - Page 2 states Fig. 2C/2D showed a `"10-fold"` titer drop and `"100-fold"` qP drop across `1.3` to `5.2e6 vc/mL` (`4.0x` VCD). A `10x` titer drop at `4x` VCD yields `40x` qP drop, not `100x`; pixel-calibrated log10 bars in Fig. 2C/2D actually show `25x` (`3.2`) to `335x` (`5.2`) titer drops and `65x` to `1,470x` qP drops.
   - In Table S1 (Document S1), bulk-harvest host-cell DNA is already normalized per `1E12 GC` yet jumped **`4.19-fold`** (`63` to `264 ng/1E12 GC`), contradicting claims (pp. 4, 9) that impurities rose only proportionally to cell mass. Residual wild-type Ad5 DNA jumped `5.41-fold` in bulk harvest (`9.8e10` to `5.3e11 GC/mL`) and is reported only at AEX flowthrough (`7.5e6 GC/mL`, not final Drug Substance, with no infectious Ad5, HPV-18 E6/E7, or rcAAV assays). Drug Substance relative potency fell `-20%` (`80%` vs `100%`, undisclosed `n`/clone/scale) and was declared `"equivalent"` solely on a `25%` assay variability figure with no equivalence test.
   - Discussion (p. 9) claims `"6- to 8-fold"` titer increases `"readily outweighed"` capital and operating costs with zero cost model or financial data, despite Table 1 requiring `9.71–10.00` vessel volumes of media (`~2,427 L` per 250L batch, including `10%` proprietary feed) plus `3x–6x` more Ad5 helper virus and ATF-6 consumables.

4. **Pervasive figure, unit, label, and citation errors plus zero data/materials availability.**
   - Fig. 4B–D legends/caption print `3.2 x 10^6 vc/mL` while Results (p. 3) and Discussion (p. 7) both print `2.6 x 10^6 vc/mL`; Fig. 4 caption mislabels Panel D (`qP with lower pH`) as `CSPR`; Fig. 4A misspells `"lacate"`, labels axes `mmol` instead of `mM`, and adds `66 mOsm/kg` without an osmolality control; Fig. 3B (`qGlc`) and Fig. 4C (`qLac`) print dimensionally invalid units `ug/L-cell-day` (volume cancels to `ng/cell/day`); Fig. 4F (`qNH4+`) mislabels its y-axis `Ammonium (mM)`; Fig. 5C right y-axis prints `Gln/Glu (mM)` instead of `Gln/NH4 (mM)`; Discussion p. 7 cites `Figure 3` instead of `Figure 4`; Methods p. 11 cites `Figure 6B` for `CSPR = 500 pL/cell/day` (absent from Fig. 6B, whose `200/350/450` bars have no error bars); Ref. 10 (p. 12) cites the 1-page PLOS ONE Correction DOI (`10.1371/journal.pone.0213211`) paired with the original paper's page numbers (`1–18`).
   - All authors were Ultragenyx Pharmaceutical Inc. employees with patent `WO2023172491A1`; Data and Code Availability (p. 12) refuses all materials, datasets, and protocols; no statistical methods section exists; and `n` is omitted across Figs. 2, 4, 5A–C, 6A–B, 7, and Table S1.

## Repeat the check

Run the standalone verification script with Python 3.10+ (standard library only, no network requests):

```sh
python -I audit.py
```

Compare standard output with [results.txt](results.txt). To also repeat pixel-calibrated bar checks from figures extracted out of official Elsevier Document S2 (`1-s2.0-S2329050124000822-mmc2.pdf`, SHA-256 `a80fc49828d1a41f0f57172991db2472c1cd21c4bb7676e7469123924af816ea`), pass `--fig-dir <folder>`.

## Limits

Raw bioreactor trajectories, individual replicate counts (`n`), the 48-run JMP DoE table and regression coefficients, the 20 metabolic ODE input values, proprietary media/feed formulations, primer sequences, final Drug Substance impurity/infectious-Ad5 assays, and manufacturing cost-of-goods data were withheld by Ultragenyx Pharmaceuticals (p. 12) and could not be checked directly.
