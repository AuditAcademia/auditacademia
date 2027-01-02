# AFNI 3dClustSim May 2015 edge fix

Pinned AFNI commit: `2baf57105ef0` (12 May 2015), “deal with edge effects in 3dClustSim”; parent `0282a85deb17…`. The AFNI help page section “SMOOTHING CHANGE -- May 2015” describes adding padding slices before smoothing and cutting back to the requested volume; the new `-nopad` option restores the old path.

**Benchmark rates.** Eklund, Nichols and Knutsson (2016, PMC4948312), Results section “Why Does AFNIs Monte Carlo Approach, Unreliant on RFT, Not Perform Better?”, paragraph beginning “We note that FWE rates are lower with the bug-fixed 3dClustSim function”: two-sample t tests, Beijing data, E2 paradigm, 6-mm smoothing: false-positive rate falls from **31.0% to 27.1%** at CDT `P=0.01`, and **11.5% to 8.6%** at CDT `P=0.001`.

**Independent known-input check.** `afni_verify.py` ports the pinned `generate_image` paths (`generate_fim_padded` / `generate_fim_unpadded`) and `FIR_blur_volume_3d` weights. On an `11³` grid, 3-mm voxels, 9-mm FWHM (`sigma=3.821948101`, FIR half-length 4, padding 5), the same underlying standard-normal field is used in both arms: old mirrors the core at its edges; new blurs a padded field and crops the same core. After the program’s L2 normalisation:

- Analytic mirror-duplication expectation for a 3×3×3 corner block: **1.408965440** old vs **1.0** padded interior.
- 1,000 paired fields: old **1.409012** (sd 1.4093), new **1.021863** (sd 0.8346); mean max |old−new| = **2.7453** (max 5.5546).
- Representative seed 20261231: old corner 2.5751 vs new 1.3322; max |diff| 2.1845.

`output.txt` records the run. This is a code-effect measurement only; it names no individual paper as affected. The standalone port reproduces the pinned smoothing path; the full AFNI binary was not built. The 2016 benchmark numbers are recorded from the paper rather than rerun.
