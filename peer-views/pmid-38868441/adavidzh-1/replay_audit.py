#!/usr/bin/env python3
"""
Independent arithmetic, bioprocess mass-balance, and ODE verification script
for Xue et al., Molecular Therapy: Methods & Clinical Development 32 (2024) 101266
(PMID 38868441, PMCID PMC11166877, doi:10.1016/j.omtm.2024.101266).

Runs standalone with Python 3.10+ standard library only (no network requests).
Optionally accepts --fig-dir <path> containing extracted JPEG figures p3_img0.jpeg,
p6_img0.jpeg, p7_img0.jpeg, and p8_img0.jpeg (requires Pillow + NumPy) to repeat
pixel-calibrated bar-height verification.
"""
import argparse
import math
import os
import sys


def verify_arithmetic_and_ratios() -> None:
    print("=== 1. PRINTED TITER ARITHMETIC: FIG. 6D & FIG. 7D VS TEXT (pp. 2, 5, 7-9) ===")
    # Fig. 6D (p. 7, hu37-clone 1, 3L bioreactors, qPCR):
    batch_c1 = 1.63e11  # n=12
    p1_c1 = 5.07e11     # n=4
    p2_c1_obs = 9.5e11  # n=1
    p2_c1_pred = 1.2e12 # JMP CCD profiler prediction (p. 5, Fig. 6C)

    print(f"Fig. 6D APEX P1 / Batch            = {p1_c1 / batch_c1:.3f}x  (matches Fig. 5D hu37 ~3.11x)")
    print(f"Fig. 6D Predicted 1.2e12 vs P1     = +{(p2_c1_pred / p1_c1 - 1) * 100:.2f}%  (text p. 5 prints +89%)")
    print(f"Fig. 6D Predicted 1.2e12 vs Batch  = {p2_c1_pred / batch_c1:.2f}x  (text p. 5 prints 6-fold)")
    print(f"Fig. 6D Observed 9.5e11 (n=1) vs P1    = +{(p2_c1_obs / p1_c1 - 1) * 100:.2f}%")
    print(f"Fig. 6D Observed 9.5e11 (n=1) vs Batch = {p2_c1_obs / batch_c1:.2f}x")
    print(f"Fig. 6D Observed 9.5e11 vs Predicted 1.2e12 = {(p2_c1_obs / p2_c1_pred - 1) * 100:.2f}% shortfall")

    # Fig. 7D (p. 8, printed batch and across-scale APEX means):
    c1_b, c1_a = 1.63e11, 5.84e11
    c2_b, c2_a = 6.45e10, 4.55e11
    c3_b, c3_a = 3.96e10, 3.46e11
    print(f"\nFig. 7D hu37-clone 1 (APEX P1) mean / Batch = {c1_a / c1_b:.2f}x  (text p. 5 states 3-fold)")
    print(f"Fig. 7D hu37-clone 2 (APEX P2) mean / Batch = {c2_a / c2_b:.2f}x  (text p. 5 states ~6-fold)")
    print(f"Fig. 7D AAV8-clone 3 (APEX P2) mean / Batch = {c3_a / c3_b:.2f}x  (text p. 5 states ~6-fold; mixes qPCR & dPCR)")

    # Fig. 2C/2D consistency check (p. 2):
    # qP = Titer / iVCD (p. 11). Moving iVCD from 1.3e6 to 5.2e6 is a 4.0x VCD increase.
    vcd_ratio_1_3 = 5.2 / 1.3
    vcd_ratio_1_2 = 3.2 / 1.3
    print(f"\nFig. 2 VCD ratios: 3.2/1.3 = {vcd_ratio_1_2:.2f}x; 5.2/1.3 = {vcd_ratio_1_3:.2f}x")
    print(f"If titer fell 10-fold (text p. 2) at 4.0x VCD, implied qP drop = {10.0 * vcd_ratio_1_3:.1f}-fold (text prints 100-fold)")

    # CSPR unit conversion (p. 11) and APEX P2 cell-specific productivity:
    vvd_p2 = 3.5   # day^-1
    ivcd_p2 = 7.0e6  # vc/mL
    cspr_p2 = (vvd_p2 / ivcd_p2) * 1e9  # 1 mL = 10^9 pL
    qp_batch_c1 = batch_c1 / 1.3e6
    qp_p2_c1 = p2_c1_obs / ivcd_p2
    print(f"\nCSPR check: 3.5 VVD / 7e6 vc/mL = {cspr_p2:.1f} pL/cell/day (matches p. 11)")
    print(f"Implied qP (hu37-clone 1): Batch (1.3e6) = {qp_batch_c1:.3e} GC/cell; APEX P2 (7e6, 9.5e11) = {qp_p2_c1:.3e} GC/cell ({qp_p2_c1/qp_batch_c1:.2f}x)")

    # CCD quadratic model degrees of freedom (p. 11):
    k = 6
    n_quad_terms = 1 + k + math.comb(k, 2) + k
    n_ccd_half = (2 ** (k - 1)) + (2 * k) + 4
    print(f"CCD (k=6): full quadratic terms = {n_quad_terms} (+1 block = {n_quad_terms + 1}); 2^(6-1)+2*6+4 = {n_ccd_half} runs (2 blocks of 24)")


def verify_table_s1_and_media_budget() -> None:
    print("\n=== 2. TABLE S1 PRODUCT QUALITY & TABLE 1 MEDIA BUDGET ===")
    # Table S1 (Document S1, p. 1):
    hcdna_bh_b, hcdna_bh_a = 63.0, 264.0          # ng / 1E12 GC (already normalized to titer!)
    hcdna_aex_b, hcdna_aex_a = 0.95, 0.51         # ng / 1E12 GC
    hcp_ch_b, hcp_ch_a = 1.2e5, 2.8e5             # ng/mL
    ad5_bh_b, ad5_bh_a = 9.8e10, 5.3e11           # GC/mL
    ad5_ft_b, ad5_ft_a = 1.3e7, 7.5e6             # GC/mL (AEX Membrane Flowthrough; final DS not reported)
    pot_b, pot_a = 100.0, 80.0                    # % relative potency

    print(f"Host cell DNA (ng/1E12 GC) Bulk Harvest APEX/Batch = {hcdna_bh_a / hcdna_bh_b:.2f}x (elevated per 1E12 GC)")
    print(f"Host cell DNA AEX Elution APEX/Batch               = {hcdna_aex_a / hcdna_aex_b:.2f}x")
    print(f"Host cell DNA LRV (Bulk -> AEX Elution): Batch = {math.log10(hcdna_bh_b / hcdna_aex_b):.2f}, APEX = {math.log10(hcdna_bh_a / hcdna_aex_a):.2f}")
    print(f"Host cell protein (ng/mL) Clarified Harvest APEX/Batch = {hcp_ch_a / hcp_ch_b:.2f}x")
    print(f"Residual Ad5 DNA (GC/mL) Bulk Harvest APEX/Batch   = {ad5_bh_a / ad5_bh_b:.2f}x")
    print(f"Residual Ad5 DNA AEX Flowthrough APEX/Batch        = {ad5_ft_a / ad5_ft_b:.2f}x (7.5e6 GC/mL still present; final DS omitted)")
    print(f"Residual Ad5 DNA LRV (Bulk -> AEX FT): Batch = {math.log10(ad5_bh_b / ad5_ft_b):.2f}, APEX = {math.log10(ad5_bh_a / ad5_ft_a):.2f}")
    print(f"Relative potency Drug Substance: APEX = {pot_a:.0f}% vs Batch = {pot_b:.0f}% ({pot_a - pot_b:+.0f} pp)")

    # Table 1 (p. 6) total media volume for APEX P2:
    # Day 0: 1.0 VV initial; Day 3: 0.5 VVD growth media (1 d); Day 4: 1.5 VVD prod media (1 d);
    # Day 5->7 (2 hpi to 48 hpi = 46 h): 3.5 VVD prod media.
    vv_46h = 1.0 + 0.5 + 1.5 + 3.5 * (46.0 / 24.0)
    vv_48h = 1.0 + 0.5 + 1.5 + 3.5 * 2.0
    print(f"\nTable 1 APEX P2 total media volume = {vv_46h:.2f} VV (46 h prod) to {vv_48h:.2f} VV (48 h prod)")
    print(f"At 250 L scale: {vv_46h * 250:.0f} L to {vv_48h * 250:.0f} L total media per batch (vs 250 L batch)")

    # Fig. 4A osmolality increment (p. 3, 5):
    # Adding 30 mM Na-lactate + 3 mM NH4Cl without an osmolality control
    osm_add = 2 * 30 + 2 * 3
    print(f"Fig. 4A max salt addition (30 mM Na-lactate + 3 mM NH4Cl) = ~+{osm_add} mOsm/kg (no salt/osmolality control)")


def verify_ammonium_ode_bug() -> None:
    print("\n=== 3. MASS-BALANCE ODE BUG VERIFICATION (p. 11, PDF & PMC XML) ===")
    # Printed equation (p. 11, PMC XML Formula 5):
    #   q_Amm = (1/Cv) * (D*(Amm - Amm_med) + dAmm/dt - r_degr * Amm)
    # Solving for dAmm/dt gives:
    #   dAmm/dt = Cv*q_Amm - D*(Amm - Amm_med) + r_degr * Amm   [BUG: Amm creates Amm!]
    # Stoichiometrically correct equation (Gln -> PCA + NH4+ at rate r_degr * Gln, cf. Clincke et al. 2013 Ref. 27):
    #   q_Amm = (1/Cv) * (D*(Amm - Amm_med) + dAmm/dt - r_degr * Gln)
    #   dAmm/dt = Cv*q_Amm - D*(Amm - Amm_med) + r_degr * Gln
    r_degr = 0.08   # day^-1 (p. 11)
    dt = 1.0 / 24.0 # 1-hour Euler step (p. 11)

    # Case A: Cell-free medium incubation at 37 C (Cv=0, D=0, Gln0=6.0 mM, Amm0=0.0 mM, 5 days)
    gln = 6.0
    amm_correct = 0.0
    amm_printed = 0.0
    for _ in range(5 * 24):
        amm_correct += (r_degr * gln) * dt
        amm_printed += (r_degr * amm_printed) * dt
        gln += (-r_degr * gln) * dt
    exact_amm = 6.0 * (1.0 - math.exp(-r_degr * 5.0))
    print(f"Test A (cell-free 5 d, Gln0=6 mM, Amm0=0 mM):")
    print(f"  Analytical Gln->NH4+ = {exact_amm:.3f} mM | Euler correct = {amm_correct:.3f} mM | Printed ODE = {amm_printed:.3f} mM")

    # Case B: Post-perfusion low-Gln / high-Amm window (Cv=0, D=0, Gln0=0.5 mM, Amm0=4.0 mM, 3 days)
    gln = 0.5
    amm_correct = 4.0
    amm_printed = 4.0
    for _ in range(3 * 24):
        amm_correct += (r_degr * gln) * dt
        amm_printed += (r_degr * amm_printed) * dt
        gln += (-r_degr * gln) * dt
    print(f"Test B (post-48 hpi depleted-Gln 3 d, Gln0=0.5 mM, Amm0=4.0 mM):")
    print(f"  Euler correct = {amm_correct:.3f} mM (+{amm_correct - 4.0:.3f}) | Printed ODE = {amm_printed:.3f} mM (+{amm_printed - 4.0:.3f}, error = +{amm_printed - amm_correct:.3f} mM)")

    # Case C: Extracting cellular q_Amm from batch data (D=0, Cv=1.3e6 vc/mL, Gln=5.0 mM, Amm=1.0 mM, dAmm/dt=1.5 mM/d)
    cv_1e6 = 1.3
    damm_dt = 1.5
    gln_v, amm_v = 5.0, 1.0
    q_correct = (damm_dt - r_degr * gln_v) / cv_1e6
    q_printed = (damm_dt - r_degr * amm_v) / cv_1e6
    print(f"Test C (batch q_Amm extraction, Gln=5 mM, Amm=1 mM, dAmm/dt=1.5 mM/d, Cv=1.3e6):")
    print(f"  Correct q_Amm = {q_correct:.3f} pmol/cell/day | Printed q_Amm = {q_printed:.3f} pmol/cell/day ({(q_printed / q_correct - 1) * 100:+.1f}% bias)")

    # Dimensional analysis check for Fig. 3B (qGlc) and Fig. 4C (qLac):
    # (1 g/L) / (1e6 cells/mL) / (1 day) = (1 g/L) / (1e9 cells/L) / day = 1e-9 g/cell/day = 1 ng/cell/day
    # Printing "ug/L-cell-day" retains an uncancelled volume unit (L^-1).
    print("\nDimensional check (Fig. 3B qGlc, Fig. 4C qLac):")
    print("  (1 g/L) / (1e6 cells/mL) / day = 1e-9 g/cell/day = 1 ng/cell/day (volume cancels; printed 'ug/L-cell-day' is dimensionally invalid)")


def verify_figure_pixels(fig_dir: str) -> None:
    import numpy as np
    from PIL import Image

    print("\n=== 4. OPTIONAL PIXEL-CALIBRATED BAR VERIFICATION ===")
    # Fig. 2C & 2D
    p3 = os.path.join(fig_dir, "p3_img0.jpeg")
    if os.path.exists(p3):
        im = np.array(Image.open(p3).convert("RGB"))
        H, W, _ = im.shape
        for name, x_rng, log_min, log_max in [
            ("Fig. 2C Volumetric Titer (log10)", (0, int(W * 0.5)), 6.0, 12.0),
            ("Fig. 2D Cell qP (log10)", (int(W * 0.5), W), 0.0, 6.0),
        ]:
            crop = im[int(H * 0.52):, x_rng[0]:x_rng[1]]
            gray = crop.mean(axis=2)
            yx = int(np.argmax((gray < 60).sum(axis=0)[:int(crop.shape[1] * 0.4)]))
            xy = int(np.argmax((gray[:, yx:] < 60).sum(axis=1)))
            tc = gray[:, max(0, yx - 10):yx - 2].mean(axis=1)
            tr = np.where(tc < 140)[0]
            ticks, g = [], [tr[0]]
            for r in tr[1:]:
                if r <= g[-1] + 3:
                    g.append(r)
                else:
                    ticks.append(float(np.mean(g)))
                    g = [r]
            ticks.append(float(np.mean(g)))
            ticks = [t for t in ticks if t <= xy + 3]
            y_top, y_bot = ticks[0], ticks[-1]
            rgb_row = crop[int(y_bot) - 10, yx + 5:]
            not_white = rgb_row.min(axis=1) < 200
            segs, i = [], 0
            while i < len(not_white):
                if not_white[i]:
                    j = i
                    while j < len(not_white) and not_white[j]:
                        j += 1
                    if j - i > 20:
                        segs.append((i + yx + 5, j + yx + 5))
                    i = j
                else:
                    i += 1
            vals = []
            for lbl, (x0, x1) in zip(["1.3", "3.2", "5.2"], segs):
                patch = crop[int(y_top):int(y_bot), [x0 + 10, x1 - 10]]
                top_y = int(y_top) + int(np.where((patch.min(axis=2) < 200).all(axis=1))[0][0])
                val = 10 ** (log_min + (log_max - log_min) * (y_bot - top_y) / (y_bot - y_top))
                vals.append(val)
            print(f"{name}: 1.3={vals[0]:.2e}, 3.2={vals[1]:.2e} ({vals[0]/vals[1]:.1f}x drop), 5.2={vals[2]:.2e} ({vals[0]/vals[2]:.1f}x drop)")

    # Fig. 7D
    p8 = os.path.join(fig_dir, "p8_img0.jpeg")
    if os.path.exists(p8):
        im = np.array(Image.open(p8).convert("RGB"))
        H, W, _ = im.shape
        crop = im[int(H * 0.52):, int(W * 0.40):int(W * 0.92)]
        gray = crop.mean(axis=2)
        yx = int(np.argmax((gray < 60).sum(axis=0)[:int(crop.shape[1] * 0.35)]))
        xy = int(np.argmax((gray[:, yx:] < 60).sum(axis=1)))
        tc = gray[:, max(0, yx - 12):yx - 2].mean(axis=1)
        tr = np.where(tc < 140)[0]
        ticks, g = [], [tr[0]]
        for r in tr[1:]:
            if r <= g[-1] + 3:
                g.append(r)
            else:
                ticks.append(float(np.mean(g)))
                g = [r]
        ticks.append(float(np.mean(g)))
        ticks = [t for t in ticks if t <= xy + 3]
        y_top, y_bot = ticks[0], ticks[-1]
        band = crop[int(y_bot) - 24:int(y_bot) - 4, yx + 5:]
        has_ink = (band.min(axis=2) < 200).mean(axis=0) > 0.3
        segs, i = [], 0
        while i < len(has_ink):
            if has_ink[i]:
                j = i
                while j < len(has_ink) and has_ink[j]:
                    j += 1
                if j - i > 14:
                    segs.append((i + yx + 5, j + yx + 5))
                i = j
            else:
                i += 1
        names = [
            "c1_Batch(3L)", "c1_Ambr250", "c1_3L", "c1_250L",
            "c2_Batch(3L)", "c2_Ambr250", "c2_3L", "c2_250L-1st", "c2_250L-2nd",
            "c3_Batch(3L)", "c3_Ambr250", "c3_3L", "c3_250L"
        ]
        vals = {}
        for lbl, (x0, x1) in zip(names, segs):
            y = int(y_bot) - 5
            while y > 100:
                if "Batch" in lbl:
                    if not (crop[y, x0:x0 + 3].mean() < 160 and crop[y, x1 - 3:x1].mean() < 160):
                        break
                else:
                    if (crop[y, x0 + 3:x1 - 3].min(axis=1) < 200).mean() < 0.7:
                        break
                y -= 1
            vals[lbl] = 8.0e11 * (y_bot - (y + 1)) / (y_bot - y_top)
        print("Fig. 7D pixel-calibrated bars (GC/mL):")
        for k, v in vals.items():
            print(f"  {k:14s}: {v:.2e}")
        print(f"  Clone 1 Ambr250->250L: {(vals['c1_250L']/vals['c1_Ambr250']-1)*100:.1f}%")
        print(f"  Clone 3 Ambr250(qPCR)->3L(dPCR): {(vals['c3_3L']/vals['c3_Ambr250']-1)*100:.1f}%, ->250L(dPCR): {(vals['c3_250L']/vals['c3_Ambr250']-1)*100:.1f}%")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify calculations and ODEs in Xue et al. (2024).")
    parser.add_argument("--fig-dir", default=None, help="Optional folder with extracted PDF figure JPEGs.")
    args = parser.parse_args()
    verify_arithmetic_and_ratios()
    verify_table_s1_and_media_budget()
    verify_ammonium_ode_bug()
    if args.fig_dir:
        verify_figure_pixels(args.fig_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
