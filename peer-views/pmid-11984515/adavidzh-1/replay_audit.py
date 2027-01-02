"""Independent quantitative audit of Liu et al., Gastroenterology 2002;122:1286-1294 (PMID 11984515).

Reads only transcribed counts printed in the article (and optionally verifies the SHA-256 of a
local PDF copy passed as argv[1]). Makes no network requests.
"""

from __future__ import annotations

import hashlib
import math
import sys
from pathlib import Path

from scipy import stats

EXPECTED_PDF_SHA256 = "fde439286853f93010996a2628591cfc0447d3c609444b416c9641871c4ab0ca"


def fisher_and_chi2(label: str, a: int, b: int, c: int, d: int) -> None:
    table = [[a, b], [c, d]]
    chi2_raw, p_raw, _, _ = stats.chi2_contingency(table, correction=False)
    chi2_yates, p_yates, _, _ = stats.chi2_contingency(table, correction=True)
    odds_ratio, p_fisher = stats.fisher_exact(table)
    or_str = f"{odds_ratio:.3f}" if math.isfinite(odds_ratio) else "inf"
    print(
        f"  {label}: [[{a}, {b}], [{c}, {d}]] | "
        f"Fisher OR={or_str}, p={p_fisher:.4g} | "
        f"chi2={chi2_raw:.3f} (p={p_raw:.4g}) | "
        f"Yates chi2={chi2_yates:.3f} (p={p_yates:.4g})"
    )


def main() -> None:
    if len(sys.argv) > 1:
        pdf_path = Path(sys.argv[1])
        digest = hashlib.sha256(pdf_path.read_bytes()).hexdigest()
        match = digest == EXPECTED_PDF_SHA256
        print(f"PDF SHA-256 check ({pdf_path.name}): {digest} | matches={match}")
        print()

    print("=== 1. COHORT TOTALS AND CENTER/SEX/TISSUE CHECKS ===")
    centers = {
        "GELD France": 33,
        "NKI Netherlands": 32,
        "Bologna Italy": 24,
        "German MALT Study Group": 18,
        "UCL London": 4,
    }
    total_n = sum(centers.values())
    print(f"  Centers sum: {' + '.join(str(v) for v in centers.values())} = {total_n} (printed: 111)")

    # 2x2x2 counts from Results (pp. 1289-1290) and Figure 3 (p. 1291)
    cr_1e_neg, cr_1e_pos = 46, 1
    cr_2e_neg, cr_2e_pos = 0, 1
    nr_1e_neg, nr_1e_pos = 17, 26
    nr_2e_neg, nr_2e_pos = 4, 16

    tot_cr = cr_1e_neg + cr_1e_pos + cr_2e_neg + cr_2e_pos
    tot_nr = nr_1e_neg + nr_1e_pos + nr_2e_neg + nr_2e_pos
    tot_1e = cr_1e_neg + cr_1e_pos + nr_1e_neg + nr_1e_pos
    tot_2e = cr_2e_neg + cr_2e_pos + nr_2e_neg + nr_2e_pos
    tot_pos = cr_1e_pos + cr_2e_pos + nr_1e_pos + nr_2e_pos
    tot_neg = cr_1e_neg + cr_2e_neg + nr_1e_neg + nr_2e_neg
    print(f"  CR={tot_cr}, NR={tot_nr}, Total={tot_cr + tot_nr}")
    print(f"  Stage IE={tot_1e} (CR={cr_1e_neg + cr_1e_pos}, NR={nr_1e_neg + nr_1e_pos})")
    print(f"  Stage >=IIE={tot_2e} (CR={cr_2e_neg + cr_2e_pos}, NR={nr_2e_neg + nr_2e_pos})")
    print(f"  t(11;18)+={tot_pos}/{total_n} ({tot_pos / total_n * 100:.2f}%, printed: 40%)")
    print(f"  t(11;18)-={tot_neg}/{total_n} ({tot_neg / total_n * 100:.2f}%)")

    # Sex counts: Overall 67 M, 44 F (p. 1289); Stage IE Table 2: CR 29 M / 18 F, NR 21 M / 22 F
    m_1e, f_1e = 29 + 21, 18 + 22
    m_2e, f_2e = 67 - m_1e, 44 - f_1e
    print(f"  Stage IE sex: {m_1e} M ({m_1e / tot_1e * 100:.1f}%), {f_1e} F")
    print(f"  Implied Stage >=IIE sex: {m_2e} M ({m_2e / tot_2e * 100:.1f}%), {f_2e} F")

    # Weighted means consistency (Table 2 vs overall text p. 1289)
    age_1e = (47 * 60 + 43 * 57) / 90
    age_2e_imp = (111 * 58 - (47 * 60 + 43 * 57)) / 21
    int_1e = (47 * 8.2 + 43 * 15) / 90
    int_2e_imp = (111 * 12 - (47 * 8.2 + 43 * 15)) / 21
    fu_1e = (47 * 38 + 43 * 30) / 90
    fu_2e_imp = (111 * 35 - (47 * 38 + 43 * 30)) / 21
    print(f"  Stage IE weighted means: age={age_1e:.2f} yr, interval={int_1e:.2f} mo, follow-up={fu_1e:.2f} mo")
    print(f"  Implied Stage >=IIE means: age={age_2e_imp:.2f} yr, interval={int_2e_imp:.2f} mo, follow-up={fu_2e_imp:.2f} mo")

    print("\n=== 2. PRINTED PROPORTIONS AND DISCREPANCIES ===")
    proportions = [
        ("Overall t(11;18)+ (p. 1289)", 44, 111, "40%"),
        ("Frozen tissue t(11;18)+ (p. 1289)", 9, 22, "41%"),
        ("FFPE tissue t(11;18)+ (p. 1289)", 35, 89, "39%"),
        ("Stage >=IIE NR (p. 1289)", 20, 21, "95%"),
        ("Stage IE NR (p. 1289)", 43, 90, "48%"),
        ("All NR t(11;18)+ (p. 1290)", 42, 63, "67%"),
        ("Stage IE NR t(11;18)+ (p. 1290)", 26, 43, "60%"),
        ("All NR t(11;18)- (p. 1291)", 21, 63, "33%"),
        ("Stage >=IIE t(11;18)+ ACTUAL (Fig. 3, p. 1291)", 17, 21, "80% (printed as 16 of 20 on p. 1290!)"),
        ("Stage >=IIE NR-only t(11;18)+ (Fig. 3)", 16, 20, "80%"),
        ("Ig-C2 intact at Stage >=IIE (p. 1290)", 14, 33, "42%"),
        ("No Ig-C2 at Stage >=IIE (pp. 1290-1291)", 3, 11, "27%"),
        ("Fig. 2B API2 E9 + MALT1 E5 (p. 1290)", 1, 44, "2%"),
        ("Fig. 2B API2 E7 + MALT1 E3 (p. 1290)", 1, 44, "2%"),
        ("Fig. 2B API2 E7 + MALT1 E5 (p. 1290)", 31, 44, "71% (exact 70.45% rounds to 70%)"),
        ("Fig. 2B API2 E7 + MALT1 E8 (p. 1290)", 7, 44, "16%"),
        ("Fig. 2B API2 E7 + MALT1 E9 (p. 1290)", 4, 44, "9%"),
    ]
    for label, num, den, printed in proportions:
        print(f"  {label}: {num}/{den} = {num / den * 100:.2f}% | printed: {printed}")

    print("\n=== 3. EXACT 2x2 CONTINGENCY AND BINOMIAL TESTS ===")
    p_bin_2e = stats.binomtest(20, 21, 0.5).pvalue
    p_bin_1e = stats.binomtest(43, 90, 0.5).pvalue
    print(f"  1-sample binomial vs 0.50: Stage >=IIE NR 20/21 p={p_bin_2e:.4g}; Stage IE NR 43/90 p={p_bin_1e:.4g}")
    fisher_and_chi2("Stage (>=IIE vs IE) x (NR vs CR)", 20, 1, 43, 47)
    fisher_and_chi2("All 111: t(11;18) (+ vs -) x (NR vs CR)", 42, 2, 21, 46)
    fisher_and_chi2("Stage IE (n=90): t(11;18) (+ vs -) x (NR vs CR)", 26, 1, 17, 46)
    fisher_and_chi2("Stage >=IIE (n=21): t(11;18) (+ vs -) x (NR vs CR)", 16, 1, 4, 0)
    fisher_and_chi2("Stage (>=IIE vs IE) x t(11;18)+ [true 17/21 vs 27/90]", 17, 4, 27, 63)
    fisher_and_chi2("NR only: Stage (>=IIE vs IE) x t(11;18)+ [16/20 vs 26/43]", 16, 4, 26, 17)
    fisher_and_chi2("Ig-C2 (intact vs absent) x Stage (>=IIE vs IE)", 14, 19, 3, 8)
    fisher_and_chi2("Frozen vs FFPE x t(11;18) (+ vs -)", 9, 13, 35, 54)
    fisher_and_chi2("Stage IE Sex (M vs F) x (CR vs NR)", 29, 18, 21, 22)
    fisher_and_chi2("Stage (>=IIE vs IE) x Sex (M vs F)", m_2e, f_2e, m_1e, f_1e)
    fisher_and_chi2("Stage IE high-grade component (Yes vs No) x (CR vs NR)", 0, 47, 3, 40)
    fisher_and_chi2("Stage IE EUS (IE1 vs IE2) x (CR vs NR)", 29, 30, 3, 2)

    print("\n=== 4. ZERO-POWER CHECK FOR EUS IE1 vs IE2 (TABLE 2, p. 1289) ===")
    print("  Observed EUS Stage IE: IE1 = 29 CR / 30 NR (n=59); IE2 = 3 CR / 2 NR (n=5); missing EUS = 26/90 (28.9%)")
    fisher_and_chi2("Hypothetical extreme IE2=5/5 (100% NR) vs IE1=30/59 NR", 30, 29, 5, 0)
    fisher_and_chi2("Hypothetical IE2=4/5 (80% NR) vs IE1=30/59 NR", 30, 29, 4, 1)

    print("\n=== 5. CASE-CONTROL SAMPLING BIAS: BAYES-ADJUSTED STAGE IE PREDICTIVE VALUES ===")
    sens = 26 / 43
    spec = 46 / 47
    fpr = 1 / 47
    ci_fpr_ie = stats.binomtest(1, 47).proportion_ci(confidence_level=0.95)
    ci_fpr_all = stats.binomtest(2, 48).proportion_ci(confidence_level=0.95)
    print(f"  Stage IE sensitivity P(t+ | NR) = 26/43 = {sens * 100:.2f}%")
    print(f"  Stage IE specificity P(t- | CR) = 46/47 = {spec * 100:.2f}% | FPR = 1/47 = {fpr * 100:.2f}%")
    print(f"  Exact 95% CI on P(t+ | CR, Stage IE) = [{ci_fpr_ie.low * 100:.2f}%, {ci_fpr_ie.high * 100:.2f}%]")
    print(f"  Exact 95% CI on P(t+ | CR, All 48)   = [{ci_fpr_all.low * 100:.2f}%, {ci_fpr_all.high * 100:.2f}%]")
    print(f"  Biased sample Stage IE (NR=47.78%): t+ prev=30.00%, PPV=26/27=96.30% (3.70% CR), NPV=46/63=73.02%")
    for prev_nr in (0.30, 0.25, 0.20, 0.15):
        p_t = sens * prev_nr + fpr * (1 - prev_nr)
        ppv = (sens * prev_nr) / p_t
        npv = (spec * (1 - prev_nr)) / (1 - p_t)
        p_t_hi = sens * prev_nr + ci_fpr_ie.high * (1 - prev_nr)
        ppv_lo = (sens * prev_nr) / p_t_hi
        print(
            f"  True NR={prev_nr * 100:2.0f}% (CR={(1 - prev_nr) * 100:2.0f}%): "
            f"implied t+ prev={p_t * 100:5.2f}% | PPV={ppv * 100:5.2f}% (CR among t+={(1 - ppv) * 100:5.2f}%) | "
            f"NPV={npv * 100:5.2f}% | PPV at upper 95% CI FPR={ppv_lo * 100:5.2f}% (CR up to {(1 - ppv_lo) * 100:5.2f}%)"
        )

    print("\n=== 6. SENSITIVITY EXCLUDING 22 FROZEN CASES MATCHING REF 25 (PMID 11197361) ===")
    # Ref 25 (Liu et al. Lancet 2001;357:39-40) reported 10 CR (0 t+) and 12 NR (9 t+) = 9/22 (41%).
    # Subtracting 10 CR (0 t+) and 12 NR (9 t+) from Liu 2002 (48 CR [2 t+], 63 NR [42 t+]) leaves 89 FFPE cases:
    ffpe_cr_pos, ffpe_cr_neg = 2, 36
    ffpe_nr_pos, ffpe_nr_neg = 33, 18
    print(f"  Remaining 89 FFPE cases: CR t+ = {ffpe_cr_pos}/38 ({ffpe_cr_pos / 38 * 100:.2f}%), NR t+ = {ffpe_nr_pos}/51 ({ffpe_nr_pos / 51 * 100:.2f}%)")
    fisher_and_chi2("89 FFPE-only sensitivity: t(11;18) (+ vs -) x (NR vs CR)", ffpe_nr_pos, ffpe_cr_pos, ffpe_nr_neg, ffpe_cr_neg)

    print("\n=== 7. TABLE 1 / FIGURE 1 / FIGURE 2B PCR PRODUCT LENGTH ARITHMETIC ===")
    # MALT1 breakpoints: Fig. 1 prints E3=541, E5=814, E8=1123, E9=1150 (Fig. 2B prints E9=1151)
    d_e5_e3 = 814 - 541
    d_e8_e5 = 1123 - 814
    d_e9_e5_fig1 = 1150 - 814
    d_e9_e5_fig2 = 1151 - 814
    print(f"  MALT1 breakpoint spacings: E5-E3={d_e5_e3} bp, E8-E5={d_e8_e5} bp, E9-E5={d_e9_e5_fig1} bp (Fig 1) / {d_e9_e5_fig2} bp (Fig 2B)")
    print(f"  Table 1 frozen products (669, 730, 1006, 1279):")
    print(f"    1279 - 1006 = {1279 - 1006} bp (matches E5-E3 = {d_e5_e3} bp)")
    print(f"    1006 - 669  = {1006 - 669} bp (matches E9-E5 = {d_e9_e5_fig2} bp)")
    print(f"    Expected E7+E8 = 1006 - {d_e8_e5} = {1006 - d_e8_e5} bp, whereas Table 1 prints 730 bp (offset = +{730 - (1006 - d_e8_e5)} bp)")
    e5_len, e6_len, e7_len = 179, 97, 33
    print(f"  Table 1 paraffin p-AS3 (73, 100, (133, 197, 230), 409) with E5={e5_len}, E6={e6_len}, E7={e7_len} (sum={e5_len + e6_len + e7_len} bp):")
    print(f"    409 - E5 = {409 - e5_len} bp (frameshift: {e5_len % 3 != 0})")
    print(f"    409 - E5 - E7 = {409 - e5_len - e7_len} bp (frameshift: {(e5_len + e7_len) % 3 != 0})")
    print(f"    409 - E5 - E6 = {409 - e5_len - e6_len} bp (in-frame: {(e5_len + e6_len) % 3 == 0})")
    print(f"    409 - E7 = {409 - e7_len} bp (in-frame: {e7_len % 3 == 0}; major delta-E7 splice variant described on p. 1291, omitted from Table 1)")


if __name__ == "__main__":
    main()
