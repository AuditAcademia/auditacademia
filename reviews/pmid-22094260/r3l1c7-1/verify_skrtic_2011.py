"""Independent numerical and genomic verification script for Skrtic et al., Cancer Cell 2011 (PMID 22094260).

Usage:
    python verify_skrtic_2011.py [--emtab path/to/het_damp.rawsummary]

Reproduces:
  1. Table S1 (mmc1.pdf p. 2) 28-patient cohort counts vs main text / Fig 1D (20 patients), plus Fisher/MWU checks.
  2. Figure 6F Pearson correlation two-tailed p-values at n = 9 (text/plots, df = 7) and n = 11 (caption, df = 9).
  3. ArrayExpress E-MTAB-814 yeast HIP log2(control/drug) fitness defects and mitochondrial LSU enrichment (when file supplied).
  4. Tetracycline molarity check (Fig 4D), mouse HPLC LLOQ conversion (mmc1.pdf p. 25), mouse-to-human BSA dose scaling,
     and Reed et al. 2016 (PMID 27734609) Phase 1 unbound exposure calculation.
"""
import argparse
import math
import statistics
from collections import defaultdict
from pathlib import Path
from scipy import stats


def check_table_s1():
    print("=" * 72)
    print("1. TABLE S1 (mmc1.pdf p. 2) PATIENT COHORT VERIFICATION")
    print("=" * 72)
    table_s1 = [
        ("Sensitive", "M", 77, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 62, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 31, "M2", "good", "t(8:21) (q22;q22)"),
        ("Sensitive", "F", 31, "M1", "intermediate", "Normal"),
        ("Sensitive", "M", 59, "M4", "intermediate", "Normal"),
        ("Sensitive", "M", 87, "M4", "poor", "-7"),
        ("Sensitive", "M", 34, "M1", "poor", "-7"),
        ("Sensitive", "M", 42, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 68, "M2", "intermediate", "Inconclusive"),
        ("Sensitive", "F", 60, "M1", "intermediate", "Normal"),
        ("Sensitive", "M", 45, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 80, "M4", "not done", "Not done"),
        ("Sensitive", "M", 84, "M4", "poor", "del(5) (q13q33), +5, +8,+21"),
        ("Sensitive", "M", 53, "M1", "intermediate", "Normal"),
        ("Sensitive", "M", 51, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 50, "M4", "poor", "inv (3) (q21q26), -7"),
        ("Sensitive", "M", 40, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 47, "M6", "intermediate", "Normal"),
        ("Sensitive", "M", 41, "M4", "intermediate", "Normal"),
        ("Sensitive", "F", 81, "M5", "intermediate", "Normal"),
        ("Resistant", "M", 55, "M4", "intermediate", "Normal"),
        ("Resistant", "M", 74, "M4", "intermediate", "Normal"),
        ("Resistant", "M", 42, "M4", "intermediate", "Normal"),
        ("Resistant", "M", 42, "M4", "intermediate", "Normal"),
        ("Resistant", "F", 59, "M4", "good", "inv(16) (p13.1q22)"),
        ("Resistant", "M", 67, "M1", "intermediate", "Normal"),
        ("Resistant", "M", 70, "M5", "intermediate", "Normal"),
        ("Resistant", "M", 34, "M4", "poor", "inv (3) -7"),
    ]
    sens = [r for r in table_s1 if r[0] == "Sensitive"]
    res = [r for r in table_s1 if r[0] == "Resistant"]
    print(f"Table S1 total: {len(table_s1)} (Sensitive LD50<5uM: {len(sens)} [{100*len(sens)/len(table_s1):.1f}%], Resistant LD50>5uM: {len(res)} [{100*len(res)/len(table_s1):.1f}%])")
    print("Main text / Fig 1D: 20 total (Sensitive LD50<5uM: 13 [65.0%], Insensitive LD50>10uM: 7 [35.0%])")
    sens_m = sum(1 for r in sens if r[1] == "M")
    sens_f = sum(1 for r in sens if r[1] == "F")
    res_m = sum(1 for r in res if r[1] == "M")
    res_f = sum(1 for r in res if r[1] == "F")
    _, p_sex = stats.fisher_exact([[sens_m, sens_f], [res_m, res_f]])
    _, p_age = stats.mannwhitneyu([r[2] for r in sens], [r[2] for r in res], alternative="two-sided")
    _, p_poor = stats.fisher_exact([[4, 15], [1, 7]])
    print(f"Sex: {sens_m}M/{sens_f}F vs {res_m}M/{res_f}F (Fisher p = {p_sex:.4f})")
    print(f"Age median: {statistics.median([r[2] for r in sens]):.1f} vs {statistics.median([r[2] for r in res]):.1f} (MWU p = {p_age:.4f})")
    print(f"Poor cytogenetics (excl. not done): 4/19 vs 1/8 (Fisher p = {p_poor:.4f})")


def check_fig6f():
    print("\n" + "=" * 72)
    print("2. FIGURE 6F PEARSON CORRELATION P-VALUES (n=9 vs n=11)")
    print("=" * 72)
    for n in [9, 11]:
        df = n - 2
        for dose, r in [("5 uM", -0.71), ("10 uM", -0.69)]:
            t_val = r * math.sqrt(df / (1 - r * r))
            p_two = 2 * stats.t.sf(abs(t_val), df)
            r_lo, r_hi = abs(r) - 0.005, abs(r) + 0.005
            p_max = 2 * stats.t.sf(r_lo * math.sqrt(df / (1 - r_lo**2)), df)
            p_min = 2 * stats.t.sf(r_hi * math.sqrt(df / (1 - r_hi**2)), df)
            print(f"n={n:2d} (df={df}), {dose:5s}, r={r:+.2f}: t={t_val:+.4f}, two-tailed p={p_two:.5f} (range [{p_min:.5f}, {p_max:.5f}])")


def check_emtab814(path: Path):
    print("\n" + "=" * 72)
    print("3. E-MTAB-814 YEAST HIP RECOMPUTATION & ENRICHMENT")
    print("=" * 72)
    if not path.exists():
        print(f"File not found locally ({path}). Download het_damp.rawsummary from BioStudies E-MTAB-814 to rerun.")
        return
    rows = []
    with path.open(encoding="utf-8") as f:
        _ = f.readline()
        _ = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            rows.append((parts[0], parts[0].split("::")[0], [float(x) for x in parts[1:11]]))
    by_orf = defaultdict(list)
    for _, orf, vals in rows:
        by_orf[orf].append(vals)
    col_medians = [statistics.median([r[2][i] for r in rows]) for i in range(10)]
    scores = {}
    for orf, vlist in by_orf.items():
        m_raw = [sum(v[i] for v in vlist) / len(vlist) for i in range(10)]
        m = [m_raw[i] / col_medians[i] * 1000.0 for i in range(10)]
        c1, c2 = 0.5 * (m[0] + m[1]), m[9]
        scores[orf] = {
            "TIG51.5": math.log2(max(c2, 1.0) / max(m[6], 1.0)),
            "TIG64.4": math.log2(max(c2, 1.0) / max(m[7], 1.0)),
            "TIG80.5": math.log2(max(c2, 1.0) / max(m[8], 1.0)),
            "CAP0.79": math.log2(max(c1, 1.0) / max(m[2], 1.0)),
            "CAP0.99": math.log2(max(c1, 1.0) / max(m[3], 1.0)),
            "LIN47.1": math.log2(max(c1, 1.0) / max(m[5], 1.0)),
            "DOX12.5": math.log2(max(c1, 1.0) / max(m[4], 1.0)),
        }
    mito_lsu = [
        "YDR116C", "YMR024W", "YLR439W", "YHR147C", "YDR237W", "YJL063C", "YGR220C",
        "YNL284C", "YDL202W", "YKR006C", "YLR312W-A", "YBL038W", "YNL252C", "YNL185C",
        "YKR085C", "YNL177C", "YOR150W", "YMR193W", "YGR076C", "YBR282W", "YDR462W",
        "YKL138C", "YCR003W", "YMR286W", "YDR322W", "YBR122C", "YBR268W", "YKL170W",
        "YML025C", "YPL173W", "YMR225C", "YJL096W", "YNR022C", "YPR100W", "YDR405W",
        "YKL167C", "YNL005C", "YEL050C", "YCR046C", "YCR071C", "YPL183W-A", "YGR084C",
    ]
    present = [o for o in mito_lsu if o in scores]
    bg = [o for o in scores if o not in set(present)]
    print(f"Total barcode rows: {len(rows)}; Unique ORFs: {len(scores)}; Mito LSU ORFs present: {len(present)}/{len(mito_lsu)}")
    for cond in ["TIG51.5", "TIG64.4", "TIG80.5", "CAP0.79", "CAP0.99", "LIN47.1", "DOX12.5"]:
        x_lsu = [scores[o][cond] for o in present]
        x_bg = [scores[o][cond] for o in bg]
        _, p_mwu = stats.mannwhitneyu(x_lsu, x_bg, alternative="greater")
        ordered = sorted(scores.keys(), key=lambda o: scores[o][cond], reverse=True)
        in_top100 = sum(1 for o in present if o in set(ordered[:100]))
        _, p_f = stats.fisher_exact([[in_top100, len(present) - in_top100], [100 - in_top100, len(bg) - (100 - in_top100)]], alternative="greater")
        print(f"{cond:<8}: LSU med={statistics.median(x_lsu):+.3f} vs bg={statistics.median(x_bg):+.3f} | MWU p={p_mwu:.3e} | top100={in_top100:2d}/{len(present)} (Fisher p={p_f:.3e})")


def check_pk_and_dosing():
    print("\n" + "=" * 72)
    print("4. MOLARITY, HPLC LLOQ, AND BSA HUMAN-EQUIVALENT DOSE CHECKS")
    print("=" * 72)
    mw_tet = 444.435
    mw_tig = 585.65
    print(f"Tetracycline 0.1 ug/mL (MW {mw_tet}) = {0.1/mw_tet*1000:.4f} uM (paper prints 0.22 uM)")
    print(f"Tigecycline 3-8 uM (MW {mw_tig}) = {3*mw_tig/1000:.2f}-{8*mw_tig/1000:.2f} ug/mL; 5 uM = {5*mw_tig/1000:.2f} ug/mL")
    print(f"Mouse HPLC LLOQ 6.25 ug/mL (mmc1.pdf p. 25) = {6.25/mw_tig*1000:.2f} uM")
    for dose, freq, mult in [(50, "daily", 1), (50, "b.i.d.", 2), (100, "daily", 1), (100, "b.i.d.", 2)]:
        daily = dose * mult
        hed_kg = daily / 12.3
        print(f"Mouse {dose:3d} mg/kg {freq:6s} ({daily:3d} mg/kg/day) -> HED {hed_kg:.2f} mg/kg/day = {hed_kg*70:.0f} mg/day (70 kg)")
    print("Reed et al. 2016 (NCT01332786) MTD 300 mg/day IV: Cmax ~12 uM, trough ~1 uM; >87% protein binding -> unbound Cmax <= 1.56 uM, trough <= 0.13 uM.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--emtab", type=Path, default=Path("het_damp.rawsummary"))
    args = ap.parse_args()
    check_table_s1()
    check_fig6f()
    check_emtab814(args.emtab)
    check_pk_and_dosing()
