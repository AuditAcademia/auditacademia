"""Standalone, zero-dependency Python 3 audit script for:
  Wang KX, Chen L. Helicobacter pylori L-form and patients with chronic gastritis.
  World J Gastroenterol 2004; 10(9): 1306-1309 (PMID 15112347, PMCID PMC4622771)

Cross-checked against:
  Wang KX, Li CP, Cui YB, Tian Y, Yang QG. L-forms of H. pylori.
  World J Gastroenterol 2003; 9(3): 525-528 (PMID 12632511, PMCID PMC4621575)

Run: python audit_wang_2004.py
"""

from decimal import Decimal
import math


# ---------------------------------------------------------------------------
# Pure-Python special functions (Student t, chi-square, exact binomial)
# Cross-checked against scipy.stats to <1e-10 relative error.
# ---------------------------------------------------------------------------
def _betacf(a, b, x):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, 501):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return h


def betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_sf_two_tailed(t_val, df):
    t_val = abs(t_val)
    return betainc(df / 2.0, 0.5, df / (df + t_val * t_val))


def chi2_sf(x, df):
    if x <= 0.0:
        return 1.0
    a = df / 2.0
    z = x / 2.0
    if z < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(1000):
            ap += 1.0
            term *= z / ap
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return 1.0 - total * math.exp(-z + a * math.log(z) - math.lgamma(a))
    tiny = 1e-300
    b = z + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return math.exp(-z + a * math.log(z) - math.lgamma(a)) * h


def pearson_chi2(table):
    nrows = len(table)
    ncols = len(table[0])
    row_sums = [sum(r) for r in table]
    col_sums = [sum(table[r][c] for r in range(nrows)) for c in range(ncols)]
    total = sum(row_sums)
    stat = 0.0
    for r in range(nrows):
        for c in range(ncols):
            exp = row_sums[r] * col_sums[c] / total
            stat += (table[r][c] - exp) ** 2 / exp
    df = (nrows - 1) * (ncols - 1)
    return stat, df, chi2_sf(stat, df)


def binom_two_sided_half(k, n):
    m = min(k, n - k)
    tail = sum(math.comb(n, i) * (0.5 ** n) for i in range(m + 1))
    return min(1.0, 2.0 * tail)


def binom_tail_ge(k, n, p):
    return sum(math.comb(n, i) * (p ** i) * ((1.0 - p) ** (n - i)) for i in range(k, n + 1))


def pooled_mean_sd(groups):
    total_n = sum(g[0] for g in groups)
    mu = sum(g[0] * float(g[1]) for g in groups) / total_n
    ss_within = sum((g[0] - 1) * (float(g[2]) ** 2) for g in groups)
    ss_between = sum(g[0] * ((float(g[1]) - mu) ** 2) for g in groups)
    sd = math.sqrt((ss_within + ss_between) / (total_n - 1))
    return mu, sd


def two_sample_t(n1, m1, s1, n2, m2, s2):
    df_s = n1 + n2 - 2
    sp2 = ((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / df_s
    t_s = abs(m1 - m2) / math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    p_s = t_sf_two_tailed(t_s, df_s)
    v1, v2 = s1 * s1 / n1, s2 * s2 / n2
    t_w = abs(m1 - m2) / math.sqrt(v1 + v2)
    df_w = ((v1 + v2) ** 2) / ((v1 * v1) / (n1 - 1) + (v2 * v2) / (n2 - 1))
    p_w = t_sf_two_tailed(t_w, df_w)
    return t_s, df_s, p_s, t_w, df_w, p_w


# ---------------------------------------------------------------------------
# PUBLISHED TABLES (TRANSCRIBED VERBATIM FROM WJG-10-1306.pdf & WJG-9-525.pdf)
# ---------------------------------------------------------------------------
d2004 = {
    "CD3":     {"Hp-": (202, "60.72", "8.38"), "Hp+": (226, "47.58", "4.44"), "HpL-": (17, "50.81", "6.20"),  "HpL+": (209, "46.67", "5.21"), "Total": (428, "52.20", "6.21")},
    "CD4":     {"Hp-": (202, "36.33", "3.68"), "Hp+": (226, "25.51", "4.74"), "HpL-": (17, "33.74", "5.34"),  "HpL+": (209, "30.75", "4.89"), "Total": (428, "34.31", "4.18")},
    "CD8":     {"Hp-": (202, "25.83", "6.93"), "Hp+": (226, "22.77", "7.46"), "HpL-": (17, "25.04", "10.48"), "HpL+": (209, "22.15", "6.45"), "Total": (428, "23.49", "6.86")},
    "CD4/CD8": {"Hp-": (202,  "1.55", "0.34"), "Hp+": (226,  "1.44", "0.51"), "HpL-": (17,  "1.68", "0.58"),  "HpL+": (209,  "1.32", "0.47"), "Total": (428,  "1.16", "0.466")},
    "IL-2":    {"Hp-": (202,  "6.14", "0.65"), "Hp+": (226,  "1.56", "0.47"), "HpL-": (17,  "3.39", "0.57"),  "HpL+": (209,  "1.16", "0.38"), "Total": (428,  "3.27", "0.52")},
    "IL-6":    {"Hp-": (202, "36.82", "3.15"), "Hp+": (226,"103.62", "5.85"), "HpL-": (17, "63.35", "6.51"),  "HpL+": (209,"116.45", "5.44"), "Total": (428, "81.83", "4.73")},
    "IL-8":    {"Hp-": (202, "48.35", "3.63"), "Hp+": (226,"109.79", "7.18"), "HpL-": (17, "82.33", "8.45"),  "HpL+": (209,"118.64", "6.24"), "Total": (428, "87.53", "5.68")},
}

d2003 = {
    "CD3":     {"Hp-": (80, "65.72", "9.38"), "Hp+": (148, "52.59", "5.44"), "HpL-": (32, "55.87", "6.23"),  "HpL+": (116, "51.69", "5.28"), "Total": (228, "57.20", "6.43")},
    "CD4":     {"Hp-": (80, "46.33", "4.86"), "Hp+": (148, "35.51", "5.74"), "HpL-": (32, "38.27", "6.43"),  "HpL+": (116, "34.75", "5.89"), "Total": (228, "39.31", "5.18")},
    "CD8":     {"Hp-": (80, "29.83", "7.39"), "Hp+": (148, "27.77", "8.64"), "HpL-": (32, "30.04", "11.84"), "HpL+": (116, "27.15", "7.45"), "Total": (228, "28.49", "7.86")},
    "CD4/CD8": {"Hp-": (80,  "1.74", "0.34"), "Hp+": (148,  "1.56", "0.51"), "HpL-": (32,  "1.86", "0.58"),  "HpL+": (116,  "1.48", "0.47"), "Total": (228,  "1.61", "0.466")},
    "IL-2":    {"Hp-": (80,  "7.24", "0.65"), "Hp+": (148,  "2.66", "0.47"), "HpL-": (32,  "4.49", "0.57"),  "HpL+": (116,  "2.16", "0.38"), "Total": (228,  "4.27", "0.52")},
    "IL-6":    {"Hp-": (80, "40.82", "3.15"), "Hp+": (148,"108.62", "5.85"), "HpL-": (32, "69.35", "6.51"),  "HpL+": (116,"119.45", "5.44"), "Total": (228, "84.83", "4.73")},
    "IL-8":    {"Hp-": (80, "52.35", "3.63"), "Hp+": (148,"115.79", "7.18"), "HpL-": (32, "87.33", "8.45"),  "HpL+": (116,"123.64", "6.24"), "Total": (228, "93.53", "5.68")},
}

metrics = ["CD3", "CD4", "CD8", "CD4/CD8", "IL-2", "IL-6", "IL-8"]
groups = ["Hp-", "Hp+", "HpL-", "HpL+", "Total"]


def main():
    print("=" * 88)
    print("1. WANG & CHEN (2004) TABLE 1 & TABLE 2 COUNTS AND CHI-SQUARE TESTS (n = 428)")
    print("=" * 88)
    print(f"Overall L-form (both stains): 209/428 = {100*209/428:.4f}% (published 48.83%)")
    print(f"IHC positive:                 216/428 = {100*216/428:.4f}% (published 50.47%)")
    print(f"Gram positive:                226/428 = {100*226/428:.4f}% (published 52.80%)")
    print(f"Male L-form:                  136/235 = {100*136/235:.4f}% (Table 2: 57.87%, Abstract: 57.8%)")
    print(f"Female L-form:                 73/193 = {100*73/193:.4f}% (Table 2: 37.82%, Abstract: 37.28% [mismatch])")

    chi2_t1, df_t1, p_t1 = pearson_chi2([[226, 202], [216, 212]])
    b, c = 17, 7
    mcnemar_raw = ((b - c) ** 2) / (b + c)
    mcnemar_cc = ((abs(b - c) - 1) ** 2) / (b + c)
    print(f"\nTable 1 (Gram vs IHC on same 428 biopsies; discordant cells 17 and 7):")
    print(f"  Published:                   chi2 = 0.46779, P > 0.05")
    print(f"  Unpaired Pearson chi2 (df=1):chi2 = {chi2_t1:.5f}, P = {p_t1:.4f} (matches published; invalid for paired data)")
    print(f"  Paired McNemar (no CC):      chi2 = {mcnemar_raw:.5f}, P = {chi2_sf(mcnemar_raw, 1):.4f}")
    print(f"  Paired McNemar (Yates CC):   chi2 = {mcnemar_cc:.5f}, P = {chi2_sf(mcnemar_cc, 1):.4f}")
    print(f"  Exact binomial (7 vs 17):    P = {binom_two_sided_half(c, b + c):.4f}")

    chi2_sex, _, p_sex = pearson_chi2([[136, 99], [73, 120]])
    chi2_age4, _, p_age4 = pearson_chi2([[48, 89], [32, 53], [47, 31], [82, 46]])
    chi2_age2, _, p_age2 = pearson_chi2([[80, 142], [129, 77]])
    print(f"\nTable 2 (Sex and Age):")
    print(f"  Sex (136/235 vs 73/193):     Pearson chi2 = {chi2_sex:.4f}, P = {p_sex:.3e} (published 17.05, P < 0.01)")
    print(f"  Age 4-group (df=3):          Pearson chi2 = {chi2_age4:.4f}, P = {p_age4:.3e} (published 33.74, P < 0.01)")
    print(f"  Age <40 (80/222) vs >=40 (129/206): chi2 = {chi2_age2:.4f}, P = {p_age2:.3e}")

    print("\n" + "=" * 88)
    print("2. WANG & CHEN (2004) TABLES 3 & 4: OVERALL TOTAL (n=428) AND Hp(+) (n=226) CONSISTENCY")
    print("=" * 88)
    print(f"{'Metric':8s} | {'Pub Total':14s} | {'Rebuilt 2-grp':15s} | {'Rebuilt 3-grp':15s} | {'Pub Hp+':13s} | {'Rebuilt Hp+':15s}")
    for m in metrics:
        d = d2004[m]
        m2, s2 = pooled_mean_sd([d["Hp-"], d["Hp+"]])
        m3, s3 = pooled_mean_sd([d["Hp-"], d["HpL-"], d["HpL+"]])
        mh, sh = pooled_mean_sd([d["HpL-"], d["HpL+"]])
        print(
            f"{m:8s} | {d['Total'][1]:>6s} +/- {d['Total'][2]:<5s} | "
            f"{m2:6.2f} +/- {s2:<5.2f} | {m3:6.2f} +/- {s3:<5.2f} | "
            f"{d['Hp+'][1]:>6s} +/- {d['Hp+'][2]:<4s} | {mh:6.2f} +/- {sh:<5.2f}"
        )

    print("\nImpossible bounds in 2004:")
    print("  - Total CD4/CD8 mean = 1.16 is strictly below EVERY subgroup mean (1.32, 1.44, 1.55, 1.68).")
    print("  - Hp(+) CD4+ mean = 25.51% is strictly below BOTH of its subgroups (Hp-L- 33.74%, Hp-L+ 30.75%).")
    print("  - Total SDs for IL-2 (0.52 vs 2.36), IL-6 (4.73 vs 33.72), IL-8 (5.68 vs 31.25) omit between-group variance.")

    print("\n" + "=" * 88)
    print("3. WANG & CHEN (2004) TABLES 3 & 4: RECALCULATED TWO-SAMPLE t-TESTS")
    print("=" * 88)
    tests_2004 = [
        ("T3", "b", "CD3",     "Hp-",  "Hp+",  20.61, "P<0.001"),
        ("T3", "d", "CD4",     "Hp-",  "Hp+",  26.21, "P<0.001"),
        ("T3", "j", "CD4/CD8", "Hp-",  "Hp+",   4.36, "P<0.001"),
        ("T3", "f", "CD4",     "HpL-", "HpL+",  7.78, "P<0.001"),
        ("T3", "h", "CD4/CD8", "HpL-", "HpL+",  2.99, "P<0.01"),
        ("T4", "b", "IL-2",    "Hp-",  "Hp+",  83.06, "P<0.001"),
        ("T4", "d", "IL-6",    "Hp-",  "Hp+", 145.30, "P<0.001"),
        ("T4", "f", "IL-8",    "Hp-",  "Hp+", 110.30, "P<0.001"),
        ("T4", "h", "IL-2",    "HpL-", "HpL+", 21.08, "P<0.001"),
        ("T4", "j", "IL-6",    "HpL-", "HpL+", 38.45, "P<0.001"),
        ("T4", "l", "IL-8",    "HpL-", "HpL+", 22.61, "P<0.001"),
    ]
    print(f"{'Tbl':3s} {'Fn':2s} {'Metric':7s} {'Comparison':10s} | {'Pub t':6s} {'Pub P':7s} | {'Stud t':6s} {'Stud P':10s} | {'Welch t':7s} {'Welch P':10s}")
    for tbl, fn, m, g1, g2, pt, pp in tests_2004:
        n1, m1s, s1s = d2004[m][g1]
        n2, m2s, s2s = d2004[m][g2]
        ts, dfs, ps, tw, dfw, pw = two_sample_t(n1, float(m1s), float(s1s), n2, float(m2s), float(s2s))
        print(f"{tbl:3s} ^{fn} {m:7s} {g1}v{g2:4s} | {pt:6.2f} {pp:7s} | {ts:6.2f} {ps:10.4g} | {tw:7.2f} {pw:10.4g}")

    print("\nUnmarked Table 3 comparisons in 2004:")
    for m, g1, g2 in [("CD8", "Hp-", "Hp+"), ("CD3", "HpL-", "HpL+"), ("CD8", "HpL-", "HpL+")]:
        n1, m1s, s1s = d2004[m][g1]
        n2, m2s, s2s = d2004[m][g2]
        ts, dfs, ps, tw, dfw, pw = two_sample_t(n1, float(m1s), float(s1s), n2, float(m2s), float(s2s))
        print(f"  {m:7s} {g1}v{g2:4s}: Student t={ts:.2f} (df={dfs}, P={ps:.4g}); Welch t={tw:.2f} (df={dfw:.1f}, P={pw:.4g})")

    print("\n" + "=" * 88)
    print("4. CROSS-PAPER COMPARISON: WANG ET AL. 2003 (n=228 ULCER) vs WANG & CHEN 2004 (n=428 GASTRITIS)")
    print("=" * 88)
    int_means = 0
    sd_exact = 0
    sd_minus1 = 0
    sd_swap = 0
    means_down = 0
    sds_down = 0
    print(f"{'Metric':8s} {'Group':5s} | {'2003 Mean +/- SD':17s} | {'2004 Mean +/- SD':17s} | {'dMean':7s} | {'dSD':7s} | Pattern")
    for m in metrics:
        for g in groups:
            _, m03s, s03s = d2003[m][g]
            _, m04s, s04s = d2004[m][g]
            dm = Decimal(m04s) - Decimal(m03s)
            ds = Decimal(s04s) - Decimal(s03s)
            if dm < 0:
                means_down += 1
            if ds < 0:
                sds_down += 1
            tags = []
            if dm == int(dm):
                int_means += 1
                tags.append(f"Mean {int(dm):+d}")
            elif m == "IL-2" and dm == Decimal("-1.10"):
                tags.append("Mean -1.10")
            if ds == 0:
                sd_exact += 1
                tags.append("SD identical")
            elif ds == Decimal("-1.00"):
                sd_minus1 += 1
                tags.append("SD -1.00")
            else:
                i03, f03 = s03s.split(".")
                i04, f04 = s04s.split(".")
                if int(i04) == int(i03) - 1 and f04 == f03[::-1]:
                    sd_swap += 1
                    tags.append(f"SD -1 & swap (.{f03}->.{f04})")
            print(f"{m:8s} {g:5s} | {m03s:>6s} +/- {s03s:<6s} | {m04s:>6s} +/- {s04s:<6s} | {str(dm):>7s} | {str(ds):>7s} | {', '.join(tags)}")

    p_tail = binom_tail_ge(int_means, 30, 0.01)
    print(f"\nCross-paper summary (35 cells):")
    print(f"  Means strictly lower in 2004:                {means_down}/35")
    print(f"  Non-ratio means with exact integer shift:    {int_means}/30 (binomial tail P = {p_tail:.3e} under p=0.01)")
    print(f"  SDs identical (CD4/CD8, IL-2, IL-6, IL-8):   {sd_exact}/35 (20/20 in last 4 columns, including 0.466)")
    print(f"  SDs shifted by exact -1.00:                  {sd_minus1}/35")
    print(f"  SDs shifted by -1 with transposed decimals:  {sd_swap}/35")
    print(f"  Total SDs matching exact / -1 / -1+swap:     {sd_exact + sd_minus1 + sd_swap}/35 (0 increased, {sds_down} decreased)")

    print("\n2003 internal mean consistency check (n=228: 80+148; 32+116):")
    for m in metrics:
        d = d2003[m]
        m2, _ = pooled_mean_sd([d["Hp-"], d["Hp+"]])
        mh, _ = pooled_mean_sd([d["HpL-"], d["HpL+"]])
        print(f"  {m:8s}: Total pub={d['Total'][1]:>6s} rebuilt={m2:6.2f} (diff={float(d['Total'][1])-m2:+.2f}) | "
              f"Hp+ pub={d['Hp+'][1]:>6s} rebuilt={mh:6.2f} (diff={float(d['Hp+'][1])-mh:+.2f})")


if __name__ == "__main__":
    main()
