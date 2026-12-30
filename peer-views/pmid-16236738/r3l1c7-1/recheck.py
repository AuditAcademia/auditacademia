"""Independent recomputation for AI Peer View of reviews/pmid-16236738/r3l1c7-1.
Written from scratch by the peer model; does not import or copy audit.py.
Inputs are numbers transcribed from the cited sources (locators in comments).
Run: py -3.10 recheck.py   (scipy 1.15.3)"""
import json, re
from math import log, exp, sqrt
from fractions import Fraction
from scipy.stats import fisher_exact, norm

R = {}

# ---- Headline: OS order at 4 years (article p.1679 text; Fig 2B labels) ----
# Text: "three years was 94.3 percent in the trastuzumab group and 91.7 percent in the
# control group ... at four years, the respective rates were 86.6 percent and 91.4 percent"
# Independent consistency test: under proportional hazards, HR ~= log S_T / log S_C.
def hr_from_surv(st, sc):
    return log(st) / log(sc)
R['OS_implied_HR'] = {
    '3y_T94.3_C91.7': hr_from_surv(.943, .917),
    '4y_text_order_T86.6_C91.4': hr_from_surv(.866, .914),
    '4y_figure_order_T91.4_C86.6': hr_from_surv(.914, .866),
    'reported_HR': 0.67,
    'note': 'Only the figure order is compatible with HR 0.67 and the positive 4.8-point difference.'
}
# DFS order (control stated first in that paragraph) as a control check
R['DFS_implied_HR'] = {'3y': hr_from_surv(.871, .754), '4y': hr_from_surv(.853, .671), 'reported': 0.48}
# rounding of printed differences
R['differences'] = {
    'OS3_printed_2.5_vs_display': round(94.3 - 91.7, 2),
    'OS4_printed_4.8_vs_display': round(91.4 - 86.6, 2),
    'DFS3_printed_11.8_vs_display': round(87.1 - 75.4, 2),
    'DFS4_printed_18.2_vs_display': round(85.3 - 67.1, 2),
    'DR3_printed_8.8_vs_display': round(90.4 - 81.5, 2),
    'DR4_printed_15.9_vs_display': round(89.7 - 73.7, 2),
    'CI_midpoints': {'OS3': (0.1 + 5.0) / 2, 'OS4': (0.6 + 9.0) / 2, 'DFS3': (8.1 + 15.4) / 2,
                     'DFS4': (12.7 + 23.7) / 2, 'DR3': (5.5 + 12.1) / 2, 'DR4': (11.1 + 20.8) / 2},
}

# ---- Table 2 (p.1680): columns B31-C, B31-T, N-C, N-T ----
t2 = {'alive_eventfree': [701, 781, 717, 758], 'any': [171, 83, 90, 50],
      'local': [35, 15, 22, 12], 'distant': [111, 60, 63, 30], 'contra': [6, 2, 0, 1],
      'other2nd': [15, 2, 3, 3], 'death_ned': [4, 4, 2, 4], 'n': [872, 864, 807, 808]}
rows = ['local', 'distant', 'contra', 'other2nd', 'death_ned']
colsum = [sum(t2[r][j] for r in rows) for j in range(4)]
R['table2'] = {'component_sums': colsum, 'printed_any': t2['any'],
               'any_plus_eventfree': [t2['any'][j] + t2['alive_eventfree'][j] for j in range(4)],
               'n': t2['n'], 'treated_total': colsum[1] + colsum[3], 'control_total': colsum[0] + colsum[2]}

# ---- Figure 1 flow (p.1676) ----
fig1 = {  # assigned, declined, declined_fu, accepted_fu
    'B31_C': (1024, 18, 8, 864), 'B31_T': (1019, 4, 1, 863),
    'N_A': (819, 13, 4, 803), 'N_C': (814, 5, 0, 808)}
fl = {k: dict(followed=v[2] + v[3], pending=v[0] - v[2] - v[3]) for k, v in fig1.items()}
T = ['B31_T', 'N_C']; C = ['B31_C', 'N_A']
R['flow'] = dict(per_group=fl,
    assigned_T=sum(fig1[k][0] for k in T), assigned_C=sum(fig1[k][0] for k in C),
    followed_T=sum(fl[k]['followed'] for k in T), followed_C=sum(fl[k]['followed'] for k in C),
    pending_T=sum(fl[k]['pending'] for k in T), pending_C=sum(fl[k]['pending'] for k in C),
    declined_T=sum(fig1[k][1] for k in T), declined_C=sum(fig1[k][1] for k in C))
# tipping: smallest i with (133+i)/1833 >= 261/1843 (exact rational, strict >)
i = 0
while Fraction(133 + i, 1833) <= Fraction(261, 1843):
    i += 1
R['flow']['tipping_extra_treated_events'] = i

# ---- Fisher exact tests (two-sided, scipy) ----
def fx(a, n, b, m):
    return fisher_exact([[a, n - a], [b, m - b]])[1]
R['fisher'] = {'first_events_133_1672_vs_261_1679': fx(133, 1672, 261, 1679),
               'brain_first_33_1672_vs_15_1679': fx(33, 1672, 15, 1679),
               'B31_any_brain_28_864_vs_35_872': fx(28, 864, 35, 872),
               'declined_9_1833_vs_31_1843': fx(9, 1833, 31, 1843)}

# ---- Holm (step-down, my own loop) on Table 3 secondary P values ----
p = {'TTR': 1e-4, 'TTDR': 1e-4, 'OS': .015, 'BCdeath': .02, 'contra': .48, 'other2nd': .002}
items = sorted(p.items(), key=lambda kv: kv[1]); k = len(items); run = 0; holm = {}
for j, (name, pv) in enumerate(items):
    run = max(run, min(1, (k - j) * pv)); holm[name] = run
R['holm'] = holm

# ---- Schoenfeld power, 710 events, 1:1, two-sided .05 ----
R['power'] = {str(h): norm.cdf(sqrt(710) * abs(log(h)) / 2 - norm.ppf(.975)) for h in (.75, .784)}

# ---- Olson 2013 CNS-first pooled RR: MH (Greenland-Robins variance), my own code ----
def mh_rr(strata):
    num = den = vnum = 0.0
    for a, n1, c, n0 in strata:  # treated events, treated N, control events, control N
        N = n1 + n0
        num += a * n0 / N; den += c * n1 / N
        vnum += ((a + c) * n1 * n0 - a * c * N) / N ** 2
    lr = log(num / den); se = sqrt(vnum / (num * den))
    return dict(rr=round(exp(lr), 4), lo=round(exp(lr - 1.959964 * se), 4),
                hi=round(exp(lr + 1.959964 * se), 4), p=2 * norm.sf(abs(lr) / se))
def iv_rr(strata):
    W = S = 0.0
    for a, n1, c, n0 in strata:
        lr = log(a / n1) - log(c / n0); v = 1 / a - 1 / n1 + 1 / c - 1 / n0
        W += 1 / v; S += lr / v
    m = S / W; se = 1 / sqrt(W)
    return dict(rr=round(exp(m), 4), lo=round(exp(m - 1.959964 * se), 4),
                hi=round(exp(m + 1.959964 * se), 4), p=2 * norm.sf(abs(m) / se))
B31 = (32, 1055, 17, 1046); HERA = (37, 1703, 32, 1698); PACS = (11, 260, 8, 268)
sets = {'as_printed_N9831_45_1903_vs_21_1087': [B31, (45, 1903, 21, 1087), HERA, PACS],
        'N9831_seq_B_vs_A_15_1097_vs_21_1087': [B31, (15, 1097, 21, 1087), HERA, PACS],
        'N9831_conc_C_vs_A_joint_29_973_vs_19_971': [B31, (29, 973, 19, 971), HERA, PACS],
        'drop_B31': [(45, 1903, 21, 1087), HERA, PACS]}
R['olson_pooled'] = {k: dict(mh=mh_rr(v), iv=iv_rr(v)) for k, v in sets.items()}

# Olson's second analysis: CNS-first among "recurrence" denominators, DerSimonian-Laird.
# Olson Table 1 column b ("Total number of patients with a recurrence event"):
# B-31 137 / 243 (= joint 2011 Table 2 local/regional/distant recurrences),
# N9831 225 (A), 174 (B), 139 (C) (= Perez 2011 JCO Table 3 "Any event", all DFS events).
def dl_rr(strata):
    y = [log(a / n1) - log(c / n0) for a, n1, c, n0 in strata]
    v = [1 / a - 1 / n1 + 1 / c - 1 / n0 for a, n1, c, n0 in strata]
    w = [1 / x for x in v]; sw = sum(w)
    mfix = sum(wi * yi for wi, yi in zip(w, y)) / sw
    Q = sum(wi * (yi - mfix) ** 2 for wi, yi in zip(w, y))
    tau2 = max(0.0, (Q - (len(y) - 1)) / (sw - sum(wi * wi for wi in w) / sw))
    ws = [1 / (x + tau2) for x in v]; m = sum(wi * yi for wi, yi in zip(ws, y)) / sum(ws)
    se = 1 / sqrt(sum(ws))
    return dict(Q=round(Q, 3), tau2=round(tau2, 4), rr=round(exp(m), 4), lo=round(exp(m - 1.959964 * se), 4),
                hi=round(exp(m + 1.959964 * se), 4), p=2 * norm.sf(abs(m) / se))
among = [(32, 137, 17, 243), (45, 174 + 139, 21, 225), (37, 369, 32, 458), (11, 44, 8, 52)]
R['olson_among_events_DL'] = dl_rr(among)
R['olson_Q_fixed_IV_printed_rows'] = dl_rr(sets['as_printed_N9831_45_1903_vs_21_1087'])['Q']
R['olson_totals'] = dict(treated_events=32 + 45 + 37 + 11, treated_n=1055 + 1903 + 1703 + 260,
                         control_events=17 + 21 + 32 + 8, control_n=1046 + 1087 + 1698 + 268)

# ---- EBCTCG 2021 supplement p.19: (O-E, V) per row; order B31, N9831, FinHer, N9831*, HERA, PACS, BCIRG, NOAH
brain = [(3.3, 11.8), (-3.7, 2.8), (-1.1, 1.3), (-.3, 19.9), (-5.4, 24.7), (.7, 4.4), (-1.3, 10.5), (.3, 3.3)]
other = [(-67.8, 95.9), (-10.1, 15.4), (-3.9, 10.3), (-49.2, 99.6), (-96.2, 212.4), (-9.7, 29.2), (-42.3, 82.8), (-8.2, 15.2)]
def peto(rowsel):
    oe = sum(r[0] for r in rowsel); v = sum(r[1] for r in rowsel)
    return dict(OminusE=round(oe, 2), V=round(v, 2), rr=round(exp(oe / v), 4),
                lo95=round(exp(oe / v - 1.959964 / sqrt(v)), 4), hi95=round(exp(oe / v + 1.959964 / sqrt(v)), 4))
keep = [2, 4, 5, 6, 7]  # FinHer, HERA, PACS, BCIRG, NOAH
R['ebctcg'] = {'brain_all8_rowsum': peto(brain), 'other_all8_rowsum': peto(other),
               'brain_printed_total': peto([(-7.5, 78.7)]), 'other_printed_total': peto([(-287.4, 560.7)]),
               'brain_5_nonUS': peto([brain[i] for i in keep]), 'other_5_nonUS': peto([other[i] for i in keep]),
               'distinct_women': 8299 + 8328 - 1697 - 1066}

# ---- Table 1 (p.1678): independent parse of all count rows ----
txt = open('article.txt', encoding='utf8').read()
page6 = txt.split('=== PAGE 6 ===')[1].split('=== PAGE 7 ===')[0]
tbl = page6.split('Ineligible')[1].replace('\r\n', '\n')
# The row label for "0 positive nodes" is a bare "0" line right after the node-Unknown
# total "4 (0.1)"; drop that one label so it is not read as a cell value.
assert tbl.count('4 (0.1)\n0\n') == 1
tbl = tbl.replace('4 (0.1)\n0\n', '4 (0.1)\n', 1)
toks = re.findall(r'(\d+)\s*\((\d+(?:\.\d+)?)\)|^\s*(0)\s*$', tbl, flags=re.M)
vals = [(int(a or c), float(b) if b else 0.0) for a, b, c in toks]
den = [872, 807, 864, 808, 3351]
bad = []; nrows = len(vals) // 5
for r in range(nrows):
    row = vals[5 * r:5 * r + 5]
    if sum(x for x, _ in row[:4]) != row[4][0]: bad.append(('sum', r, row))
    for j, (x, pc) in enumerate(row):
        if x and abs(100 * x / den[j] - pc) > 0.05 + 1e-9: bad.append(('pct', r, j, row))
R['table1'] = dict(rows_parsed=nrows, leftover_tokens=len(vals) % 5, problems=bad)

s = json.dumps(R, indent=1, default=float)
open('recheck-results.txt', 'w', encoding='utf8', newline='\n').write(s + '\n')
print(s)
