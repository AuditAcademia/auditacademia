"""Independent check of the replication colony counts and power plan cited in trace.md (checks 9.18, 10.8).
Written without reading the report's colony.py. Inputs: OSF counts.xlsx (Sheet3), power.xlsx (Protocol 3), meta.csv.
Usage: python colony_check.py counts.xlsx power.xlsx meta.csv
"""
import sys, math, csv, itertools
from statistics import mean, stdev, pstdev
import openpyxl
from scipy import stats

ws = openpyxl.load_workbook(sys.argv[1], read_only=True, data_only=True)['Sheet3']
R = list(ws.iter_rows(min_row=1, max_row=12, values_only=True))
mut = [R[i][2] for i in (5, 6, 7)]; wt = [R[i][3] for i in (5, 6, 7)]
print('R243H (column C rows 6-8):', mut, 'WT (column D rows 6-8):', wt)
print('means %.2f %.2f; sample SD %.2f %.2f; population SD %.4f %.4f; workbook row 10: %s %s' % (
    mean(mut), mean(wt), stdev(mut), stdev(wt), pstdev(mut), pstdev(wt), R[9][2], R[9][3]))
t = stats.ttest_ind(mut, wt, equal_var=True)
d = mean(mut) - mean(wt); sp = math.sqrt((stdev(mut) ** 2 + stdev(wt) ** 2) / 2); se = sp * math.sqrt(2 / 3)
tc = stats.t.ppf(0.975, 4)
print('equal-variance t: diff %.2f, 95%% CI %.2f to %.2f, t = %.4f, df = 4, p = %.6f' % (d, d - tc * se, d + tc * se, t.statistic, t.pvalue))
print('Welch p = %.4f' % stats.ttest_ind(mut, wt, equal_var=False).pvalue)
print('standardised difference d/sp = %.5f' % (d / sp))
meta = list(csv.DictReader(open(sys.argv[3])))
print('meta.csv RP:CB effect size %s; Kan effect size %s' % (meta[1]['Effect.size'], meta[0]['Effect.size']))
# exact rank test, n = 3 per arm
allv = mut + wt
splits = list(itertools.combinations(range(6), 3))
obsU = stats.mannwhitneyu(mut, wt, alternative='two-sided', method='exact')
print('exact Mann-Whitney two-sided p for these data = %.4f; arrangements %d; minimum attainable p = %.4f' % (
    obsU.pvalue, len(splits), 2 / len(splits)))
z = (9 - 4.5) / math.sqrt(3 * 3 * 7 / 12)
print('normal approximation at complete separation: p = %.4f (no continuity correction), %.4f (with)' % (
    2 * stats.norm.sf(z), 2 * stats.norm.sf((9 - 4.5 - 0.5) / math.sqrt(3 * 3 * 7 / 12))))
# permutation of group means
diffs = [mean([allv[i] for i in s]) - mean([allv[i] for i in range(6) if i not in s]) for s in splits]
print('permutation test of mean difference, two-sided p = %.4f' % (sum(abs(x) >= abs(d) - 1e-9 for x in diffs) / len(diffs)))
pw = openpyxl.load_workbook(sys.argv[2], read_only=True, data_only=True)['Protocol 3']
P = {(i, j): c for i, row in enumerate(pw.iter_rows(min_row=1, max_row=34, values_only=True), 1) for j, c in enumerate(row, 1)}
print('Protocol 3 B5:C6 =', P[(5, 2)], P[(5, 3)], P[(6, 2)], P[(6, 3)], '| G30:G32 =', P[(30, 7)], P[(31, 7)], P[(32, 7)])
wt0 = [P[(5, 2)], P[(5, 3)]]; m0 = [P[(6, 2)], P[(6, 3)]]
print('planning d from the two historical runs = %.4f (sheet B25 %s)' % (
    (mean(m0) - mean(wt0)) / math.sqrt((stdev(m0) ** 2 + stdev(wt0) ** 2) / 2), P[(25, 2)]))
