"""Recount Douillard 2013 and the use of the same trial in later studies.
Local inputs only. The README identifies the transcribed figures and filings.
"""
from collections import Counter
from html.parser import HTMLParser
from itertools import product
import json
from math import comb, log, sqrt, exp
from pathlib import Path
import re
import sys

import fitz
from scipy import stats

root = Path(sys.argv[1])
out = {}

def text(name, page):
    with fitz.open(root / name) as d:
        return ' '.join(d[page - 1].get_text().split())


def pct(x, n):
    return (200*x+n)//(2*n)  # integer percent, nearest, half up


def counts(den, label):
    return [i for i in range(den+1) if pct(i, den) == label]


def cp(x, n):
    ci = stats.binomtest(x, n).proportion_ci(.95, method="exact")
    return [100 * float(c) for c in ci]


def compare(a, n, b, m):
    # Probability ordering, conditional on margins. Integer weights avoid near ties.
    k = a+b
    ways = [comb(n, i)*comb(m, k-i) for i in range(max(k-m, 0), min(n, k)+1)]
    assert sum(ways) == comb(n+m, k)
    observed = comb(n, a)*comb(m, b)
    p = sum(x for x in ways if x <= observed)/sum(ways)
    assert abs(stats.fisher_exact([[a, n-a], [b, m-b]]).pvalue-p) < 1e-10
    return dict(counts=[a, n, b, m], percent=[100*a/n, 100*b/m],
                gap_points=100*(a/n-b/m), p=p)


def interaction(t1, t2):
    # Approximate, independent, two-sided Wald calculation on printed estimates.
    z = stats.norm.ppf(.975)
    beta = log(t1[0]/t2[0])
    se = sqrt(sum(log(b/a)**2 for _, a, b in [t1, t2]))/(2*z)
    return dict(ratio=exp(beta), interval=[exp(beta-z*se), exp(beta+z*se)],
                se=float(se), p=float(2*stats.norm.sf(abs(beta)/se)))



# The accessible journal file is 12 main pages plus a 27-page appendix.
article = "NEJMoa1305275-combined.pdf"
with fitz.open(root / article) as d:
    assert len(d) == 39
    main = ['']+[' '.join(p.get_text().split()) for p in d]
assert "among those with NRAS mutations in exon 3" in main[9]
assert "mutually exclusive" in main[4] and "additional 13" in main[5]


def classify(raw):
    lines = []
    for i in range(12, 26):
        t = raw(i).replace("†", "").replace(", ", ",").split()[1:]
        if i == 12:
            t = t[t.index("1"):]
        if i == 25:
            t = t[:t.index("641")+8]
        for k in range(0, len(t), 8):
            assert t[k:k+2] == [str(len(lines)+1), "WT"]
            lines.append(t[k+2:k+8])
    return lines


rows = classify(lambda i: main[12+i])
assert len(rows) == 641 and {len(r) for r in rows} == {6}


def positive(value):
    return value not in ('FAIL', 'WT')


def status(values):
    if any(positive(v) for v in values):
        return 'positive'
    return 'unknown' if 'FAIL' in values else 'negative'


def census(xs):
    return dict(Counter(xs))


def margin(xs):
    return [sum(v == 'WT' for v in xs), sum(positive(v) for v in xs), xs.count('FAIL')]


margins = [margin(v) for v in zip(*rows)]
assert margins == [[614, 24, 3], [584, 36, 21], [615, 22, 4],
                   [610, 26, 5], [629, 0, 12], [566, 53, 22]]
by_braf = {k: census(status([r[5]]) for r in rows if status([r[3]]) == k)
           for k in ['negative', 'positive', 'unknown']}
assert by_braf['positive'] == {'negative': 26}
assert all(status(r[:5]) == 'negative' for r in rows if positive(r[5]))
# Reference information for a Cox slope in a subset with one predictor level:
# all x_i = 0 among the 26, hence every risk set has variance zero.
out['p1031'] = dict(NRAS_exon3_rows_BRAF_columns=by_braf,
    BRAF_available_within_NRAS3=sum(positive(r[3]) and r[5] != 'FAIL' for r in rows),
    joint_positive=sum(positive(r[3]) and positive(r[5]) for r in rows),
    figureS7_BRAF_arm_sizes_control_then_combination=[309, 310],
    figureS7_NRAS3_arm_sizes_control_then_combination=[319, 317])
ras = census(status(r[:5]) for r in rows)
either = census(status(r) for r in rows)
table = {k: census(status([r[5]]) for r in rows if status(r[:5]) == k)
         for k in ['negative', 'positive', 'unknown']}
all_known = sum('FAIL' not in r for r in rows)
both = sum(status(r[:5]) != 'unknown' and r[5] != 'FAIL' for r in rows)
new = ras['positive']
assert [new, ras['negative'], ras['unknown'], all_known, both] == [108, 512, 21, 602, 606]
# A positive RAS result and missing BRAF or both incomplete could mask
# additional joint positives. Do not infer full exclusion under incomplete testing.
out['missing_both_or_second_test'] = dict(
    max_joint_in_641=sum('FAIL' in r and all(st != 'negative' for st in
                           [status(r[:5]), status([r[5]])]) for r in rows),
    max_joint_NRAS3_BRAF_in_641=sum(
        all(x != 'WT' for x in [r[3], r[5]]) for r in rows))
out['S1'] = dict(margins_WT_positive_FAIL=margins, tested=len(rows), any_result=sum(
    set(r) != {'FAIL'} for r in rows), complete=all_known, ras=ras,
    extra_calls=sum(len(x.split(',')) for r in rows for x in r[:5] if positive(x)),
    ras_by_braf=table, either=either, both=both,
    both_percent=100*both/1183, all_ras=440+641-ras['unknown'],
    all_composite=440+641-either['unknown'],
    added_fractions={str(n):100*new/n for n in (620, 641, 656)})
assert 440+641-either['unknown'] == 1047
# Table S1 contains no outcomes or arm labels. Do not attach them to people.
# A later review paraphrases this within-subgroup sentence and cites PRIME.


class Visible(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts = []

    def handle_data(self, data):
        self.parts.append(data)


html = (root / 'alshamsi-2015.html').read_text('utf-8')
v = Visible()
v.feed(html)
visible = ' '.join(' '.join(v.parts).split())
assert 'among those with NRAS mutations in exon 3' in visible
ref = html.split('id="B39"')[1].split('</li>')[0]
assert '24024839' in ref and 'Douillard' in ref
out['review_2015'] = dict(same_subgroup_wording=True, reference=39, pmid=24024839)

# Counts from Fig 2 and Figs S2-S3. The Japanese K107 tables (PDF pp.96,98)
# give the exon 2 PFS components. The trial report pp.4-5 gives primary OS.
# The 2013 exploratory death counts are in EMA Table 4. Order is drug+chemo, chemo.
totals = {'old_negative': [325, 331], 'old_positive': [221, 219],
          'negative': [259, 253], 'new': [51, 57], 'pooled': [272, 276]}
pfs = [[199, 215], [167, 157], [156, 170], [38, 35], [205, 192]]
primary = [[165, 190], [152, 142], [128, 148], [35, 33], [187, 175]]
update = [[256, 279], [193, 195], [204, 218], [46, 46], [239, 241]]


def check_groups(v):
    a, b, c, d, e = v
    assert [x+y for x, y in zip(b, d)] == e
    return [x-y-z for x, y, z in zip(a, c, d)]


unassigned = [check_groups(x) for x in [list(totals.values()), pfs, primary, update]]
assert unassigned == [[15, 21], [5, 10], [2, 9], [6, 15]]
out['composition'] = dict(totals=totals, order=list(totals), PFS=pfs, OS=primary,
    updated_OS=update, unclassified_N_PFS_OS_updated=unassigned,
    s3a_rounded=[pct(205, n) for n in [275, 272]], correct_fractions=[205/272, 192/276],
    codon59_removed_assigned=[259-253, 253-252], removed_primary_deaths=[128-123, 148-148])
# Unclassified within the 656. Assume stable membership, accumulating reported deaths.
# For each arm allocate from three cells to a subgroup, keeping cuts consistent.
cells = [[e, u-e, n-u] for n, e, u in zip(unassigned[0], unassigned[2], unassigned[3])]
patterns = list(product(*(range(k+1) for cell in cells for k in cell)))
assert len(patterns) == 73500


def sensitivity(idx):
    t, c = list(totals.values())[idx]
    a, b = primary[idx]
    x, y = update[idx]
    hits, early, late = [], [], []
    for w in patterns:
        i, j, k, r, s, z = w
        nt, nc = t+i+j+k, c+r+s+z
        d = 100*((a+i)/nt-(b+r)/nc)
        du = 100*((x+i+j)/nt-(y+r+s)/nc)
        early.append(d)
        late.append(du)
        if (a+i)*nc < (b+r)*nt and (x+i+j)*nc < (y+r+s)*nt:
            hits.append((sum(w), w))
    return dict(early_points=[early[0], min(early), max(early)],
                update_points=[late[0], min(late), max(late)],
                fewest_for_both_negative=min(hits) if hits else None)


out['crude_only'] = {tag:sensitivity(i) for i, tag in enumerate(totals) if i >= 2}
out['crude_only']['number_of_count_patterns'] = len(patterns)
out['crude_only']['cells'] = cells
# Match the Table 2 hypotheses within group versus between groups.
negative = [[.72, .58, .90], [.78, .62, .99], [.77, .64, .94]]
new_pos = [[1.28, .79, 2.07], [1.29, .79, 2.10], [1.39, .91, 2.13]]
all_pos = [[1.31, 1.07, 1.60], [1.25, 1.02, 1.55], [1.21, 1.01, 1.45]]


def wald(x):
    h, l, u = x
    return float(2*stats.norm.sf(abs(log(h))*2*stats.norm.ppf(.975)/log(u/l)))


for tag, g in [('new_positive', new_pos), ('pooled_positive', all_pos)]:
    out[tag] = [dict(endpoint=ep, hr_ci=v, p_within=wald(v), versus_negative=interaction(t, v))
                for ep, t, v in zip(['PFS', 'OS', 'updated OS'], negative, g)]
assert '1.21 (1.01–1.45) 0.04 0.001' in main[6]
# Additional sensitivity only. The four negative-group tests were sequential,
# not this additional family of six correlated interaction comparisons.
itests = [.04, .07, .01, .001, .004, .001]  # use .001 for <.001
out['interaction_bonferroni_illustration'] = [round(min(1, 6*v), 4) for v in itests]

# Response checks. The registry has the original exon 2 categories. Validate
# the exact-interval assumption on all 4 cells before using it as a scenario.
registry = json.loads((root/'NCT00364013.json').read_text('utf-8-sig'))
resp = registry['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][2]
reg_n = [int(v['value']) for v in resp['denoms'][0]['counts']]
reg_vals = resp['classes'][0]['categories'][0]['measurements']
reg_k = []
for n, r in zip(reg_n, reg_vals):
    k = round(float(r['value'])*n/100)
    assert [round(v, 2) for v in (100*k/n, *cp(k, n))] == [
        float(r[field]) for field in ['value', 'lowerLimit', 'upperLimit']]
    reg_k.append(k)
assert reg_k == [175, 154, 85, 85]


def candidates(rate, lower, upper, maximum, k0=None):
    fits = []
    for n in range(1, maximum+1):
        for k in ([k0] if k0 else counts(n, rate)):
            if k > n or pct(k, n) != rate:
                continue
            if [round(x) for x in cp(k, n)] == [lower, upper]:
                fits.append((k, n))
    return fits


# EMA pp.12–13. Consistency across three nested group definitions.
neg_options = [candidates(59, 52, 65, 259, 149), candidates(46, 40, 53, 253, 114)]
new_options = [candidates(40, 26, 55, 51), candidates(54, 40, 67, 57)]
possible = []
for i in range(2):
    fits = []
    for (a, n), (b, m) in product(neg_options[i], new_options[i]):
        k_rest, n_rest = reg_k[i]-a-b, reg_n[i]-n-m
        if not 0 <= k_rest <= n_rest <= unassigned[0][i]:
            continue
        k_full, n_full = reg_k[i+2]+b, reg_n[i+2]+m
        check = [pct(k_full, n_full), *[round(v) for v in cp(k_full, n_full)]]
        if check != [[40, 34, 46], [43, 37, 49]][i]:
            continue
        fits.append(dict(negative=[a, n], newly_positive=[b, m], unresolved=[k_rest, n_rest],
                         all_positive=[k_full, n_full]))
    possible.append(fits)
assert list(map(len, possible)) == [2, 2]
out['response_if_same_cut_and_exact_limits'] = dict(earlier_numbers=reg_k, earlier_bases=reg_n,
    negative_options=neg_options, new_options=new_options, joint_options=possible,
    new_crude_gaps=sorted({round(100*(a/n-b/m), 4)
                           for t, c in product(*possible)
                           for a, n in [t['newly_positive']] for b, m in [c['newly_positive']]}))
# Safety population, Table 4. Worst grades are mutually exclusive but a person
# may discontinue for several reasons. Treat 2 x 8 margins as a descriptive family.


def intcells(s):
    return [(int(x), int(y)) for x, y in re.findall(r'(\d+) \((\d+)\)', s)]


safety = intcells(main[10].split('Any adverse event')[-1])
assert len(safety) == 48
safety_n = [256, 250, 506, 268, 275, 543]
safety_out = {}
for k, label in enumerate(['any', 'grade3', 'grade4', 'grade5', 'serious',
                           'discontinued', 'stop_nonserious', 'stop_serious']):
    row = safety[k*6:(k+1)*6]
    assert all(pct(x, n) == y for (x, y), n in zip(row, safety_n))
    for j in (0, 3):
        a, b, all_ = [v[0] for v in row[j:j+3]]
        assert a+b == all_
        comp = compare(a, safety_n[j], b, safety_n[j+1])
        comp['bonferroni_16'] = min(1, 16*comp['p'])
        safety_out[('negative_' if not j else 'positive_')+label] = comp
out['table4'] = safety_out
# Exploratory difference between the two absolute serious-event gaps.
# Independent group approximation. No person-time or model adjustment.
a, b, c, d = [121/268, 84/275, 110/256, 92/250]
gap_diff = (a-b)-(c-d)
se_gap = sqrt(sum(p*(1-p)/n for p, n in zip([a,b,c,d],[268,275,256,250])))
out['serious_event_gap_difference'] = dict(difference=gap_diff,
    ci=[gap_diff-1.96*se_gap, gap_diff+1.96*se_gap],
    p=float(2*stats.norm.sf(abs(gap_diff)/se_gap)))
out['table4_stop_both_reasons_by_inclusion_exclusion'] = [
    safety_out[g+'stop_nonserious']['counts'][i]+safety_out[g+'stop_serious']['counts'][i]
    -safety_out[g+'discontinued']['counts'][i] for g in ['negative_', 'positive_'] for i in [0, 2]]
# Udar 2018 Tables 1-2, pp. 2004-6. Rows are panel negative then positive.
udar = 'PMC6153611.1.pdf'
udar_sup = '432_2018_2688_MOESM1_ESM.pdf'
assert '441 patients were compared' in text(udar, 4)
assert '1.21; P = 0.001' in text(udar, 9)
paired = [[206, 3], [5, 227]]
bases = [217, 311]
absent = [n-sum(r) for n, r in zip(bases, paired)]
out['paired'] = dict(paired=paired, bases=bases, absent=absent, negative=206/211, positive=227/230,
    missing=compare(79, 311, 8, 217), ratio=(79/311)/(8/217), bounds=[433/528, 520/528])
assert absent == [8, 79]
s = text(udar_sup, 4)
size = [int(x) for x in re.findall(r'\(n=(\d+)\)', s)]
cells = intcells(s)
assert len(cells) == 78 and size == [106, 111, 163, 148, 324, 331]
baseline = []
for i in range(13):
    r = cells[6*i:6*(i+1)]
    a = compare(sum(v[0] for v in r[:4]), sum(size[:4]),
                sum(v[0] for v in r[4:]), sum(size[4:]))
    a.update(row=i+1, incompatible=[j+1 for j, ((x, y), n) in enumerate(zip(r, size))
                                    if pct(x, n) != y], bonferroni=min(1, 13*a['p']))
    baseline.append(a)
out['udar_baseline'] = baseline
rates = [int(v.replace('.', '')) for v in re.findall(r'(\d+\.\d+)%', text(udar_sup, 7))]
assert rates == [4739, 5261, 4739, 3982, 1278]


def compatible(numbers):
    solutions = []
    for n in range(1, 1184):
        guess = [round(v*n/10000) for v in numbers]  # at most one integer per label
        if sum(guess) == n and all((20000*x+n)//(2*n) == r for x, r in zip(guess, numbers)):
            solutions.append([n, guess])
    return solutions


assert [441, [209, 232]] in compatible(rates[:2])
out['udar_s4'] = dict(paired_fit=[441, [209, 232]], triple=compatible(rates[2:]))
assert out['udar_s4']['triple'] == [[1017, [482, 405, 130]]]
# FDA P160038, Tables 18 and 19. Broader group includes the restricted sample.
fda = text('FDA-2017-P160038B.pdf', 40)
assert '0.971 (0.592, 1.591)' in fda and 'all nominally less than 1' in fda
out['later_panel'] = dict(restricted=dict(n=528,
    PFS=interaction([.700, .516, .948], [1.242, .976, 1.582]),
    OS=interaction([.754, .555, 1.024], [1.156, .906, 1.476])),
    valid=dict(n=722,
    PFS=interaction([.756, .588, .970], [1.234, 1.003, 1.518]),
    OS=interaction([.806, .626, 1.036], [1.086, .883, 1.336])),
    table19_HRs_above_1=sum(x > 1 for x in [.756, 1.234, 1.134, .806, 1.086, .971]))
print(json.dumps(out, allow_nan=False, sort_keys=True, indent=2))
