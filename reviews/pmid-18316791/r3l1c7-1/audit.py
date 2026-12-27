"""Amado et al. 2008. Give the directory of sources in README as the argument.
No downloads. All tests added here are descriptive or sensitivity calculations.
Use the cited editions. The two image-only filings are transcribed, not OCRed.
"""
import itertools
import json
from math import comb, log, sqrt, exp
from pathlib import Path
import re
from statistics import median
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


def naive_design_power(hr):
    # Illustration only. Impose a weighted average on log HRs and treat all
    # 380 observations as events. Neither assumption follows from the paper.
    z = stats.norm.ppf(.975)
    beta = (log(.54)-.4*log(hr))/.6
    delta = abs(beta-log(hr))/sqrt(4/228+4/152)
    return dict(assumed_mut=hr, implied_wt=exp(beta),
                power=float(stats.norm.sf(z-delta)+stats.norm.cdf(-z-delta)))


article = 'article.pdf'
ema = 'EMA-Vectibix-scientific-discussion.pdf'
ca = 'HC-Vectibix-63326.pdf'
jp = 'PMDA-Vectibix-K101_2.pdf'
fig = text(article, 6)
assert 'excluding missing' in fig
assert 'including those with unassessable' in text(article, 2)
labels = [list(map(int, v)) for v in re.findall(
    r'PR \((\d+)%\) SD \((\d+)%\) PD \((\d+)%\)', fig)]
# Best responses in A, B, C, D order. Match by the whole triple, not PDF text order.
assigned = [84, 124, 100, 119]  # Fig 1, Table 1
missing = [15, 16, 32, 16]  # Results p.1628
pr = [0, 21, 0, 0]
sd = [10, 42, 8, 14]
observed = [n-u for n, u in zip(assigned, missing)]
assert len(labels) == 4 and all(f'{u} of {n}' in text(article, 3)
                                 for u, n in zip(missing, assigned))

with fitz.open(root / article) as d:
    draws = d[5].get_drawings()
    ops = re.findall(r'([\d.-]+) ([\d.-]+) ([\d.-]+) ([\d.-]+) re\b',
                     d[5].read_contents().decode('latin1'))
raw = [0]*4
for op in ops:
    x, y, w, h = map(float, op)
    if 0 < w < 3 and h != 0 and y < 410:
        raw[2*(y < 248)+(x > 305)] += 1


def bars(panel, tol):
    axis = [475.71, 628.71][panel//2]
    xs, colors, decreases = [], [0, 0, 0], 0
    for v in draws:
        r = v['rect']
        if not v['fill'] or not (0 < r.width < 3 and r.height > 0):
            continue
        if (r.x0 < 300) != (panel % 2 == 0) or min(abs(r.y0-axis), abs(r.y1-axis)) > tol:
            continue
        red = v['fill'][0]  # grey partial, yellow stable, blue progressive
        colors[0 if .3 < red < .7 else 1 if red >= .7 else 2] += 1
        assert len(v['items']) == 1 and v['items'][0][0] == 're'
        decreases += (r.y0+r.y1)/2 > axis
        xs.append(r.x0)
    xs.sort()
    steps = [b-a for a, b in zip(xs, xs[1:])]
    assert len(xs) == raw[panel] and max(steps) < 1.5*median(steps)
    return dict(visible=len(xs), colors=colors, decreases=decreases)


panels = []
for i, (n, m, a, b) in enumerate(zip(assigned, observed, pr, sd)):
    t = [a, b, m-a-b]
    annotation = [pct(c, n) for c in t]
    assert labels.count(annotation) == 1

    def solutions(den):
        return [list(x) for x in itertools.product(*(counts(den, j) for j in annotation))
                if sum(x) == m]

    assert solutions(n) == [t] and not solutions(m)
    v = bars(i, .25)
    assert v == bars(i, .5)
    panels.append(dict(panel='ABCD'[i], assigned=n, assessed=m, label=annotation,
                       counts=t, assessed_percent=[100*c/m for c in t],
                       label_solutions_assessed=solutions(m),
                       assessed_minus_visible=[c-d for c, d in zip(t, v['colors'])], **v))
assert raw == [62, 101, 60, 97]
out['figure4'] = panels
out['target_change'] = dict(treated=[panels[i]['decreases'] for i in [0, 1]],
                            control_prose=[6, 178],
                            control_visible=[sum(p['decreases'] for p in panels[2:]), sum(raw[2:])],
                            control_assessed=sum(observed[2:]))
# Full strata, assessed only and sharp marginal bounds. Different endpoints
# can attain their extremes in different hypothetical completions.
for name, (i, j) in [('negative', (1, 3)), ('positive', (0, 2))]:
    block = {}
    for endpoint, y in [('response', pr), ('stable', sd),
                        ('response_or_stable', [a+b for a, b in zip(pr, sd)])]:
        a, b, n, m = y[i], y[j], assigned[i], assigned[j]
        block[endpoint] = dict(full=compare(a, n, b, m),
                               assessed=compare(a, observed[i], b, observed[j]),
                               smallest=compare(a, n, b+missing[j], m),
                               largest=compare(a+missing[i], n, b, m))
    out[name] = block
out['response_sensitivity'] = dict(negative_cp=cp(21, 124), positive_cp=cp(0, 84),
                                    assessed_positive_cp=cp(0, 69),
                                    first_positive_count_to_reach_21_over_124=next(
                                        x for x in range(16) if x*124 >= 21*84),
                                    missing_outside_assayed=[35-15-16, 53-32-16])
out['ascertainment'] = compare(208, 231, 219, 232)
out['unassessed_positive'] = compare(15, 84, 32, 100)
out['unassessed_negative'] = compare(16, 124, 16, 119)
# Nine binary summaries per stratum from Table 1, descriptive family.
names = ['male', 'white', 'colon', 'ecog0', 'ecog1', 'ecog2plus',
         'adjuvant', 'prior2', 'prior3']
vals = [[47, 84, 53, 43, 28, 13, 27, 54, 23], [83, 122, 86, 53, 56, 15, 50, 79, 41],
        [64, 97, 65, 37, 47, 16, 40, 74, 24], [76, 118, 82, 40, 62, 17, 32, 63, 49]]
out['table1'] = {}
for tag, i in [('positive', 0), ('negative', 1)]:
    out['table1'][tag] = {nm: compare(x, assigned[i], y, assigned[i+2])
                          for nm, x, y in zip(names, vals[i], vals[i+2])}
out['table1_min_p_times18'] = min(1., 18*min(v['p'] for k in out['table1'].values()
                                             for v in k.values()))
# Figure 3 overlapping 3 and 3+ rows. Count only 3+ in the partition.
out['figure3_unallocated'] = {k: 243-sum(v) for k, v in dict(
    sex=[159, 84], age=[141, 102], primary=[168, 75], ecog=[211, 32],
    prior2_or3plus=[142, 100], sites=[172, 69], egfr_percent=[60, 101, 81],
    intensity=[69, 127, 47]).items()}
out['table2'] = dict(calls=[sum([8, 34, 0, 15, 7, 5, 15]), sum([7, 36, 3, 25, 7, 9, 14])],
                     people=[84, 100], dual=1)
reg = json.loads((root / 'NCT00113763.json').read_text('utf-8-sig'))['resultsSection']
meas = reg['outcomeMeasuresModule']['outcomeMeasures']
out['registry'] = [dict(number=i+1, endpoint=meas[i]['title'], type=meas[i]['type'],
                        window=meas[i]['timeFrame'],
                        counts=[int(v['value']) for v in meas[i]['denoms'][0]['counts']],
                        result=[float(v['value']) for v in meas[i]['classes'][0]
                                ['categories'][0]['measurements']]) for i in [0, 1, 2, 8, 9]]
out['safety'] = dict(at_risk=[s['seriousNumAtRisk'] for s in
                              reg['adverseEventsModule']['eventGroups']],
                     fits28={str(n): counts(n, 28) for n in [82, 83, 84]},
                     fits44={str(n): counts(n, 44) for n in [122, 123, 124]})
assert out['registry'][-2]['result'] == [12.3, 7.3]
assert out['registry'][-1]['result'] == [7.4, 7.3]


def grid(name, pg, marker):
    sections = text(name, pg).split(marker)[1:]
    rows = []
    for section in sections:
        numbers = [int(z) for z in re.findall(r'\b\d+\b', section)[:52]]
        assert len(numbers) == 52
        rows.append([numbers[:26], numbers[26:]])
    assert len(rows) == 2
    return rows


journal = grid(article, 5, 'No. of patients at risk')[::-1]
europe = grid(ema, 63, 'Subjects at risk:')
moved = grid(ema, 64, 'Subjects at risk:')
assert journal == europe
out['risk_rows_negative_then_positive'] = dict(matching_cells=104, original=journal, moved=moved,
    week8_original=[r[4] for pair in journal for r in pair],
    week8_moved=[r[4] for pair in moved for r in pair])
assert '0.49 (95% CI: 0.37, 0.65)' in text(ema, 64)
assert '0.44 (95% CI, 0.30 to 0.63)' in text(article, 3)
out['interaction'] = interaction([.45, .34, .59], [.99, .73, 1.36])
# Bound for *independent* subgroup Wald summaries rounded to two places.
# Let their intervals be as narrow as rounding allows and their estimates as far apart.
se_min = sqrt(log(1.355/.735)**2+log(.585/.345)**2)/(2*stats.norm.ppf(.975))
out['interaction']['optimistic_p_bound_independent_rounded'] = float(
    2*stats.norm.sf(log(.995/.445)/se_min))
# An even tighter lower bound assumes each CI is centered on its own log HR.
# For the positive group the printed upper limit is at least 1.355
# and its HR is at most .995. Hence half-width >= log(1.355/.995).
# For WT simply minimize total width. The extreme choices do not even
# need to be jointly attainable to give a conservative bound.
se_center = sqrt(log(1.355/.995)**2 + (log(.585/.345)/2)**2)/stats.norm.ppf(.975)
out['interaction']['p_lower_if_wald_centered_and_independent'] = float(
    2*stats.norm.sf(log(.995/.445)/se_center))
out['illustrative_power'] = [naive_design_power(hr) for hr in [1, .8]]
out['os_interaction'] = interaction([.99, .75, 1.29], [1.02, .75, 1.39])
out['scan_times'] = dict(negative_group_events=[115, 114], median_gap_weeks=[12.3-7.3, 16-8],
                         adjusted_hr_article=.44, adjusted_hr_ema=.49)
# Figure A1B crossover deaths and N, Poulin-Costello non-switchers, Fig 5 of Amado
out['crossover'] = dict(flow=[90, 77], narrative=[91, 77], wt_percent=[100*x/119 for x in (90, 91)],
    reconstructed_control_deaths_N=[[85+25, 91+28], [73+22, 77+23]],
    all_deaths=[107+79, 110+95], descriptive_product=.99*.68)
assert '14.0, 31.9' in text(ca, 51)
out['canada'] = dict(wt=cp(20, 91), positive_crossed=cp(0, 77), positive_original=cp(0, 84),
                     n_for_zero_43=[n for n in range(1, 170) if round(cp(0, n)[1], 1) == 4.3],
                     week8_treated_minus_control=26.2-34.4)
assert 'disease control rate did not differ' in text('HAS-Vectibix-2010.pdf', 5)
# Sponsor tables in the 2010 Japanese filing K101, pp.111–113. Image transcription.
with fitz.open(root / jp) as d:
    assert len(d) == 164
    assert all(d[i-1].get_images() for i in (111, 112, 113))
events = [[115, 114, 107, 110], [76, 95, 79, 95]]
printed = [[93, 96, 86, 92], [90, 95, 94, 95]]
for i, ns in enumerate([[124, 119], [84, 100]]):
    assert [pct(x, n) for x, n in zip(events[i], ns*2)] == printed[i]
    assert not any(pct(x, n) == q for x, n, q in zip(events[i], [208, 219]*2, printed[i]))
out['japan'] = dict(subgroup_events_PFS_OS=events, summed=[sum(x) for x in zip(*events)],
                    printed_combined=[191, 205, 186, 205],
                    bsc_max_weeks=[69, 85], pooled_max_weeks_printed=25,
                    bsc_max_months=[25, 20], pooled_max_months_printed=25)
# Older FDA statistical review, PDF pp.13,17,18, manually transcribed.
def paired(t):
    a, b, c, d = t
    return dict(cells=t, n=sum(t), mcnemar=float(stats.chi2.sf((b-c)**2/(b+c), 1)),
                exact=stats.binomtest(b, b+c).pvalue)


both, plus = [58, 7, 17, 6], [6, 2, 0, 1]
out['earlier_fda'] = dict(percent=[15000/179, 15300/173], printed=[89, 84],
    actual_totals=[sum(x) for x in [[195, 36, 221, 11], [186, 45, 182, 50],
                                    [193, 38, 208, 24], [190, 41, 208, 24]]],
    printed_totals=[453]*4, both_and_printed_control=paired(both), active=paired(plus),
    implied_control=paired([x-y for x, y in zip(both, plus)]))


def kim():
    # Separate trial. Read vertical portions of the colored step function in
    # Supplementary Figure 2B. 0.315 pt = half the weight at each end.
    pdf = 'bjc2016309x2.pdf'
    assert '24/26 (96)' in text(pdf, 1)
    with fitz.open(root / pdf) as d:
        segments = []
        for v in d[0].get_drawings():
            c, r = v.get('fill'), v['rect']
            if (c and len(c) == 3 and c[0] < .15 and .55 < c[1] < .75
                    and 424 <= r.y0 < 625 and 180 < r.x0 < 700 and r.height > 1
                    and .6 < r.width < .8):
                segments.append((r.x0, r.y0+.315, r.y1-.315))
    segments.sort()
    assert len(segments) == 19
    assert all(abs(t[2]-u[1]) < .02 for t, u in zip(segments, segments[1:]))
    drops = [end-segments[0][1] for x, start, end in segments]
    assert 195 < drops[-1] < 197
    feasible = {}
    for limit in [.75, 1.2, 2.0]:
        # At each jump allow anyone to leave before it, then one or more tied events.
        states = [(26, 1., 0)]
        for dy in drops:
            nxt = []
            for n, surv, ev in states:
                for r in range(1, n+1):
                    for k in range(1, r+1):
                        s = surv*(1-k/r)
                        if abs((1-s)*drops[-1]-dy) <= limit:
                            nxt.append((r-k, s, ev+k))
            states = nxt
        feasible[str(limit)] = sorted(set(x[2] for x in states))
    return dict(s2b_levels_pt=drops, feasible_events=feasible, printed_fraction_percent=2400/26,
                one_more_event_percent=2500/26, trial_response=compare(51, 189, 3, 188))


out['kim_2016'] = kim()
print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))
