"""CO.17 using the pinned files. python -I audit.py karap08
The chart readings use the specified editions and PyMuPDF version.
Risk-set membership is an observed count, not a Kaplan-Meier estimate.
"""
from math import floor, ceil, exp, sqrt, log
from pathlib import Path
from datetime import date
from xml.etree import ElementTree as ET
import json
import sys

import fitz
import numpy as np
from scipy import stats

root = Path(sys.argv[1])
ncic = 'NCIC-2011-correlative.pdf'
fda = 'FDA-2012-P110030b.pdf'
out = {}


def text(name, i):
    with fitz.open(root / name) as d:
        return ' '.join(d[i-1].get_text().split())


def holm(ps):
    idx = np.argsort(ps)
    a = np.ones(len(ps))
    a[idx] = np.minimum(1, np.maximum.accumulate(np.array(ps)[idx] * np.arange(len(ps), 0, -1)))
    return a.tolist()


# p. 1761. Transcribe all categorical tests. The age P is for continuous age.
# Each line contains all randomized, mutant and wild type. Complete binary cells by subtraction.
N = np.array([572,164,230])
table = [
    ('age <65', [335,99,133], None),
    ('female', [204,63,74], .20),
    ('performance', [[136,34,56],[302,94,127],[134,36,47]], .70),
    ('site', [[332,108,137],[133,32,50],[107,24,43]], .41),
    ('prior radiotherapy', [202,50,77], .53),
    ('adjuvant', [211,57,83], .79),
    ('regimens', [[104,27,46],[217,69,86],[159,46,63],[92,22,35]], .70),
    ('irinotecan', [550,161,219], .12),
    ('oxaliplatin', [559,163,222], .06),
    ('liver', [463,129,189], .38),
    ('lung', [368,98,144], .57),
    ('nodes', [247,64,103], .25),
    ('ascites', [86,23,38], .50),
    ('number of sites', [[93,27,40],[153,45,63],[173,42,75],[153,50,52]], .27),
    ('cetuximab', [287,81,117], .77)]
rows = {}
for key, fields, pp in table:
    x = np.atleast_2d(fields)
    if len(x) == 1:
        x = np.vstack([x,N-x])
    assert np.array_equal(x.sum(axis=0),N)
    all_, m, w = x.T
    measured, missing = m+w, all_-m-w
    tr = stats.chi2_contingency([m,w], correction=False)
    diff = stats.chi2_contingency([measured,missing], correction=False)
    rows[key] = dict(printed=pp, Pearson=tr.pvalue, minimum_expected=tr.expected_freq.min(),
                     matches=None if pp is None else bool(round(float(tr.pvalue),2)==pp),
                     tested=measured.tolist(), untested=missing.tolist(),
                     availability_P=diff.pvalue)
for row, h in zip(rows.values(), holm([v['availability_P'] for v in rows.values()])):
    row['availability_Holm15'] = h
out['table2'] = rows
# Table 1 variant counts, treatment then control. Only unique subject counts enter survival.
mutation_rows = [[7,6,28,1,7,28,0,0,7,0],[4,3,33,1,10,20,1,1,13,1]]
assert list(map(sum,mutation_rows)) == [84,87]
out['table1'] = dict(entries=171, subjects=164, double_entries=[84-81,87-83],
                     assessed_percent=100*394/572, among_assessed=100*164/394,
                     possible_whole_trial_percent=[100*x/572 for x in [164,164+178]])
out['treated'] = {}
for label, a, b in [('response',15,1),('rash',111,68)]:
    ct = [[a,117-a],[b,81-b]]
    out['treated'][label] = dict(counts=ct, rates=[100*a/117,100*b/81],
        Pearson=stats.chi2_contingency(ct, correction=False).pvalue,
        Yates=stats.chi2_contingency(ct).pvalue, Fisher=stats.fisher_exact(ct).pvalue)

# The order is mutant drug, mutant control, wild type drug, wild type control.
# 2008 NEJM Figures 1, 2 and 2011 NCIC CTG PDF pp. 9-10, every common 2 months.
os1 = [[75,67,45,26,15,10,7,4],[76,64,39,26,19,12,10,7],
       [110,101,88,75,48,31,19,8],[105,88,65,34,23,17,12,5]]
os2 = [[81,69,46,27,16,11,7,4],[83,69,42,28,20,13,11,7],
       [117,108,95,81,52,34,20,9],[113,92,69,36,24,17,12,5]]
pf1 = [[75,19,7,3],[76,26,9,4],[110,68,44,24,8,5],[105,41,13,2,1,1]]
pf2 = [[81,21,8,3],[83,27,9,4],[117,74,50,26,8,5],[113,43,14,2,1,1]]
# Read numbers by position. The journal file stores 12 before 10 months in one panel.
with fitz.open(root/'article.pdf') as art:
    for page, ys, x1, x2, expected in [(8,[229,237],92,292,[os1[1],os1[3]]),
                                       (6,[226,250,452,476],93,292,os1),
                                       (7,[232,256,454,478],328,530,pf1)]:
        words = art[page-1].get_text('words')
        for y,row in zip(ys,expected):
            hits = sorted((u[0],int(u[4])) for u in words if x1<u[0]<x2 and abs(u[1]-y)<2 and u[4].isdigit())
            assert [v for _,v in hits] == row
assert '81 21 8 3' in text(ncic,9)
assert '117 108 95 81 52 34 20 9' in text(ncic,10)
for kind, ne, nc in [('OS',os1,os2),('PFS',pf1,pf2)]:
    gaps = [(np.subtract(v,u)).tolist() for u,v in zip(ne,nc)]
    assert all(min(g)>=0 and max(np.diff(g))<=0 for g in gaps)
    out[kind] = dict(journal=ne, NCIC=nc, gap=gaps,
        start=[sum(v[0] for v in x) for x in (ne,nc)],
        unequal=sum(t!=0 for g in gaps for t in g))
assert all(all(t<=u for t,u in zip(a,b)) for a,b in zip(out['PFS']['gap'],out['OS']['gap']))

# Slide p.9, full trial and tissue-tested people. Derive the complement in each arm.
full = np.array([[287,245,189,136,87,60,37,20,13,4],[285,235,157,85,58,37,26,15,11,8]])
sub = np.array([[198,177,141,108,68,45,27,13,8,3],[196,161,111,64,44,30,23,12,8,5]])
assert np.array_equal(sub[:,:8], np.array(os2[:2])+np.array(os2[2:]))
assert all(' '.join(map(str,row)) in text(ncic,9) for row in [*full,*sub])
with fitz.open(root/'Jonker-archive20170508.pdf') as parent:
    for y,row in zip([223,239],full):
        hits = sorted((u[0],int(u[4])) for u in parent[3].get_text('words')
                      if u[0]>340 and abs(u[1]-y)<2 and u[4].isdigit())
        assert [v for _,v in hits][:10]==row.tolist()
out['min_calendar_days'] = (date(2006,3,6)-date(2005,8,31)).days
rem = full-sub
assert (rem>=0).all() and (np.diff(rem)<=0).all()
# Secondary screen over all nonzero time labels from both arms. Totals overlap across time.
keep = []
for i in range(2):
    for t in range(1,len(full[i])):
        at = np.array([sub[i,t],rem[i,t]])
        n = np.array([sub[i,0],rem[i,0]])
        tab = np.stack([at,n-at],axis=1)
        keep.append(dict(month=t*2, arm=['cetuximab','support'][i], rows_tested_untested=tab.tolist(),
                         percent=(100*at/n).tolist(), Fisher=stats.fisher_exact(tab).pvalue))
for row, h in zip(keep,holm([row['Fisher'] for row in keep])):
    row['holm18'] = h
out['observed_risk_sets'] = keep

# Partial identification using the two curves, not a reconstruction of event times.
# NCIC p.9. Index 43/119 is top tick (also start height), not the y-axis cap.
with fitz.open(root/ncic) as doc:
    dr = doc[8].get_drawings()
heights = []
for i,j in [(44,76),(120,152)]:
    axis = dr[i]['rect']
    yr = dr[j]['rect'].y0
    assert abs(yr-dr[i-1]['rect'].y0)<.15 and 55<axis.y0-yr<59
    vals = []
    for path in dr[j:j+2]:
        for kind,a,b in path['items']:
            left,right = [(r.x-axis.x0)*18/axis.width for r in [a,b]]
            if a.x < b.x and a.y == b.y and left<=6.03 and right>=5.97:
                vals.append((axis.y0-a.y)/(axis.y0-yr))
    heights.append([min(vals), max(vals)])

# If k are still followed and C were previously censored, k/(N-C) <= KM <= (k+C)/N.
# Extremes come from putting all censors before, or after, the deaths.
# Conditional on a common risk-set convention/timing in the two charts.
cuts = []
for tol in [0,.005,.01,.015,.02,.025]:
    upper = heights[0][1]+tol
    lower = heights[1][0]-tol
    maxc = floor(287-136/upper)
    minc = max(0,ceil(198*lower-108))
    cuts.append(dict(allowance_points=100*tol, max_full_censored=maxc,
                     min_tested_censored=minc, max_untested_censored=maxc-minc,
                     max_untested_alive=(28+maxc-minc)/89, min_tested_alive=108/198))
out['six_month_sensitivity'] = dict(curves=heights, equalize_requires=ceil(89*108/198-28),
                                    scenarios=cuts)

# Horizontal step heights in a narrow window around 12 months. Use min/max across dashes.
# Use path numbers only on the two files pinned by SHA. Audit by hand on the displayed figures.
with fitz.open(root/'article.pdf') as doc:
    paths = doc[5].get_drawings()
with fitz.open(root/ncic) as doc:
    plots = doc[9].get_drawings()
out['one_year'] = []
for (lo,hi,y,sa,sb,axis,pct) in [(737,960,705,138,140,108,13.2),(961,1310,705,141,144,108,19.6),
                                  (6,319,722,222,223,192,28.3),(320,704,722,224,225,192,20.1)]:
    yr, xr = paths[y]['rect'], paths[y+1]['rect']
    assert 182<xr.width<184 and 110<yr.height<118
    x = xr.x0+12*xr.width/14
    heights = []
    for path in paths[lo:hi+1]:
        r = path['rect']
        if r.height < .25 and r.width > .28 and r.x1 >= x-1.4 and r.x0 <= x+1.4:
            heights.append(100*(yr.y1-(r.y0+r.y1)/2)/yr.height)
    ax = plots[axis]['rect']
    steps = []
    for path in plots[sa:sb+1]:
        for kind, a, b in path['items']:
            if kind=='l' and abs(b.y-a.y)<.2 and a.x<b.x:
                left, right = [(v.x-ax.x0)*18/ax.width for v in (a,b)]
                if left<=12.08 and right>=11.92:
                    steps.append(100*(ax.y0-a.y)/(ax.y0-plots[sb]['rect'].y0))
    out['one_year'].append(dict(prose=pct, paper=[min(heights),max(heights)],
                                NCIC=[min(steps),max(steps)]))

# The binary covariate yields at most 1/4 information per event. See README for proof.
z = stats.norm.ppf(.975)
def evidence(m, w):
    (h1,l1,u1),(h2,l2,u2) = m,w
    s = lambda l,u: log(u/l)/(2*z)
    se = sqrt(s(l1,u1)**2+s(l2,u2)**2)
    ratio = h1/h2
    return dict(positive=m, negative=w, ratio=ratio, CI=[ratio*exp(t*z*se) for t in (-1,1)],
                approximate_interaction=2*stats.norm.sf(abs(log(ratio))/se))


intervals = {'OS':((.98,.70,1.37),(.55,.41,.74)), 'PFS':((.99,.73,1.35),(.40,.30,.54))}
for name, (m,w) in intervals.items():
    d = []
    for label,(hr,l,u),n in [('mutant',m,151),('WT',w,215)]:
        r = (u+.005)/(l-.005)
        d.append(dict(group=label, max_ratio=r, minimum_ratio_at_figure_N=exp(4*z/sqrt(n)),
                      min_events=ceil((4*z/log(r))**2), unrounded_bound=(4*z/log(r))**2))
    out[name]['intervals'] = d
    out[name]['contrast'] = evidence(m,w)
assert out['PFS']['intervals'][0]['min_events'] == 158
out['FDA_OS'] = evidence((.91,.67,1.24),(.63,.47,.84))
out['FDA_PFS'] = evidence((1.12,.84,1.49),(.42,.32,.56))
assert all(str(x) in text(fda,42) for x in [.0699,.0703])
assert all(str(x) in text(fda,48) for x in [.1525,.1822,.1658])

# FDA p.50, first matrix. Dashes taken as zero. Printed total 573 deliberately includes one duplicate.
matrix = np.array([[9,0,0,0,0,0,0,4,1],[0,49,0,0,2,2,0,6,12],[0,0,1,0,0,0,0,6,0],
                   [1,2,0,7,0,0,0,5,1],[0,1,0,0,5,0,0,0,5],[0,0,0,0,2,35,0,12,5],
                   [1,0,0,0,0,0,20,10,9],[0,5,0,0,4,6,1,184,45],[0,0,0,0,2,2,0,1,2],
                   [0,2,1,1,1,2,0,7,99]])
row = np.array([14,71,2,16,11,54,40,245,7,113])
col = np.array([11,59,2,8,16,47,21,230,179])
summary = np.array([[97,7,7],[2,1,4],[45,185,16],[33,38,137]])
assert '12ARG - - 1 - - - - 6 - 2' in text(fda,50)
out['FDA_tables'] = dict(row_deltas=(matrix.sum(axis=1)-row).tolist(),col_deltas=(matrix.sum(axis=0)-col).tolist(),
                         gross=int(matrix.sum()), expected_with_duplicate=int(row.sum()),
                         lower_table_sum=int(summary.sum()), lower_table_rows=summary.sum(axis=1).tolist(),
                         lower_table_cols=summary.sum(axis=0).tolist(), discordant=38+16, agreement=322/376)
matrix[2,7] = 1
assert np.array_equal(matrix.sum(axis=0),col) and np.array_equal(matrix.sum(axis=1),row)
# Collapse. Refer to notes (b) and (c). One "other" is a conventional-test negative by kit definition.
c = np.array([[a[-1],a[-2],a[:7].sum()] for a in (matrix[9],matrix[8],matrix[7],matrix[:7].sum(axis=0))])
c[0,2] -= 1
out['FDA_tables']['collapse_after_margin_repair_and_duplicate_removal'] = c.tolist()
assert int(c.sum()) == 572
# A further recoding is not unique. Do not modify the lower cells to force agreement.
assert [int(c[0].sum()),int(summary[0].sum())] == [112,111]

# Later abstract P values checked against body paragraphs, not new randomized groups.
doc = ET.parse(root/'Loree2021.xml')
paras = [' '.join(''.join(p.itertext()).split()) for p in doc.iter('p')]
assert any('KRAS alone (P=0.067)' in p and 'combined RAS (P=0.037)' in p for p in paras)
assert any('KRAS (P=0.0002)' in p and 'for PFS using a test of interaction' in p for p in paras)
assert '(115) BSC (114)' in text('PMC5557867.1.pdf',4)
# van Helden Table 1D and Amado Fig 2B. Hypothetical size-weighting sensitivity only.
def pool(counts):
    w = sum(counts[:2])/sum(counts)
    return dict(counts=counts,total=sum(counts), log_weighted=exp(w*log(.4)+(1-w)*log(.45)),
                arithmetic_weighted=w*.4+(1-w)*.45)


v = [(log(hi/lo)/(2*z))**2 for lo,hi in [(.30,.54),(.34,.59)]]
p = sum(1/a for a in v)
lr = sum(log(hr)/a for hr,a in zip([.40,.45],v))/p
out['pooled'] = dict(as_tabulated=pool([110,105,115,114]), per_participant=pool([117,113,124,119]),
                     inverse_variance=[exp(lr+t*z/sqrt(p)) for t in [-1,0,1]], Q=log(.45/.40)**2/sum(v),
                     max_log_center=sqrt(.355*.525), minimum_printed_center=.435)
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
