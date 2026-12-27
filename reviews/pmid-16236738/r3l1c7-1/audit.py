"""Romond 2005 and downstream reports. Run with the sources directory as argument."""
import json
import re
import sys
from math import comb, exp, log, sqrt
from pathlib import Path
from xml.etree import ElementTree as et

import fitz
from scipy import stats

root = Path(sys.argv[1])
out = {}
first = "article.pdf"
app = "nejm_romond_1673sa1.pdf"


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



def require(file, page, *snips):
    line = text(file, page).replace('ﬁ', 'fi').replace('ﬂ', 'fl')
    for s in snips:
        assert s in line, (file, page, s)
    return line


def art(p, *snips):
    return require(first, p, *snips)


# Reversal. The explicit treatment order comes from p. 1679 and the
# two labelled tracks in Figure 2B. Independently sample the plotted heights.
s = art(7, '94.3 percent in the tras- tuzumab group and 91.7 percent in the control',
        'respective rates were 86.6 percent and 91.4 percent', '165 83 82', '133 59 74',
        '0.67', '94.3% 91.4%', '91.7% 86.6%')
with fitz.open(root / first) as d:
    lines = [(q['width'], seg[1], seg[2]) for q in d[6].get_drawings()
             for seg in q['items'] if seg[0]=='l' and abs(seg[1].y-seg[2].y)<.02]
ticks = sorted(a.y for w,a,b in lines if w==.5 and 434<a.y<576 and 350<=b.x<351 and 353<=a.x<354)
edges = sorted(a.y for w,a,b in lines if w==1 and min(a.x,b.x)<450<max(a.x,b.x) and 448<a.y<484)
assert len(ticks)==6 and len(edges)==4
vals = [100-50*((a+b)/2-ticks[0])/(ticks[-1]-ticks[0]) for a,b in (edges[:2],edges[2:])]
assert all(abs(v-printed)<.3 for v,printed in zip(vals,(91.4,86.6)))
out['OS_percent_at_four_years'] = dict(order='concurrent trastuzumab, control', prose=[86.6,91.4],
    labels=[91.4,86.6], estimate_from_curves=vals, tick_y=ticks, path_y=edges,
    proportion_still_at_risk=[82/1672,83/1679])
require('NZ-PHARMAC-75.pdf',11,'91.4','86.6')

# Patient flow. Table 2 column order. Refusers with follow-up are retained.
art(4,'1024 Assigned','1019 Assigned','819 Assigned','814 Assigned','152 Excluded','981 Excluded')
art(5,'355 events','710 primary','nominal 0.0001','3497 patients','233','1159')
require(app,2,'prior to randomization','excluded','97% concordance')
require(app,3,'ignoring any intervening')
assigned = [1024,1019,819,814]
refused = [18,4,13,5]
f_refused = [8,1,4,0]
f_started = [864,863,803,808]
followed = [x+y for x,y in zip(f_refused,f_started)]
assert followed==[872,864,807,808]
pending = [x-y for x,y in zip(assigned,followed)]
assert pending==[152,155,12,6]
def tc(v):
    return [v[1]+v[3],v[0]+v[2]]


art(8,'171 83 90 50','111 60 63 30','15 2 3 3','4 4 2 4')
rows = [[35,15,22,12],[111,60,63,30],[6,2,0,1],[15,2,3,3],[4,4,2,4]]
events = [sum(v) for v in zip(*rows)]
assert events == [171,83,90,50] and tc(events)==[133,261]
assert [x+y for x,y in zip(events,[701,781,717,758])]==followed
art(9,'117 235 352','96 193 289','62 92 154','53 79 132','4 6 10','5 20 25')
art(10,'26 9 35','27 per 1000')
t2 = [tc(v) for v in rows]
t3 = [[117,235],[96,193],[4,6],[5,20]]
first_only = [[sum(x) for x in zip(t2[0], t2[1])]]+t2[1:4]
ys = [list(map(int, z)) for z in re.findall(r'(\d+) (\d+) (\d+)(?= |$)',
    art(10).split('Total no. of patients')[-1].split('Total 26')[0])]
assert len(ys)==13 and [sum(x) for x in zip(*ys)]==[26,9,35]
assert [sum(x) for x in zip(*t3[2:])]==[9,26]
out['flow_treated_control'] = dict(assigned=tc(assigned), followed=tc(followed), pending=tc(pending),
    declined=compare(9,1833,31,1843), followed_among_declining=tc(f_refused),
    first_event=compare(133,1672,261,1679), table2_order='local, distant, contralateral, other primary, death', table2=t2,
    first_only=first_only, allowing_intervening=t3, later_counts=[ [u-x,v-y] for (u,v),(x,y) in zip(t3,first_only)],
    eventfree_assumption=compare(133,1833,261,1843),
    tipping_count_if_controls_have_no_extra_events=next(i for i in range(162) if (133+i)*1843>261*1833),
    both_registry_enrollments=[json.loads((root/(n+'.json')).read_text(encoding='utf8'))['protocolSection']['designModule']['enrollmentInfo']['count'] for n in ('NCT00004067','NCT00005970')])
art(6,'364 (31.4','164','54')
assert sum([22,164,54,27,70,27])==364
out['discontinuations'] = [364/1159,218/1159,218/364]

# Table 1. Common layout: B31 then N9831 within each group, then total.
tbl = art(6).split('Ineligible — no. (%)')[-1]
cells = re.findall(r'(?<![\d.])(\d+)\s*\(([0-9.]+)\)',tbl)
den = [872,807,864,808,3351]
checks = []
for r in re.split(r' — no\. \(%\)',tbl):
    for line in re.finditer(r'(?<![\d.])((?:(?:\d+\s*\([0-9.]+\)|0) ){4}\d+\s*\([0-9.]+\))(?= |$)(?! \d+ ?\()',r):
        series = re.findall(r'(\d+)\s*\(([0-9.]+)\)|\b(0)\b',line[1])
        vals0 = [int(a or c) for a,b,c in series]
        assert len(series)==5 and sum(vals0[:4])==vals0[4], (line[1],series)
        for i,(a,b,c) in enumerate(series):
            assert abs(100*int(a or c)/den[i]-float(b or c))<=.050001,(series,i)
        checks.append(vals0)
assert len(checks)==29,(len(checks),len(cells),checks)
out['baseline_counts'] = checks

# S2, manual lower and upper bounds. Omit the all-data line.
limits = [[.35,.58],[.38,.76],[.04,5.22],[.31,.61],[.36,.76],[.34,.73],
    [.27,.64],[.36,.66],[.35,.82],[.39,.67],[.32,.61],[.33,.86],[.36,.76],
    [.32,.67],[.24,.68],[.02,1.94],[.21,.60],[.41,.65],[.41,.63],[.03,.71]]
out['S2_excluding_one'] = sum(hi<1 for lo,hi in limits)
out['S2_trial_interaction'] = interaction([.45,.35,.58],[.54,.38,.76])
require('Perez-2014-Protocol1-N9831.pdf',109,'710th death')
require('Perez-2014-Protocol2-B31.pdf',114,'0.0005','21.6%')
require('EMA-Herceptin-53.pdf',24,'0.001','0.0005','394 events')
out['power_approx_two_sided_equal_allocation_710'] = {}
for hr in (.75,.784):
    z = sqrt(710/4)*abs(log(hr))
    out['power_approx_two_sided_equal_allocation_710'][str(hr)] = float(stats.norm.cdf(z-1.96)+stats.norm.cdf(-z-1.96))
# Six secondary Table 3 rows as a sensitivity family. Use upper limits for two P values.
p0 = [.0001,.0001,.015,.02,.48,.002]
ix = sorted(range(6),key=p0.__getitem__)
holm = [0.]*6
for j,i in enumerate(ix):
    holm[i] = min(1,max(holm+[p0[i]*(6-j)]))
out['holm_in_table_order'] = holm

# Cardiac screening wording, kept separate from ventricular function surveillance.
out["hypertrophy_exclusion"] = {}
for label,doc,p,phrase in [
    ('2005',first,2,'hypertrophy on echocardiography'),
    ('2011','PMC3164242-zlj3366.pdf',3,'hypertrophy on echocardiography'),
    ('2014','PMC4226805-zlj3744.pdf',2,'hypertrophy on echocardiography'),
    ('2010 protocol','Perez-2014-Protocol2-B31.pdf',34,'hypertrophy on EKG')]:
    require(doc,p,phrase)
    out["hypertrophy_exclusion"][label] = phrase
criteria = json.loads((root/'NCT00004067.json').read_text(encoding='utf8'))['protocolSection']['eligibilityModule']['eligibilityCriteria']
assert 'ventricular hypertrophy on EKG' in criteria
out["hypertrophy_exclusion"]["registry"] = 'ventricular hypertrophy on EKG'
require('FDA-2014-s5311-MedR.pdf',7,'289 deaths','418 deaths')
require('EMA-Herceptin-PI.pdf',24,'707 deaths','289','418')
require('FDA-Herceptin-PI-2024.pdf',29,'289','418')
# One definition part-way through B31, another for the joint results.
art(8,'21 vs. 11','12 vs. 4','28 patients','35 patients','0.79')
out['brain'] = dict(first_isolated=compare(33,1672,15,1679),
    B31_first=compare(21,864,11,872), N9831_first=compare(12,808,4,807),
    B31_any=compare(28,864,35,872), B31_added=[28-21,35-11],
    joint_any_two_feasible_examples=[compare(40,1672,39+i,1679) for i in (0,2)])

# Same-trial reports. Read across the arm columns before comparing papers.
y11 = 'PMC3164242-zlj3366.pdf'
y14 = 'PMC4226805-zlj3744.pdf'
require(y11,5,'1,739','17 32 19 29','243 23.2 137 13.0','174 17.9 100 10.3')
require(y14,1,'710 events','September 2012')
require(y14,3,'2,102','2,101','1,944')
require(y14,4,'40 patients','63 patients')
require(y14,5,'All deaths 418 286','680 473')
require('arch-FDA-Herceptin-2014-cross.pdf',5,'707 deaths','4063','1872','1880','479','682')
require('NRG-BMI-PMC4713289-ia.pdf',17,'2,102')
out['same_trial'] = dict(three_non_equivalent_2011_counts=[
    [2028-1739,162+128,137+7+11+8+100+9+12+7],
    [2017-1528,290+199,243+10+28+9+174+5+15+5]],
    brain_first_2011=compare(32+29,2028,17+19,2017),
    brain_first_2014=compare(63,2028,40,2018),
    B31_2014_figure_top_and_arms=[2101,1047+1055],
    FDA_and_published_N=[2119+1944,2119-17+1944],
    trigger_FDA_journal_deaths=[710,289+418,286+418],
    FDA_journal_DFS=[479+682,473+680])
assert out['same_trial']['three_non_equivalent_2011_counts']==[[289,290,291],[489,489,489]]
assert '0.98' in ''.join(et.parse(root/'b47.xml').getroot().itertext())
assert '1,097' in ''.join(et.parse(root/'sequential.xml').getroot().itertext())

# Olson et al, 2013, Tables 1 and 2, PMC3660080. Rows in order B-31,
# N9831, HERA and PACS. A control appears once per four-study analysis.
def pooled(events):
    # Fixed inverse variance, log crude relative risks, four distinct trials.
    pairs = [(log((x/n)/(y/m)),1/(1/x-1/n+1/y-1/m)) for x,n,y,m in events]
    w = sum(b for _,b in pairs)
    est = sum(a*b for a,b in pairs)/w
    return dict(rr=exp(est), ci=[exp(est+z/sqrt(w)) for z in (-1.96,1.96)],
                p=float(2*stats.norm.sf(abs(est)*sqrt(w))),
                Q=sum(b*(a-est)**2 for a,b in pairs))


o = [(32,1055,17,1046),(19+26,954+949,21,1087),(37,1703,32,1698),(11,260,8,268)]

def mh(events):
    # Mantel-Haenszel ratio and Greenland-Robins variance for RR
    r = sum(x*m/(n+m) for x,n,y,m in events)
    s = sum(y*n/(n+m) for x,n,y,m in events)
    v = sum(((x+y)*n*m-x*y*(n+m))/(n+m)**2 for x,n,y,m in events)/(r*s)
    delta = log(r/s)
    return dict(rr=r/s, ci=[exp(delta+z*sqrt(v)) for z in (-1.96,1.96)],
                p=float(2*stats.norm.sf(abs(delta)/sqrt(v))))


def dl(ev):
    # Descriptive denominator check only. Recurrence is post-assignment.
    b = [log(x*m/(n*y)) for x,n,y,m in ev]
    se2 = [1/x+1/y-1/n-1/m for x,n,y,m in ev]
    w = [1/v for v in se2]
    q = pooled(ev)['Q']
    t2 = max(0,(q-len(w)+1)/(sum(w)-sum(t*t for t in w)/sum(w)))
    adj = [1/(t2+v) for v in se2]
    u = sum(x*y for x,y in zip(adj,b))/sum(adj)
    return dict(Q=q, rr=exp(u), ci=[exp(u+z/sqrt(sum(adj))) for z in (-1.96,1.96)],
                p=float(2*stats.norm.sf(abs(u)*sqrt(sum(adj)))))


assert [sum(v) for v in zip(*o)]==[125,4921,78,4099]
# Perez, JCO 2011 pp 4491-4494, Figure 1A vs B and Table 1
# A to B uses 21/1087 and 15/1097. B to C uses 19/954 and 26/949.
# Published combined treatment arm uses B and C from panel B, A from A.
# Test schedule-specific substitutions, not interchangeable corrections.
seq = [(15,1097,21,1087)]
con = [(29,973,19,971)]  # joint analysis, Perez 2011 p 3370
choices = dict(as_printed=o, no_B31=o[1:], neither_US_trial=o[2:],
    N9831_A_vs_B_only=o[:1]+seq+o[2:], N9831_A_vs_C_only=o[:1]+con+o[2:],
    change_B_only_still_mixed_followup=o[:1]+[(15+26,1097+949,21,1087)]+o[2:])
out['CNS_as_first_recurrence'] = {k:dict(rows=v, iv=pooled(v), mh=mh(v)) for k,v in choices.items()}
assert abs(mh(o)['p']-.038)<.0005
denoms = [(32,137,17,243),(45,174+139,21,225),(37,369,32,458),(11,44,8,52)]
out['among_events'] = dict(printed_denominators=denoms, printed=dl(denoms),
    N9831_A_vs_C_only=dl(denoms[:1]+[(29,100,19,174)]+denoms[2:]))
assert abs(dl(denoms)['p']-.0026)<.00005
# EBCTCG 2021, supplement PDF pp.19,33. Each pair is O minus E and V.
# N9831 contributes two rows. Use printed pooled values for all,
# then sum the five independent remaining rows after removing US trials.
eb = 'PMC8324484-mmc1.pdf'
require(eb,19,'211/ 8299','220/ 8328','0·909','0·599')
require(eb,33,'with or without any concomitant distant recurrence')
brain = [(3.3,11.8),(-3.7,2.8),(-1.1,1.3),(-.3,19.9),(-5.4,24.7),(.7,4.4),(-1.3,10.5),(.3,3.3)]
elsewhere = [(-67.8,95.9),(-10.1,15.4),(-3.9,10.3),(-49.2,99.6),(-96.2,212.4),
             (-9.7,29.2),(-42.3,82.8),(-8.2,15.2)]
def logrank(x,v):
    return dict(O_minus_E=x,variance=v,rr=exp(x/v),
                ci=[exp(x/v+z/sqrt(v)) for z in (-1.96,1.96)],
                p=float(2*stats.norm.sf(abs(x)/sqrt(v))))


def without_us(t):
    return logrank(*(sum(z) for z in zip(*(t[i] for i in (2,4,5,6,7)))))


assert 8299+8328-1697-1066==13864
out['first_distant'] = dict(brain=logrank(-7.5,78.7), outside=logrank(-287.4,560.7),
    brain_without_US=without_us(brain), outside_without_US=without_us(elsewhere))
print(json.dumps(out,sort_keys=True,indent=2))
