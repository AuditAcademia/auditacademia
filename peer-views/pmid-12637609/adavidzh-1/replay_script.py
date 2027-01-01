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


appa='Hochhaus-2017-IRIS-appendix.pdf'
plan='Hochhaus-2017-IRIS-protocol.pdf'
long='Hochhaus-2017.pdf'
euro='EMA-Glivec-PI.pdf'
# Confirm the transcriptions against the OCR layer and apply numerical checks.
# FDA scans have no comparable text layer. See the page numbers below.
art(2,'six months','20 percent basophils','necessary and suf- ficient','C-KIT','ARG')
art(4,'0.0-10.4','0.0-8.0','0.0-39.0','0.0-26.0','67 (12.1)','42 (7.6)')
require(plan,74,'within 6 months','first cytogenetic analysis','< 20% basophils')
require(plan,62,'all crossovers','censored at the point of crossover')
require(plan,155,'2002','regardless of cross-over')
require(plan,179,'385 events')
require(plan,163,'ignoring cross-over')
out['baseline'] = dict(additional_abnormality_all=compare(67,553,42,553),
    by_assessment=compare(67,523,42,530), male=compare(341,553,310,553),
    eligible_window=6, observed_max_months=[10.4,8], observed_max_basophils=[39,26],
    low_platelets_may_be_therapy_related=[47,18],
    Sokal_missing=1106-383-394,Hasford_missing=1106-375-388)
art(5,'474 (85.7) 60 (10.8)','68 (12.3) 175 (31.6)','11 (2.0) 318 (57.5)','4 136','1 53',
    '159 patients','394 (71.2','0.015')
disc=[[12,18,8,10,12,2,0,6],[33,29,7,17,75,6,6,2]]
switch=[[2,3,1,4,0,1,0],[25,28,10,136,41,53,25]]
for i in range(2):
    assert sum(disc[i])==[68,175][i] and sum(switch[i])==[11,318][i]
    assert sum(switch[i])+sum(disc[i])+[474,60][i]==553
art(7,'48 patients','14 pa-','26 patients')
out['disposition']=dict(discontinuations=disc,switches=switch,
    observed_deaths=compare(6+14,553,2+26,553), died_after_leaving=40/48,
    stopped=compare(79,553,493,553),intolerant=compare(4,553,136,553),
    without_safety=compare(2,553,20,553), either_switched_or_stopped_pct=100*493/553,
    without_cytarabine=159/553, comparator_switch_fraction_intolerant=136/318,
    recorded_initial_failure_or_intolerance_switches=[sum(row[:4]) for row in switch],
    switched_for_response_milestone=[sum(row[4:6]) for row in switch])
# Table 3 interleaves left/right rows in this journal scan. Parse all four columns.
t=art(6,'Superficial edema','Mucosal inflammation').split('Superficial edema ')[1].split('*')[0]
parts=re.split(r'((?:\d+(?:\.\d+)? ){3}\d+(?:\.\d+)?)',t)
data={}
prev='Superficial edema'
for k in range(1,len(parts),2):
    key=prev.replace('Biochemical ','').replace('Hematologic ','').replace('sweatii g','sweating').replace('amino- transferase','aminotransferase')
    row=[]
    for v,den in zip(parts[k].split(),[551,533]*2):
        # nearest tenth. The maximum rounding window is <1 whole patient.
        opts=[n for n in range(den+1) if (2000*n+den)//(2*den)==round(10*float(v))]
        assert len(opts)==1,(key,v)
        row.append(opts[0])
    assert row[0]>=row[2] and row[1]>=row[3] and max(row[0]/551,row[1]/533)>.10
    data[key]=row
    prev=parts[k+1].strip()
assert len(data)==42
tests=[]
for name,(i,c,u,v) in data.items():
    for grade,l,r in [('any',i,c),('severe',u,v)]:
        tests.append(dict(term=name,grade=grade,**compare(l,551,r,533)))
last=0
for j,q in enumerate(sorted(tests,key=lambda row:row['p'])):
    last=max(last,min(1.,q['p']*(len(tests)-j)))
    q['holm_within_table']=last
out['Table3']=tests
out['safety_directions']={g:[sum(q['grade']==g and q['gap_points']*sign>0 and
    q['holm_within_table']<.05 for q in tests)for sign in (1,-1)] for g in ['any','severe']}
# Invert all sixteen one-decimal rates, including printed zeros, then redo the 32 limits.
t=art(7,'85.2 (81.9-88.0)','55.7 (50.0-61.2)').split('percent (95% CI)')[1].split('* The level')[0]
rows=[]
for i,(v,l,h) in enumerate(re.findall(r'([0-9.]+) \(([0-9.]+)-([0-9.]+)\)',t)):
    den=[553,553,11,318][i%4]
    opts=[n for n in range(den+1) if (2000*n+den)//(2*den)==round(10*float(v))]
    assert len(opts)==1
    obs=opts[0]
    ci=cp(obs,den)
    assert [round(x,1) for x in ci]==[float(l),float(h)],(i,v,l,h)
    rows.append([obs,den,100*obs/den,ci])
assert len(rows)==16
for j in range(4):
    assert rows[4+j][0]==rows[8+j][0]+rows[12+j][0]
out['Table4'] = dict(inverted=rows,
    tests=[compare(rows[i][0],553,rows[i+1][0],553) for i in (0,4,8)],
    recorded_union_comparator=[max(122,177),122+177],
    minimum_recorded_advantage=100*(471-122-177)/553)
assert [r[0] for r in rows[4:8]]==[471,122,0,177]
out['Table4']['initial_major_control_pct']=100*122/553
out['Table4']['censored_month18_control_pct']=34.7
assert all(q['p']<.001 for q in out['Table4']['tests'])
require('EMA-Glivec.pdf',40,'82.6%','39.8%')
require(euro,19,'21.9%','102/116','3/4=75%','490 (88.6%','129 (23.3%')
require(euro,18,'38–40%','10–12%')
require(euro,20,'93 (16.8%)','165 (29.8%)','0.073','325')
out['European']=dict(Jan2002_ignore_switch=compare(457,553,220,553),FDA_confirmed_early=[
    compare(419,553,67,553),compare(297,553,15,553)],
    later_first_line=compare(490,553,129,553),available_at_84=compare(116,553,4,553),
    molecular_at_84=compare(102,116,3,4), control_exact_limits=cp(3,4),
    age_at_least60=100*242/1106, age_at_least70=100*8/1106)
# Read Figure 2 labels and work from the tabulated counts, never estimated pixels.
art(9,'7 12 18 29 41 42 42','38 73 94 108 119 125 125','530 518 505 487 392 162 7',
    '442 376 334 302 255 99 7','2 5 7 8 11 17 17 17','11 19 28 33 36 39 41 42',
    '543 532 522 513 500 405 166 7','499 458 417 389 362 313 130 9')
ea=[2,7,12,18,29,41,42,42];ra=[543,530,518,505,487,392,162,7];eb=[12,38,73,94,108,119,125,125];rb=[498,442,376,334,302,255,99,7]
ec=[2,5,7,8,11,17,17,17];rc=[543,532,522,513,500,405,166,7];ed=[11,19,28,33,36,39,41,42];rd=[499,458,417,389,362,313,130,9]
def logrank_bounds(E,R,F,S,n):
    E,R,F,S=[([0] if i%2==0 else [553])+lst[:n] for i,lst in enumerate((E,R,F,S))]
    least=most=low=high=0
    for i in range(1,n+1):
        d=E[i]+F[i]-E[i-1]-F[i-1]
        a=R[i]/(R[i]+S[i-1])
        b=R[i-1]/(R[i-1]+S[i])
        least+=d*a
        most+=d*b
        low+=d*min(a*(1-a),b*(1-b))*(R[i]+S[i])/(R[i]+S[i]+d-1)
        high+=d*.25
    assert least>E[-1]
    return [least,most,low,high,2*stats.norm.sf((most-E[-1])/sqrt(low)),2*stats.norm.sf((least-E[-1])/sqrt(high))]

# Consecutive cuts are treated as end-of-interval risk sets with aligned event counts,
# no entrants and no further follow-up of a person after being censored.
def km(E,R):
    lo=hi=1.
    a=553
    prev=0
    rows=[]
    for c,b in zip(E,R):
        d=c-prev
        assert 0<=d<=a-b
        lo*=b/(b+d)
        hi*=1-d/a
        rows.append([c,b,100*lo,100*hi,553-b-c])
        prev,a=c,b
    return rows
out['Figure2']={}
for q,e,r,f,s,early,late in [('A',ea,ra,eb,rb,[96.6,79.9],[92.1,73.5]),
                             ('B',ec,rc,ed,rd,[98.5,93.1],[96.7,91.5])]:
    c=[km(e,r),km(f,s)]
    for i,g in [(3,early),(5,late)]:
        for x,y in zip(c,g): assert x[i][2]-.05<y<x[i][3]+.05
    lr={str(t*3):logrank_bounds(e,r,f,s,t) for t in [4,6,8]}
    assert lr['18'][-1]<.001 and lr['24'][-1]<.001
    out['Figure2'][q]=dict(KM_by_arm=c,logrank_bounds=lr,
        before18_censored=[c[0][5][-1],c[1][5][-1]],
        unrecorded_treatment_events_to_tie_if_none_in_control=f[5]-e[5],
        crude_at18=compare(e[5],553,f[5],553))
# Design check. Uniform half year entry, exponential control, competing dropout.
def event_rate(hr,drop):
    hazard=hr*log(2)/5
    total=hazard+drop
    return hazard/total*(1-(exp(-5*total)-exp(-5.5*total))/(.5*total))
expected=[n*sum(event_rate(hr,d)for hr in [1,.75])/2 for n,d in
          [(822,0),(1032,.10),(1032,-log(.90))]]
alpha=stats.norm.isf(.025)
mu=-log(.75)*sqrt(385/4)
out['plan']=dict(events=expected,expected_imatinib_5y=.5**.75,
    power=stats.norm.sf(alpha-mu)+stats.norm.cdf(-alpha-mu))
assert round(expected[0])==385 and expected[1]>385>expected[2]
# FDA stat PDF pp.18–19. Reconstruct conditional power, no trial model refit.
pred=[]
for hr,lo,hi,n in [(.183,.117,.285,127),(.158,.102,.245,141)]:
    se=log(hi/lo)/(2*alpha)
    known=1/se**2
    future=(385-n)/4
    pred.append([n,se]+[float(stats.norm.cdf((-log(hr)*known-log(t)*future-alpha*sqrt(known+future))/sqrt(future)))for t in (1,.75)])
assert [round(u[2]*100,1)for u in pred]==[96.9,99.3]
# FDA clinical Part 3 pp.5–8. Top row, five event types, by arm.
tab34=[[24,8,6,4,2,4],[103,32,39,6,24,2]]
tab35=[[25,8,6,4,2,4],[119,33,38,6,25,2]]
given=[[4.5,1.8,1.1,.7,.4,.7],[21.5,5.9,6.8,1.1,4.5,.4]]
bad=[[i,j,y,p,100*y/553]for i,(x,z) in enumerate(zip(tab35,given))
     for j,(y,p) in enumerate(zip(x,z))if round(100*y/553,1)!=p]
assert len(bad)==3
out['FDA']=dict(conditional_power=pred, table34=tab34,table35=tab35,
    table34_first_line_percent=[100*x/553 for x in (22,94)],
    table35_percent_checks=bad,table35_unaccounted=[v[0]-sum(v[1:])for v in tab35],
    WBC=dict(committee_only=26-10,FDA_only=27-10,both=10,union=26+27-10,disagreement=26+27-20),
    different_event_totals=[24+103,24+117,25+119])
# Follow the same comparison group over time. Compare like category labels.
require('druker-06.pdf',3,'359 (65)','144 (26)','41 (7)','49 (9)','48 (9)')
require('PMC2791923-0941669.pdf',3,'n = 144','n=97','n = 77')
require(appa,11,'363 (65.6)','(n = 533)')
require(long,3,'31.5%','26.2%','8.0%')
transitions=[[136,41+53,25,25+28+10],[144,41+49,48,25+29+23],
             [144,97,41,77]]
assert list(map(sum,transitions))==[318,359,359]
out['crossover'] = dict(categories_in_order=['intolerance','response milestone','other or reluctance','progression'],
    snapshots=transitions, later_total=363,
    age60_count=[114,128], comparator_in_2006_and_2009_totals=[16+178+359,13+181+359])
require(long,4,'111','165','356','288','86','100')
require(appa,21,'442','111','388','165','270 (61.09)','72 (64.86)',
    '41 (36.94)','100 (22.62)','36 (21.82)','92 (23.71)')
assert 356+86+111==288+100+165==553
out['survival10']=dict(unknown=compare(111,553,165,553),
    under40_in_unknown_vs_known=[compare(41,111,100,442),compare(36,165,92,388)],
    known_survivors=[356,288], deaths_at10=[86,100], deaths_end=[89,105],
    if_all_unknown_died=[100*356/553,100*288/553],
    if_all_unknown_alive=[100*467/553,100*453/553],
    difference_points_bounds=[100*(356-453)/553,100*(467-288)/553],
    tie_if_unknown_deaths_treated_minus_control=14,
    at_least_to_flip_if_control_unobserved_deaths_zero=[15,111],
    male_counts_2003_2017=[[341,310],[270+72,219+91]],
    additional_abnormality_2003_2017_no=[[456,488],[352+91,326+145]],
    additional_abnormality_2003_2017_yes=[[67,42],[53+14,31+11]])
require(appa,20,'99 (17.9) 178 (32.2)','38 (6.9) 71 (12.8)')
yearly=text(appa,20).split('Yearly frequency of patients')[1:]
years=[]
for block in yearly:
    p=re.findall(r'year(?: or later)? (\d+) (\d+)',block)
    assert len(p)==10
    years.extend([[int(x) for x in v] for v in zip(*p)])
assert list(map(sum,years))==[99,178,38,71]
out['longitudinal'] = dict(first_year_plot=[q[3]for q in [ea,eb,ec,ed]],
   first_year_later=[q[0] for q in years],first_seven_later=[sum(q[:7]) for q in years],
   seven_year_label=[93,165], event_categories_later=[sum(q)for q in [[38,15,28,1,17],[71,42,36,19,10]]],
   first4_advanced=[sum(q[:4]) for q in years[2:]])
require(long,4,'second neoplasm','62 (11.3%)')
s6=require(appa,19,'Blast crisis in chronic myeloid leukemia','62 (11.3)','2 patients, and 23 other neoplasms',
    'should be considered as disease progression')
ncat=list(map(int,re.findall(r' (\d+) \([\d.]+\)',s6.split('* Includes benign')[0])))
assert ncat==[62,11,6,6,5,4,4,3,3,3,3,2,2,2],ncat
out['neoplasms']=dict(patients=ncat[0],list_plus_notes=sum(ncat[1:])+2+23,
    bounds_after_dropping_just_two_CML_labels=[62-5-2,62],
    percent_bounds=[100*55/551,100*62/551])
# Within one year multiple diagnoses may affect the same participant.
s4=require(appa,14,'Any system organ class 51 (9.3)','16 (2.9) 11 (2.2)')
events=[16,11,3,1,6,6,2,1,2,4,1,1]
denoms=[551,509,456,427,410,385,359,339,306,273,260,151]
out['S4']=dict(total_people=51,sum_year_counts=sum(events),
    by_year=[100*x/y for x,y in zip(events,denoms)])
# Table 3, 2017. Recheck each displayed nonzero rate in the two denominators.
t=require(long,7,'292/412','123/134','190/204','129/204').split('Baseline 2/523')[1]
t='2/523'+t.split('*')[0]
rates=[]
for match in re.finditer(r'(\d+)/(\d+) \(([\d.]+)\) ([\d.]+)',t):
    u,v,x,y=map(float,match.groups())
    rates.append([int(u),int(v),x,y,100*u/v,100*u/553])
assert len(rates)==26,len(rates)
out['long_response']=dict(printed_and_computed=rates,exceptions=[
   x for x in rates if round(x[4],1)!=x[2]or round(x[5],1)!=x[3]])
require(appa,23,'492 (89.0)','473 (85.5)','458 (82.8)','416 (75.2)')
out['long_response'].update(cumulative_complete=458,confirmed_complete=416,at_ten_years=123,
    unknown_at_ten_years=553-134, one_year_complete=292,one_year_evaluable=412)
# 2017 Table 4. Crude comparisons cannot reproduce a log rank test.
require(long,8,'153 151','164 89','100 (100','0 9 (10.1)')
out['landmark_year']=dict(deaths=[compare(15,153,22,151),compare(12,164,13,89)],
    CML_deaths=[compare(4,153,15,151),compare(0,164,9,89)],
    upper_limit_if_complete_binomial_followup=cp(0,164)[1])
for n,keys in [(2406902,['mice']),(2179728,['mice']),(2204061,['mice']),(1691092,['mice']),
               (21747082,['435','96%','81%']),(40205062,['nine']),(12783372,['96.7%','91.5%'])]:
    doc=et.parse(root/f'abstract-{n}.xml')
    assert all(key in ' '.join(doc.getroot().itertext()) for key in keys),n
print(json.dumps(out,indent=2,sort_keys=True))
