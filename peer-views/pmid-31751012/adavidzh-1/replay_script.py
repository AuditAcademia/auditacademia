"""FLAURA final overall survival. Run python -I audit.py rama20
Use the named public files in README.md. No individual records are imputed.
"""
from fractions import Fraction as F
from math import sqrt, log, exp
from pathlib import Path
import json
import re
import sys

from bs4 import BeautifulSoup
import fitz
from scipy import stats, integrate, optimize

root = Path(sys.argv[1])


def p(name, i):
    with fitz.open(root / name) as doc:
        return ' '.join(doc[i-1].get_text().split()).replace('ﬁ','fi').replace('ﬂ','fl')


def main(i): return p('article.pdf', i)
def appendix(i): return p('nejmoa1913662_appendix.pdf', i)
def protocol(i): return p('nejmoa1913662_protocol.pdf', i)
def report(i): return p('D5160C00007-CSR-addendum.pdf', i)
def fr(i): return p('HAS-CT18220.pdf', i)


N = [279,277]
# Figure 1, months 0 to 54, spacing 3 months. Visually checked on printed p. 44.
risk = [[279,276,270,254,245,236,217,204,193,180,166,153,138,123,86,50,17,2,0],
        [277,263,252,239,219,205,182,165,148,138,131,121,110,101,72,40,17,2,0]]
surv = [[89,74,54],[83,59,44]]
# Sponsor release, 30 September 2019, results table. In tenths of a percentage point.
precise = [[891,742,537],[825,589,441]]
continuing = [[695,423,280],[473,162,94]]
us = json.loads((root/'NCT02296125.json').read_text('utf-8-sig'))['resultsSection']
eu = ' '.join(BeautifulSoup((root/'2014-002694-11-results.html').read_bytes(),'html.parser').stripped_strings)


def recover(tenths,n):
    solutions = [m for m in range(n+1) if 2*abs(1000*m-tenths*n) <= n]
    assert len(solutions)==1, (tenths,n,solutions)
    return solutions[0]


def records():
    os = us['outcomeMeasuresModule']['outcomeMeasures'][6]
    assert 'Overall Survival' in os['title']
    assert all('Global' in v['title'] for v in os['groups'][:2])
    data = {r['title']:[int(v['value']) for v in r['categories'][0]['measurements'][:2]]
            for r in os['classes']}
    assert data['Death']==[155,166] and data['Still in survival follow-up']==[104,86]
    assert data['Terminated prior to death']==[20,25]
    assert list(map(sum,zip(*data.values())))==N
    assert 'Death 155 166 45 44 Still in survival follow-up 104 86 25 17' in eu
    assert '29 months' in os['timeFrame'] and '29 months' in eu
    assert 'from the date of randomisation' in protocol(558)
    assert '321/556' in report(8) and '313 [56.3%]' in report(7)
    assert '150 [53.8%]' in report(7) and '163 [58.8%]' in report(7)
    primary_reasons = [150,163]
    assert [17+2+1,24+1+0] == data['Terminated prior to death']
    assert '2 (0,7) 1 (0,4)' in fr(20)
    return dict(global_status=data, death_as_termination_reason=primary_reasons,
                endpoint_minus_termination=[a-b for a,b in zip(data['Death'],primary_reasons)],
                total_deaths=sum(data['Death']), maturity_pct=32100/556,
                percent_with_status_ended_early=[2000/279,2500/277],
                study_decision_lost_other=[[17,2,1],[24,1,0]])


def two_look(events):
    # Sensitivity only. Correlated standard normal statistics, two two-sided looks.
    rho = sqrt(141/events)
    sd = sqrt(1-rho*rho)
    norm = stats.norm
    first = norm.isf(.0015/2)
    def excess(alpha):
        last = norm.isf(alpha/2)
        # Cross first at either side, or cross last without crossing first
        def both(z):
            return norm.pdf(z)*(norm.sf((last-rho*z)/sd)+norm.cdf((-last-rho*z)/sd))
        return .0015 + alpha - 2*integrate.quad(both,first,12)[0] - .05
    return optimize.brentq(excess,.03,.06)


def intervals():
    a = us['outcomeMeasuresModule']['outcomeMeasures'][6]['analyses'][0]
    assert a['groupIds']==['OG000','OG001'] and a['statisticalMethod']=='Log Rank'
    assert [float(a[k]) for k in ['paramValue','ciPctValue','ciLowerLimit','ciUpperLimit','pValue']]==[.799,95,.6409,.9963,.0462]
    assert '0.799 (95.05% CI 0.641 to 0.997)' in appendix(8)
    assert '0.0495' in protocol(560) and '334 death events' in protocol(562)
    assert '318 death events' in protocol(519) and 'December 21, 2018' in protocol(4)
    assert '0,6406;0,9968' in fr(20) and '0,6409;0,9963' in fr(20)
    assert '95.05% CI, 0.64 to 1.00' in main(4)
    assert 'interim OS analysis the HR was 0.799' in report(8)
    assert 'final analysis of OS' in report(10)
    assert 'IC95% [0,37 ;1,08]' in fr(19)
    assert '99.85%CI' in p('PMDA-2018-review.pdf',13)
    # Compatibility witness only, not fitted statistics. HR = exp(score / variance).
    hr, se = .79908,.112533
    v = se**-2
    u = log(hr)*v
    pv = float(2*stats.norm.sf(abs(u)/sqrt(v)))
    def ci(alpha):
        z = stats.norm.isf(alpha/2)
        return [float(exp(u/v + sign*z/sqrt(v))) for sign in (-1,1)]
    assert round(pv,4)==.0462
    assert [round(x,4) for x in ci(.05)]==[.6409,.9963]
    assert [round(x,4) for x in ci(.0495)]==[.6406,.9968]
    assert [round(x,3) for x in ci(.0495)]==[.641,.997]
    assert round(ci(.0495)[1],2)==1 and pv<.0495
    boundaries = {str(d):two_look(d) for d in [318,321,334]}
    assert {round(x,4) for x in boundaries.values()}=={.0495}
    shift = stats.norm.isf(.05/2)
    delta = sqrt(318/4)*abs(log(.75))
    j = stats.norm.isf(.0495/2)
    return dict(witness_hr=hr,witness_se=se,witness_U=u,witness_V=v,
                witness_ci95=ci(.05),witness_ci9505=ci(.0495),witness_p=pv,
                nominal_two_look_sensitivity=boundaries,adjusted_alpha=.0495,
                approx_power_equal_allocation=float(stats.norm.cdf(delta-shift)+stats.norm.sf(delta+shift)),
                critical_hr_equal_allocation=exp(-j/sqrt(318/4)),
                observed_minus_planned_events=[321-318,321-334],
                median_gap_months=round(38.6-31.8,1),
                hazard_reduction_pct=100*(1-.799),
                relative_reduction_in_KM_mortality_pct=[100*(1-(1000-x)/(1000-y)) for x,y in zip(*precise)])


def graph():
    # Supplemental Figure S2 A,B and C,D, PDF pp. 12-13, hand transcribed.
    race1=[[174,172,156,135,118,100,81,48,8,0],[173,156,137,113,97,87,74,52,15,0]]
    race2=[[105,98,89,82,75,66,57,38,9,0],[104,96,82,69,51,44,36,20,2,0]]
    exon=[[175,174,171,164,161,156,144,135,129,120,114,107,97,88,58,33,13,2,0],
          [174,168,161,154,142,133,120,107,95,91,86,77,69,64,43,29,12,2,0]]
    l858r=[[104,102,99,90,84,80,73,69,64,60,52,46,41,35,28,17,4,0],
           [103,95,91,85,77,72,62,58,53,47,45,44,41,37,29,11,5,0]]
    matched = 0
    for i in [0,1]:
        for a,b,c in [(race1[i],race2[i],risk[i][::2]),(exon[i][:-1],l858r[i],risk[i][:-1])]:
            assert len(a)==len(b)==len(c)
            assert [x+y for x,y in zip(a,b)]==c
            matched += len(c)
    with fitz.open(root/'article.pdf') as doc:
        paths=doc[3].get_drawings()
    curves=sorted([s for s in paths if len(s['items'])>100], key=lambda s:s['color'][0])
    assert len(curves)==2
    # x limits from the vector axis at 0 and 54 months in the archived journal PDF.
    def at(m): return 187.969+(491.480-187.969)*m/54
    def pct(y): return (261.270-y)*100/(261.270-70.590)
    marks=[]
    for idx,c in enumerate(curves):
        # Only the vertical stroke of each plus. Overprinted labels or ties can conceal ticks.
        xs=[]
        for piece in paths:
            if piece['color']!=c['color'] or len(piece['items'])!=1: continue
            item=piece['items'][0]
            if item[0]=='l' and abs(item[1].x-item[2].x)<.02 and abs(abs(item[1].y-item[2].y)-3.831)<.05:
                xs.append(item[1].x)
        flat=[(min(a.x,b.x),max(a.x,b.x),a.y) for tag,a,b in
              (item for item in c['items'] if item[0]=='l') if abs(a.y-b.y)<.001]
        levels=[pct(next(y for l,r,y in flat if l<=at(m)<=r)) for m in [12,24,36]]
        assert all(abs(h-x/10)<.4 for h,x in zip(levels,precise[idx]))
        marks.append(dict(tick_strokes_before_12_24_36_39=[sum(x<at(m) for x in xs) for m in (12,24,36,39)],
                          graph_percent_12_24_36=levels,
                          total_distinct_drawn_strokes=len(xs)))
    return dict(subgroup_sums_checked=matched,at_risk=risk,figure=marks)

def survival_bounds(n, r, values, scale):
    """Outer bounds using rational intervals. Each integer time is a *month*.

    At risk at consecutive landmarks a,b. Within that interval d deaths,
    a-b-d censorings. Moving all censorings before all deaths minimizes
    the KM multiplier b/(b+d). The reverse order maximizes it at (a-d)/a.
    Keep an enclosing survival interval per cumulative death count.
    Gaps filled by taking the hull only widen the possible set.
    """
    prev={0:(F(1),F(1))}
    assert r[0]==n
    summary=[]
    for i,(a,b) in enumerate(zip(r[:12],r[1:13]),1):
        nxt={}
        for d0,(low,high) in prev.items():
            for d in range(a-b+1):
                lo,hi=low*F(b,b+d),high*F(a-d,a)
                if i%4==0:
                    x=values[i//4-1]
                    lo=max(lo,F(x*2-1,2*scale))
                    hi=min(hi,F(x*2+1,2*scale))
                if lo>hi: continue
                total=d0+d
                if total in nxt:
                    lo=min(lo,nxt[total][0])
                    hi=max(hi,nxt[total][1])
                nxt[total]=(lo,hi)
        assert nxt
        prev=nxt
        if i%4==0:
            summary.append(dict(month=i*3,death_range=[min(nxt),max(nxt)],
                           censor_range=[n-b-max(nxt),n-b-min(nxt)],
                           possible_alive=[b,n-min(nxt)]))
    return summary


def sensitivity():
    assert '30.4375 days' in protocol(509)
    assert 'censoring occurred from 39 months' in report(8)
    assert '74 (69–79) 59 (53–65)' in main(4)
    assert '54 (48–60) 44 (38–50)' in main(4)
    out={}
    for label,values,scale in [('paper',surv,100),('release',precise,1000)]:
        x,y=[survival_bounds(n,r,v,scale) for n,r,v in zip(N,risk,values)]
        floors=[100*(a['possible_alive'][0]/279-b['possible_alive'][1]/277) for a,b in zip(x,y)]
        ceilings=[100*(a['possible_alive'][1]/279-b['possible_alive'][0]/277) for a,b in zip(x,y)]
        assert min(floors)>0
        out[label]=dict(osimertinib=x,comparator=y,lower_gap_points=floors,upper_gap_points=ceilings)
    assert out['paper']['comparator'][-1]['death_range'][0]==141
    assert out['release']['comparator'][-1]['death_range'][0]==143
    # How much does the paper-only minimum tolerate? Illustrative reporting perturbation.
    out['gap_if_one_fewer_treated_known_alive_and_one_more_control_alive']=100*(137/279-137/277)
    out['gap_if_only_one_fewer_treated_known_alive']=100*(137/279-136/277)
    return out


def sequencing():
    draft=p('NEJMoa1913662-author-draft-with-appendix.pdf',21)
    assert '195 (70) 117 (42) 78 (28)' in draft and '130 (47) 44 (16) 24 (' in draft
    assert '79 of 279 patients' in main(1) and '78 (28) 26 (9)' in main(4)
    assert '79 of 279 patients' in p('WHO-essential-meds-2021.pdf',2)
    continued=[[recover(t,n) for t in row] for row,n in zip(continuing,N)]
    assert continued==[[194,118,78],[131,45,26]]
    assert '68 35 12 14 4 96 47 20 11 6' in appendix(18)
    assert 'second subsequent therapy 72 92' in appendix(18)
    bins=[[68,35,12,14,4],[96,47,20,11,6]]
    # S4 by race, and by variant, all bins including >=5.
    for partition in (
        [[[39,23,7,12,2],[29,12,5,2,2]],[[55,25,14,6,5],[41,22,6,5,1]]],
        [[[38,21,9,7,4],[30,14,3,7,0]],[[63,31,14,9,3],[33,16,6,2,3]]]):
        assert [list(map(sum,zip(*a))) for a in partition]==bins
    first=list(map(sum,bins))
    second=[72,92]
    two=[sum(b[1:]) for b in bins]
    assert first==[133,180] and two==[65,84]
    assert '53 of 174' in appendix(8) and '17 of 103' in appendix(8)
    assert '39 of 173' in appendix(8) and '31 of 104' in appendix(8)
    assert '102 (37) 102 (37)' in appendix(17) and '71 (26)' in appendix(17)
    assert 53+17==39+31==70 and 70+15==85
    # Unknown overlap of the 70 on-study crossovers. Table S2 control cells,
    # rows Asian, non-Asian and columns Ex19del, L858R.
    mix=[]
    for x in range(71):
        cells=[x,39-x,53-x,x-22]
        sizes=[102,71,72,32]
        if not all(0<=a<=b for a,b in zip(cells,sizes)): continue
        a,b,c,d=[m/n for m,n in zip(cells,sizes)]
        mix.append([x,100*(173*(a-b)+104*(c-d))/277,100*(174*(a-c)+103*(b-d))/277])
    assert len(mix)==18
    # The treatment paths are post-randomization. No adjustment for progression, eligibility or access.
    return dict(abstract_percent=[100*79/279,100*26/277], table_percent=[100*78/279,100*26/277],
                sponsor_recovered_treatment_counts=continued,final_on_drug=[61,13],received_first=first,
                regimen_counts=bins,at_least_two=two,received_second=second,
                second_minus_two=[m-n for m,n in zip(second,two)],
                second_pct_given_first=[100*m/n for m,n in zip(second,first)],
                second_pct_all=[100*m/n for m,n in zip(second,N)],
                switched_first_all=8500/277,switched_first_of_next=8500/180,
                within_trial_only=7000/277,overlap_range=[mix[0][0],mix[-1][0]],
                feasible_allocations=len(mix),
                standardized_ex19_minus_l858r_points=[f(r[1] for r in mix) for f in [min,max]],
                standardized_asian_minus_non_asian_points=[f(r[2] for r in mix) for f in [min,max]],
                cross_by_variant_exploratory=float(stats.fisher_exact([[53,121],[17,86]])[1]),
                cross_by_race_exploratory=float(stats.fisher_exact([[39,134],[31,73]])[1]))


def safety():
    counts=us['participantFlowModule']['periods'][0]['dropWithdraws']
    flow={r['type']:[int(z['numSubjects']) for z in r['reasons'][:2]] for r in counts}
    assert flow['Adverse Event']==[41,52]
    assert 'Adverse event, non-fatal 41 52 9 4' in eu
    assert list(map(sum,zip(*flow.values())))==[218,264]
    assert '50 patients [18%]' in appendix(9) and '50 (18%)' in main(7)
    assert '41 (14,7) 50 (18,1)' in fr(23)
    assert '116 (41,6) 129 (46,6)' in fr(23)
    assert '74 (26,5) 76 (27,4)' in fr(23)
    assert 'primary reason for discontinuation' in protocol(511)
    assert 'day before the first administration of crossover treatment' in protocol(541)
    assert '41.6%' in report(10) and '46.6%' in report(10)
    # Table 2. Parse all eight counts per row. Failure to show a grade can be a footnote.
    txt=main(7).split('number of patients (percent) ',1)[1].split('*',1)[0]
    items=list(re.finditer(r'(?<!\S)(\d+)(?: \((<?\d+)\))?(?=\s|$)',txt))
    assert len(items)%8==0 and len(items)>128
    arr=[]
    for i in range(0,len(items),8):
        label = txt[items[i-1].end() if i else 0:items[i].start()].strip()
        ns = [int(m.group(1)) for m in items[i:i+8]]
        for n,g in zip([279]*4+[277]*4,items[i:i+8]):
            m,k=int(g[1]),g[2]
            if k is None: assert m==0
            elif k=='<1': assert 100*m<n
            else: assert abs(m*100/n-int(k))<=.5,(label,m,n,k)
        diff = [ns[k]-sum(ns[k+1:k+4]) for k in [0,4]]
        arr.append([label,ns,diff])
    gaps = [d for _,_,d in arr if d!=[0,0]]
    assert gaps==[[0,2],[1,0],[0,1],[2,0],[0,4]],gaps
    def rd(x,y):
        a,b=x/279,y/277
        delta=a-b
        half=stats.norm.ppf(.975)*sqrt(a*(1-a)/279+b*(1-b)/277)
        return dict(counts=[x,y],points=100*delta,approx95=[100*(delta-half),100*(delta+half)],
                    unadjusted_fisher=float(stats.fisher_exact([[x,279-x],[y,277-y]])[1]))
    # Exploratory family of every displayed any-grade comparison.
    probs=[rd(v[0],v[4])['unadjusted_fisher'] for name,v,_ in arr]
    adjusted=[0.0]*len(arr)
    last=0.
    for j,k in enumerate(sorted(range(len(arr)),key=probs.__getitem__)):
        last=max(last,min(1.,(len(arr)-j)*probs[k]))
        adjusted[k]=last
    return dict(disposition=flow,withdrawal_in_safety=rd(41,50),withdrawal_in_flow=rd(41,52),
                grade3plus=rd(116,129),serious=rd(74,76),table2_rows=len(arr),
                residuals={name:d for name,v,d in arr if d!=[0,0]},
                any_grade=[[e[0],e[1][0],e[1][4],p,q] for e,p,q in zip(arr,probs,adjusted)])


print(json.dumps(dict(status=records(),compatibility=intervals(),plot=graph(),bounds=sensitivity(),
                      treatment=sequencing(),safety=safety()),indent=2))
