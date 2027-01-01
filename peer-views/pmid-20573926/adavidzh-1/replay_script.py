"""NEJ002. Rebuild the tables, test both readings of the safety header and follow reuse.
See README for manually read cells. No individual clinical data are used.
"""
import json
from itertools import product, accumulate
from math import sqrt, comb, ceil, floor, prod, isclose, log
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

from bs4 import BeautifulSoup
import fitz
from scipy import stats

root = Path(sys.argv[1])
supp = fitz.open(root/"nejm_maemondo_2380sa1.pdf")


def text(doc, *pages):
    return " ".join(" ".join(doc[p-1].get_text() for p in pages).split())


def fisher(g,c,ng=114,nc=113):
    return float(stats.fisher_exact([[g,ng-g],[c,nc-c]]).pvalue)


def omnibus(left, right):
    # Two-sided conditional test of the full response table.
    t = [a+b for a,b in zip(left,right)]
    observed = prod(comb(n,a) for n,a in zip(t,left))
    denom = comb(sum(t), sum(left))
    tail = total = number = 0
    rows = [[comb(n,i) for i in range(n+1)] for n in sorted(t)]
    for v in product(*(range(len(col)) for col in rows[:-1])):
        k = sum(left)-sum(v)
        if 0 <= k < len(rows[-1]):
            w = rows[-1][k]*prod(r[j] for r,j in zip(rows,v))
            number += 1
            total += w
            if w <= observed:
                tail += w
    assert total == denom
    return dict(tables=number,exact=tail/denom)


def grade_test(x,y):
    # Pooled midranks with ties. The variance is the sampling variance
    # of a rank sum without replacement. Continuity adjustment in rank units.
    assert len(x)==len(y) and min(x+y)>=0
    n,m = sum(x), sum(y)
    pooled = [i+j for i,j in zip(x,y)]
    rank = [end-(size-1)/2 for end,size in zip(accumulate(pooled),pooled)]
    center = (n+m+1)/2
    ss = sum(size*(r-center)**2 for size,r in zip(pooled,rank))
    sd = sqrt(n*m*ss/((n+m)*(n+m-1)))
    d = sum(i*(r-center) for i,r in zip(x,rank))
    z = max(0,abs(d)-.5)/sd if sd else 0
    return dict(t226=float(2*stats.t.sf(z,n+m-1)),normal=float(2*stats.norm.sf(z)),
                no_continuity=float(2*stats.t.sf(abs(d)/sd,n+m-1)) if sd else 1.,
                P_higher_plus_half_ties=d/(n*m)+.5)


def match(p,token):
    if token.startswith("<"):
        return p<float(token[1:])
    return abs(p-float(token))<.5*10**(-len(token.split(".")[1]))


t = text(supp,4,5).split("P value ",1)[1].split("*Grade of")[0].replace("**","")
pattern = re.compile(r"([A-Za-z:/ ]+?) +(\d+ \d+ \d+ \d+) (\d+\.\d+)% (\d+ \d+ \d+ \d+) (\d+\.\d+)% (<?\d+\.\d+)")
events = {}
for name,aa,ga,bb,gb,p in pattern.findall(t):
    label = name.strip()
    x,y = [list(map(int,v.split())) for v in (aa,bb)]
    a,b = sum(x[2:]),sum(y[2:])
    assert f"{100*a/114:.1f}"==ga and f"{100*b/113:.1f}"==gb
    fx,fy = [114-sum(x)]+x,[113-sum(y)]+y
    allgrades = grade_test(fx,fy)
    onlysevere = grade_test([114-a,a],[113-b,b])
    # Keep grades 3 and 4 as separate scores, collapse grades 0-2.
    collapsed = grade_test([114-a]+x[2:],[113-b]+y[2:])
    row = dict(grades_gefitinib=fx,grades_chemo=fy,printed_supplement=p,
               any_grade=[sum(x),sum(y)],severe=[a,b],percent=[float(ga),float(gb)],
               all_grades=allgrades,threshold_rank=onlysevere["t226"],
               distinguish_grades_three_four_only=collapsed["t226"],
               severe_fisher=fisher(a,b),any_grade_fisher=fisher(sum(x),sum(y)),
               any_grade_point_difference=100*(sum(x)/114-sum(y)/113),
               severe_point_difference=100*(a/114-b/113))
    if label in ("Pneumonitis","Any toxicity"):
        # One fatality is grouped with grade 4 in print. Also separate it.
        row["death_separate"] = grade_test(fx[:-1]+[fx[-1]-1,1],fy+[0])["t226"]
    events[label]=row

assert len(events)==39
assert events["Convulsion"]["severe"]==[0,1]
assert events["Cerebral infarction"]["severe"]==[1,0]
assert events["Bowel obstruction"]["severe"]==[0,1]
assert all(events[k]["grades_gefitinib"][4]+events[k]["grades_chemo"][4]==1
           for k in ("Cerebral infarction","Convulsion","Bowel obstruction"))
# Table 3, p. 2387. Counts grade 3 or higher and printed P in row order.
main = {
    "Diarrhea": (1,0,"<0.001"), "Appetite loss": (6,7,"<0.001"),
    "Fatigue": (3,1,"0.002"), "Rash": (6,3,"<0.001"),
    "Neuropathy: sensory": (0,7,"<0.001"), "Arthralgia": (1,8,"<0.001"),
    "Pneumonitis": (3,0,"0.02"), "AST/ALT elevation": (30,1,"<0.001"),
    "Neutropenia": (1,74,"<0.001"), "Anemia": (0,6,"<0.001"),
    "Thrombocytopenia": (0,4,"<0.001"), "Any toxicity": (47,81,"<0.001")
}
for k,(a,b,p) in main.items():
    assert events[k]["severe"]==[a,b]
    events[k]["printed_main"]=p

def score(names, key):
    cases = [events[k] for k in names]
    def count(value):
        return sum(match(value(r),r[key]) for r in cases)
    return dict(rows=len(cases),
                all_grade_t=count(lambda r:r["all_grades"]["t226"]),
                all_grade_normal=count(lambda r:r["all_grades"]["normal"]),
                all_grade_t_without_continuity=count(lambda r:r["all_grades"]["no_continuity"]),
                severe_only_t=count(lambda r:r["threshold_rank"]),
                collapse_low_grades_t=count(lambda r:r["distinguish_grades_three_four_only"]),
                severe_fisher=count(lambda r:r["severe_fisher"]),
                any_grade_fisher=count(lambda r:r["any_grade_fisher"]),
                same_side_of_point05_severe=sum((r["severe_fisher"]<.05)==(float(r[key].strip("<"))<.05) for r in cases),
                printed_below_point05=sum(float(r[key].strip("<"))<.05 for r in cases),
                severe_exact_below_point05=sum(r["severe_fisher"]<.05 for r in cases),
                severe_no_events=sum(sum(r["severe"])==0 for r in cases),
                severe_no_events_printed_below_point05=sum(sum(r["severe"])==0 and float(r[key].strip("<"))<.05 for r in cases),
                opposite_observed_proportions=[k for k in names if events[k]["any_grade_point_difference"]*events[k]["severe_point_difference"]<0])


def holm(keys):
    keys = sorted([k for k in keys if k!="Any toxicity"],key=lambda k:events[k]["severe_fisher"])
    adj = list(accumulate([min(1,(len(keys)-i)*events[k]["severe_fisher"]) for i,k in enumerate(keys)],max))
    return {k:p for k,p in zip(keys,adj) if p<.05}


safety = dict(main=score(main,"printed_main"),supplement=score(events,"printed_supplement"),
              separate_endpoints_holm_11=holm(main),separate_endpoints_holm_38=holm(events),rows=events)
assert safety["supplement"]["all_grade_t"]==39

# Table 2. The five mutually exclusive rows do not include the printed subtotal.
g = [5,79,18,11,1]
c = [0,35,56,16,7]
assert sum(g)==sum(c)==114 and sum(g[:2])==84 and sum(c[:2])==35
response = dict(exclusive_rows=[g,c],all_categories=omnibus(g,c),
                fisher_individual=[fisher(v,w,114,114) for v,w in zip(g,c)],
                overall=fisher(84,35,114,114), difference=49/114,
                worst_counts=[84,115,43,115],worst_p=fisher(84,43,115,115),
                worst_difference=41/115)
assert response["overall"]<response["worst_p"]<.001
# 84 = 48/58 and 33/49 as reported percentages, plus three among the other seven.
assert [i for i in range(59) if round(100*i/58,1)==82.8]==[48]
assert [i for i in range(50) if round(100*i/49,1)==67.3]==[33]
response["marker_counts"]=[48,33,84-48-33]

def exact_rank(r):
    # Conditional, two-sided absolute deviation of the rank sum under
    # permutation of treatment labels. Use doubled centered midranks.
    x,y = r["grades_gefitinib"],r["grades_chemo"]
    pooled = [g+c for g,c in zip(x,y)]
    scores = [2*v-size-sum(pooled) for v,size in zip(accumulate(pooled),pooled)]
    limit = abs(sum(a*b for a,b in zip(x,scores)))
    numerator = denominator = 0
    for v in product(*(range(n+1) for n in pooled[1:])):
        z = (sum(x)-sum(v),)+v
        if 0<=z[0]<=pooled[0]:
            w = prod(comb(a,j) for a,j in zip(pooled,z))
            denominator += w
            if abs(sum(a*b for a,b in zip(z,scores)))>=limit:
                numerator += w
    assert denominator==comb(sum(pooled),sum(x))
    return numerator/denominator


for label in ("Fatigue","Appetite loss","Pneumonitis","Diarrhea"):
    events[label]["all_grade_exact_rank"]=exact_rank(events[label])


def parsehtml(file):
    return BeautifulSoup((root/file).read_bytes(),"html.parser")


def flat(node):
    return " ".join(node.stripped_strings)


reg = flat(parsehtml("UMIN-C000000376-entry.html"))
history = flat(parsehtml("UMIN-C000000376-history.html"))
assert all(k in reg for k in ["Target sample size 320", "Progression-free survival", "Quality of Life", "PS (ECOG) 0 or 1"])
assert "Insert 2006/03/28" in history and "2008/12/31" in history
assert "n=194" in text(supp,6)
assert "PS 0 or 1" in text(supp,2)
# Event design check under equal allocation and exponential survival, no interim penalty.
hr0 = 6.7/9.7
events_needed = 4*((stats.norm.ppf(.975)+stats.norm.ppf(.8))/log(hr0))**2
flow = dict(planned=320,planned_events=230,approx_events=float(events_needed),
            interim_trigger=200,interim_curve=194,randomized=[115,115],eligible=[114,114],
            performance_status_two=[1,2],safety=[114,113],progression=[114,110],early_switches=[3,11],
            crossover_first_report=[52/77,106/112],second_line_response_counts=[15,62],
            continued_first_line=37,
            interim_medians=[10.4,5.5], interim_ratio=.36)
# Original and updated estimates read in Inoue Table 1 p. 55. Same published denominators.
def bounds(n,E,pc):
    # e by month 12, E observed eventual events. Move all n-E censors
    # before or after the first e events. Use closed percentage rounding endpoints.
    # 1 - e/E <= S(t) <= 1 - e/n. Thus E-e patients are known later events.
    low_e = ceil(E*(100-pc-.05)/100-1e-10)
    high_e = min(E,floor(n*(100-pc+.05)/100+1e-10))
    assert 0<=low_e<=high_e<=E<=n
    return dict(included=n,events=E,capacity_for_censoring=n-E,
                one_year_percent=pc,events_at_one_year_bounds=[low_e,high_e],
                possible_event_free_counts_all_115=[E-high_e,115-low_e])


def survival(year, eg, ec, pg, pc, deaths, os_medians):
    a,b = bounds(114,eg,pg),bounds(110,ec,pc)
    return dict(cutoff=year, gefitinib=a, chemotherapy=b,
                smallest_gap_per_115=a["possible_event_free_counts_all_115"][0]-b["possible_event_free_counts_all_115"][1],
                early_chemo_switches_beyond_capacity=11-(110-ec),
                os_deaths=deaths, os_medians=os_medians, os_median_gap=round(os_medians[0]-os_medians[1],1))


original=survival(2009,87,100,42.1,3.2,[39,43],[30.5,23.6])
update=survival(2010,98,101,43.8,4.2,[69,69],[27.7,26.6])
flow["same_censor_rule_hypothetical"]=bounds(110,99,3.2)
flow["minimum_continuers_with_event_if_same_cutoff"]=37-(114-87)
flow["past_event_if_three_other_censors"]=37-(114-87-3)
flow["quality_of_life"]=[72,76]
# If only 21 were event-free at one year, all 27 censors would
# already be out. No later censor could break telescoping survival.
ratio_bounds = [21*8.35/42.15,21*8.45/42.05]
assert ceil(ratio_bounds[0])>floor(ratio_bounds[1])
original["two_year_integer_check_if_only_21"]=ratio_bounds
original["sharpened_one_year_lower_count"]=22
xml = ET.parse(root/"uncommon.xml")
body = " ".join("".join(xml.getroot().itertext()).split())
assert "excluded from the PFS analysis" in body and "both were treated with gefitinib" in body
qol = " ".join(" ".join(v.itertext()) for v in ET.parse(root/"abstract-22581822.xml").iter("AbstractText"))
assert "148 patients" in qol and "72 in the gefitinib" in qol
# Set the source arm order explicitly in all secondary publications.
eviq = parsehtml("eviq.html")
assert "SUPERSEDED" in flat(eviq.title)
tab = next(t for t in eviq.find_all("table") if "Pneumonitis" in flat(t) and "0.002" in flat(t))
assert flat(tab.find("u"))==">" and "P Value for Grade" in flat(tab.thead)
rows = [[re.sub(r"\s+","",flat(td)) for td in tr.find_all(["td","th"])] for tr in tab.find_all("tr")[2:]]
assert len(rows)==12
labels = ["Diarrhoea","AppetiteLoss","Fatigue","Rash","Neuropathy(sensory)","Arthralgia",
          "Pneumonitis","AminotransferaseElevation","Neutropaenia","Anaemia","Thrombocytopaenia","Any"]
assert [r[0] for r in rows]==labels
for r,k in zip(rows,main):
    assert list(map(int,r[1:3]+r[4:6]))==events[k]["grades_gefitinib"][3:]+events[k]["grades_chemo"][3:]
    assert [int(q.split("(")[0]) for q in [r[3],r[6]]]==events[k]["severe"]
    assert r[7]==main[k][2]

# GReFO recommendation 9, p. 16. Direct readings in printed order of Table 6.
it_order=[3,0,1,2,5,6,7,8,9,10,4,11]
it_g=[5.3,.9,5.3,2.6,.9,2.6,26.3,.9,0,0,0,41.2]
it_c=[2.7,0,6.2,.9,7.1,0,.9,65.5,5.3,3.5,6.2,71.7]
it_p=["<0.001","<0.001","<0.001","0.002","<0.001","0.02"]+["<0.001"]*6
for j,i in enumerate(it_order):
    k=list(main)[i]
    assert events[k]["percent"]==[it_g[j],it_c[j]] and main[k][2]==it_p[j]
# Rows are time points, columns are treatment arms.
pfs = [[42.1,3.2],[8.4,0.0]]
italy = [[42.1,8.4],[3.2,0.0]]
assert [list(k) for k in zip(*pfs)]==italy
reuse = dict(eviq_matches=len(rows),italy_matches=len(it_p),pfs_original=pfs,pfs_italy=italy,
             one_two_year_gaps=[[round(a-b,1) for a,b in data] for data in (pfs,italy)])
print(json.dumps(dict(flow=flow,treatment_response=response,original=original,
                      updated=update,safety=safety,downstream=reuse),indent=2,sort_keys=True))
