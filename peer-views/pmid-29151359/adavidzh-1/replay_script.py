"""Check FLAURA's printed interval rule against its results and reconcile response definitions.
Usage: python -I audit.py soria18
Only published aggregates are used. No access to the treatment records is assumed.
"""
import json
from math import ceil, exp, log, sqrt
from pathlib import Path
import re
import sys

import fitz
from bs4 import BeautifulSoup
import numpy as np
from scipy import optimize, special, stats

root = Path(sys.argv[1])


def page(name, number):
    with fitz.open(root/name) as doc:
        return " ".join(doc[number-1].get_text().split()).replace("ﬁ", "fi").replace("ﬂ", "fl")


def main(n):
    return page("article.pdf", n)


def supp(n):
    return page("nejmoa1713137_appendix.pdf", n)


def plan(n):
    return page("NCT02296125-SAP_001.pdf", n)


def de(n):
    return page("german.pdf", n)


def csr(n):
    return page("D5160C00007-CSR-synopsis.pdf", n)


def counts(text, left, right, n):
    part = text.split(left, 1)[1].split(right, 1)[0]
    vals = list(map(int, re.findall(r"\b\d+\b", re.sub(r"\([^)]*\)", "", part))))
    assert len(vals) == n, (left, vals)
    return vals


def interval(h, low, high):
    """If the stated lower limit is used, the two log distances have fixed product."""
    a = log(h/low)
    b = log(high/h)
    q = 1.96**2
    # Allow every independently rounded input to vary by 0.005.
    max_a = log((h+.005)/(low-.005))
    max_b = log((high+.005)/(h-.005))
    assert max_a*max_b < q
    # Construct one compatible value of h inside its reporting bin.
    center = sqrt(low*high)
    assert abs(center-h) < .005
    return dict(reported=[h, low, high], log_distance_product=a*b,
                required=q, conservative_product_ceiling=max_a*max_b,
                illustrative_V=q/a**2, upper_as_written=h*exp(q/a),
                conservative_upper_floor=(h-.005)*exp(q/max_a),
                upper_with_division=h**2/low, compatible_center=center,
                compatible_V=(1.96/log(center/low))**2)


def loglik(n, x, p):
    return float(np.sum(special.xlogy(x, p)+special.xlogy(n-x, 1-p)))


def fit(x, y, a=279, b=277):
    """Unstratified model, likelihood ratio test and profile likelihood interval."""
    n = np.array([a,b])
    hits = np.array([x,y])
    full = loglik(n,hits,hits/n)
    ratio = x*(b-y)/(y*(a-x))
    def dev(beta):
        def prob(intercept):
            return special.expit([intercept+beta,intercept])
        intercept = optimize.brentq(lambda t: n@prob(t)-sum(hits), -50,50)
        return 2*(full-loglik(n,hits,prob(intercept)))
    def target(beta):
        return dev(beta)-stats.chi2.ppf(.95,1)
    ci = [exp(optimize.brentq(target,t,log(ratio))) for t in [-12,12]]
    return dict(arms=[int(x),a,int(y),b], percentages=(100*hits/n).tolist(),
                crude_OR=float(ratio), profile95=ci, LR_p=float(stats.chi2.sf(dev(0),1)),
                difference_pp=float(100*(x/a-y/b)),
                Fisher_p=float(stats.fisher_exact([[x,a-x],[y,b-y]]).pvalue))


def interactive(x=40,y=54):
    # Test adding a treatment by prior CNS status interaction in a logistic model.
    hits=np.array([x,y,183,156])
    n=np.array([53,63,226,214])
    X=np.array([[1,1,1],[1,0,1],[1,1,0],[1,0,0]])
    result=optimize.root(lambda b:X.T@(hits-n*special.expit(X@b)),[1.,0.,0.])
    assert result.success and max(abs(result.fun)) < 1e-6
    G=2*(loglik(n,hits,hits/n)-loglik(n,hits,special.expit(X@result.x)))
    return float(stats.chi2.sf(G,1))


def recover(x,n):
    # Registry rates are printed to one decimal percentage point.
    c=[i for i in range(n+1) if abs(100*i/n-float(x)) < .05]
    assert len(c)==1
    return c[0]


def eventcheck():
    # The two fractions in plan section 4.3.8.1 were also read on rendered pages.
    assert "1.96/√V], exp[U/V + 1.96√V]" in supp(10)
    assert plan(45).count("1.96") == 2
    assert page("nejmoa1713137_protocol.pdf",465).count("1.96") == 2
    assert "0.46 (95% CI, 0.37–0.57)" in main(6)
    assert "0.46 [95% CI: 0.37, 0.57]" in csr(12)
    assert "0.45 [95% CI 0.36 to 0.57]" in supp(14)
    assert "0.63 [95% CI: 0.45, 0.88]" in csr(13)
    # Table S4 rows, ordered by arm within CNS history present and absent.
    t=supp(26)
    totals=counts(t,"Total number of progression events","Number of patients",4)
    died=counts(t,"progression due to death*","Number of patients",4)
    cns=counts(t,"Number of patients with CNS progression*","Progression in CNS only",4)
    other=counts(t,"Number of patients with non-CNS progression only*", "zzz",4)
    assert np.array_equal(np.add(np.add(died,cns),other),totals)
    events=[sum(totals[j::2]) for j in (0,1)]
    assert events==[136,206] and sum(events)==342
    # Figure 1A–C, months 0 through 27 by 3. Replace the embedded month labels.
    rows=[]
    for i in [1,2,3]:
        r=main(6).split("No. at Risk Osimertinib Standard EGFR-TKI ")[i].split(" Osimertinib")[0]
        vals=list(map(int,r.split()))
        assert vals[10::3][:3]==[15,18,21]
        vals=[v for k,v in enumerate(vals) if k not in [10,13,16]]
        assert len(vals)==20
        rows.append(np.array(vals).reshape(-1,2))
    assert np.array_equal(rows[0],rows[1]+rows[2])
    s=rows[0][4]
    assert list(s)==[178,107] and "30.4375 days" in plan(40)
    assert "68,2" in page("french.pdf",18) and "42,3" in page("french.pdf",18)
    assert "137 (49,1) 198 (71,5)" in page("french.pdf",18)
    # At a common landmark after removals, r remaining, d events, S >= r/(r+d).
    # Worst case for survival is achieved by censoring all other removals first.
    required=ceil(int(s[1])*(1/.4235-1))
    assert required==146
    max_control=277-required
    z=stats.norm.isf(.05/4)
    boundary=4*stats.norm.sf(z/sqrt(141/318))
    assert round(boundary,4)==.0015 and "0.0068" in csr(13)
    def power(d):
        effect=abs(log(.71))*sqrt(d/4)
        return float(stats.norm.sf(stats.norm.isf(.025)-effect)+stats.norm.cdf(-stats.norm.isf(.025)-effect))
    return dict(investigator=interval(.46,.37,.57), central=interval(.45,.36,.57),
                interim_survival=interval(.63,.45,.88), interim_alpha_example=float(boundary),
                interim_deaths=[58,83], interim_P=.0068,
                investigator_events=events, death_component=died, CNS_component=cns,
                non_CNS_only=other, primary_median_gap_months=round(18.9-10.2,1),
                central_gap_months=17.7-9.7, risk_pairs=rows[0].tolist(),
                month12_control_min_events=required, month12_control_max_event_free=max_control,
                month12_osimertinib_min_event_free=int(s[0]),
                worst_gap_pp=100*(int(s[0])/279-max_control/277),
                planning_power_359=power(359), planning_power_342=power(342))


def responses():
    t=main(8)
    labels=["Complete ","Partial ","Stable disease for ≥6 wk ","Progression ","Death ",
            "Could not be evaluated ","Objective response rate"]
    body=t.split("Type of response")[1]
    r=[counts(body,x,y,2) for x,y in zip(labels,labels[1:])]
    assert r==[[7,4],[216,206],[47,46],[3,14],[0,5],[6,7]]
    st=supp(27).split("Type of response*")[1]
    items=["Complete response ","Partial response ","Stable disease ≥6 weeks ",
           "Progression ","Not evaluable ","Osimertinib"]
    rs=[counts(st,u,v,4) for u,v in zip(items,items[1:])]
    assert np.array_equal(np.sum(rs,axis=0),[53,63,226,214])
    merged=[[sum(line[::2]),sum(line[1::2])] for line in rs]
    assert merged==r[:4]+r[5:] and "confirmation of response was not required" in st
    assert "do not require confirmation" in plan(32)
    assert "SD = at least one SD assessment" in plan(85)
    assert "stratified by race" in supp(12)
    assert "106 of 223" in main(7) and "158 of 210" in main(7)
    nprog=counts(st,"subsequently progressed or died ","CI,",4)
    assert [sum(nprog[::2]),sum(nprog[1::2])]==[106,158]
    assert "223 210" in page("french.pdf",20) and "271 256" in page("french.pdf",20)
    for p,row in [(119,"223 (79,9) 277 210"),(120,"218 (78,1) 277 195"),
                  (122,"271 (97,1) 277 256"),(123,"270 (96,8) 277 256")]:
        assert "FLAURA 279 "+row in de(p)
    dk=page("D5160C00007-FLAURA-Danish-assessment.pdf",92)
    assert all(x in dk for x in ("1.28","0.2335","214 (76.7%)","191 (69.0%)","0.2421"))
    assert "0.0025" in csr(13) and "−6.80%" in csr(13)
    assert "as- sessed by the investigator" in main(5)
    # Match independently posted results at one-decimal precision.
    us=json.loads((root/"NCT02296125.json").read_text(encoding="utf8"))
    eu=" ".join(BeautifulSoup((root/"2014-002694-11-results.html").read_bytes(),"html.parser").stripped_strings)
    out=us["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    def val(i,j=0):
        return [s["value"] for s in out[i]["classes"][j]["categories"][0]["measurements"][:2]]
    assert val(1,1)==["68.2","42.3"]
    assert "at least 1 visit" in out[2]["description"] and "at least 1 visit" in eu
    assert all(s in eu for s in ("76.7","69.0","97.1","92.4","P-value = 0.036","P-value = 0.011"))
    resp,dcr=[[recover(c,n) for c,n in zip(val(i),(279,277))] for i in [2,4]]
    assert resp==[214,191] and dcr==[271,256]
    reg=[out[i]["analyses"][0] for i in (2,4,5)]
    assert [m["pValue"] for m in reg]==["0.036","0.0110","0.0025"]
    goal=[sum(pair) for pair in zip(*merged[:2])]
    control=[sum(pair) for pair in zip(*merged[:3])]
    assert goal==[223,210] and control==[270,256]
    # Danish submission Table 17 and Japanese submission Table 21 are images.
    # Read their cells manually. The first pair is one visit, the second confirmed.
    assert [7+216,4+206]==goal and [6+208,3+188]==resp
    assert [0+218,3+192]==[218,195]
    jp=[218,195]
    assert np.allclose(np.round(100*np.array([106,158])/jp,1),[48.6,81.0])
    confirm=fit(*resp)
    changes=[(i,j,fit(214+i,191+j)["LR_p"]) for i,j in [(-1,0),(0,1)]]
    # EMA/396618/2018 p.55 Table 24. Response table rendered as an image.
    # "Progression" is a subtotal. RECIST progression and death are nested.
    ema="EMA-2018-II-0019.pdf"
    assert "Table 24" in page(ema,55) and "64.4%" in page(ema,56)
    assert "183 (81.0%)" in page(ema,68) and "54 (85.7%)" in page(ema,69)
    assert r[3]==[3+0,9+5] and r[4]==[0,5]
    assert 214+55+4+6==279 and 191+65+9+5+7==277
    assert "Confirmed responses" in page("FDA-208065-s008-label.pdf",19)
    at=page("Austrian-assessment.pdf",20)
    assert "14 (5) 5 (2) 7 (3)" in at and "n=63; 88 (75–93)" in at
    assert not any(87.5 <= 100*j/63 < 88.5 for j in range(64))
    uk=page("NICE-TA654-committee-5.pdf",282)
    assert all(z in uk for z in ("143 (64)","78 (37)","271 (97)","255 (92)"))
    assert all(not any(abs(100*i/n-p)<.05 for i in range(n+1))
               for p,n in [(64.4,223),(37.3,210)])
    # Marginal counts imply at least |a-b| different binary labels.
    # This uses the same two arms for both readers. No claim of simultaneous scans.
    assert "Table 21" in page(ema,51) and "Table 22" in page(ema,52)
    new_lesion=[[52,103],[21,39]]
    discordance=sum(abs(x-y) for x,y in zip(*new_lesion))
    assert discordance==95
    return dict(EMA_breakdown=[[3,0],[9,5]],EMA_new_lesions_at_progression=new_lesion,
                label_difference_floor=discordance, UK_disease_control=fit(271,255),
                UK_continued_response_literal_percent=[100*143/223,100*78/210],
                product_of_rounded_percent=[round(.64*223),round(.37*210)],
                EMA_duration_KM_percent=[64.4,37.3],
                Austria_CNS_percent=[100*54/63,88],
                Table2_totals=np.sum(r,axis=0).tolist(),
                S5_totals=np.sum(merged,axis=0).tolist(),
                investigator_visit=fit(*goal), confirmed_visit=confirm,
                confirmed_regression_reported=[1.51,.036], confirmed_flip_sensitivity=changes,
                central_visit=fit(*jp), DCR_from_paper_rows=fit(*control),
                DCR_from_investigator_filing=fit(*dcr),
                DCR_if_same_response_rule_min_stable=[dcr[i]-goal[i] for i in (0,1)],
                paper_duration_events_percent=[100*106/223,100*158/210],
                Japanese_filing_percent=[100*106/218,100*158/195],
                depth_adjusted_difference=[reg[2][k] for k in ("paramValue","ciLowerLimit","ciUpperLimit","pValue")],
                known_CNS=fit(40,54,53,63), other_CNS=fit(183,156,226,214),
                exploratory_interaction_P=[interactive(),interactive(41,54),interactive(40,53)])


def flow():
    s=supp(23)
    codes=["EGFR mutation detected* ","Exon 19 deletion ","L858R ","EGFR mutation not detected ",
           "Invalid ","No sample† ","EGFR,"]
    overall=[counts(s,l,r,4) for l,r in zip(codes,codes[1:])]
    assert all(row[0]==sum(row[1:]) for row in overall)
    assert np.array_equal(np.sum([overall[i] for i in [0,3,4,5]],axis=0),[994,438,289,267])
    assert "not treatment-naïve" in supp(14)
    us=json.loads((root/"NCT02296125.json").read_text(encoding="utf8"))
    flow=us["resultsSection"]["participantFlowModule"]
    ms=flow["periods"][0]["milestones"][0]
    n=[int(r["numSubjects"]) for r in ms["achievements"]]
    assert n==[279,277,71,65] and "19 participants" in ms["comment"]
    assert "183 participant received gefitinib and 93" in ms["achievements"][1]["comment"]
    assert "Gefitinib NA 183 (66) Erlotinib NA 94" in main(5)
    unique=sum(n)-12-7
    field=us["protocolSection"]["designModule"]["enrollmentInfo"]["count"]
    assert unique==673 and str(unique) in flow["recruitmentDetails"] and field==674
    # 5th grade is absent from the main table's column headings.
    assert "83 (30) 6 (2) 271 (98) 22 (8) 125 (45) 103 (37) 11 (4)" in main(10)
    assert "34.1%" in csr(14) and "44.8%" in csr(14)
    assert [83+6+6,103+11+10]==[recover(34.1,279),recover(44.8,277)]
    return dict(test_result_counts=[sum(overall[i][2:]) for i in [0,3,4,5]],
                flow_and_registry_field=[unique,field], drug_counts_total=[183+93,183+94],
                any_grade_3_or_higher=fit(95,124), serious=fit(60,70),
                QT_group=fit(29,13))


print(json.dumps(dict(primary=eventcheck(),secondary=responses(),population=flow()),indent=2))
