"""Independent checks on IPASS and later public summaries. Only aggregate output.
The PLOS records are reconstructions from figures. The review does not present
them as original patient data. No downloaded code is run.
"""
import json, sys, re
from pathlib import Path
from itertools import product
from xml.etree import ElementTree as ET
from math import ceil, sqrt, log, exp, isclose
import numpy as np
import fitz
from scipy import stats
from scipy.optimize import brentq

ROOT=Path(sys.argv[1])
fitz.TOOLS.mupdf_display_warnings(False)
fitz.TOOLS.mupdf_display_errors(False)


def source(n,name):
    assert n==10
    return ROOT/name


def require(condition, label):
    if not condition:
        raise ValueError("Check failed for " + label)


def pdf(n, name, *pages):
    with fitz.open(source(n, name)) as doc:
        return " ".join(" ".join(doc[p - 1].get_text() for p in pages).split())


def registry(n, name):
    return json.loads(source(n, name).read_text("utf-8-sig"))


def measure(reg, index):
    r = reg["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][index]
    den = r["denoms"][0]["counts"][:2]
    vals = r["classes"][0]["categories"][0]["measurements"][:2]
    require(
        [x["groupId"] for x in den]
        == [x["groupId"] for x in vals]
        == ["OG000", "OG001"],
        r["title"],
    )
    return [int(x["value"]) for x in den], [float(x["value"]) for x in vals]


def table(x, n, y, m):
    """Unadjusted alternatives. No substitution for published adjusted tests."""
    pair = [[x, n - x], [y, m - y]]
    chi = stats.chi2_contingency(pair, correction=False)
    return dict(
        events=[x, y],
        total=[n, m],
        percent=[100 * x / n, 100 * y / m],
        difference_points=100 * (x / n - y / m),
        fisher_p=float(stats.fisher_exact(pair, alternative="two-sided").pvalue),
        pearson_p=float(chi.pvalue),
        smallest_expected=float(chi.expected_freq.min()),
    )


def columns(rows):
    return [sum(c) for c in zip(*rows)]


def mok():
    # NEJM 361 pp. 950–953. Figure 1 participant flow and Figure 2 events.
    assert pdf(10,"article.pdf",18).strip()==""  # Scan with figure, no text layer
    a = "nejm_mok_947sa1.pdf"
    reg = registry(10, "NCT00322452.json")
    denominator = [609, 608]
    screened = reg["protocolSection"]["designModule"]["enrollmentInfo"]["count"]
    require(screened == 1329 == sum(denominator) + 112, "Mok recruitment")
    flow = reg["resultsSection"]["participantFlowModule"]["periods"][0]["milestones"]
    for row, actual in zip(flow, [denominator, [362, 332], [247, 276]]):
        require(
            [int(x["numSubjects"]) for x in row["achievements"]] == actual,
            "Mok registry flow",
        )
    require(columns([[607, 589], [2, 19]]) == denominator, "Mok treated")
    require(columns([[362, 332], [247, 276]]) == denominator, "Mok disposition")
    require(measure(reg, 0) == (denominator, [5.7, 5.8]), "Mok PFS medians")
    for index in (13, 14, 15):
        require(measure(reg, index)[0] == [590, 561], "Mok QoL")
    # Supplementary Table 2. Three reasons for unavailable status inferred
    # from consecutive counts. The first two numbers are differences.
    consent, supplied, typed = 1038, 683, 437
    missing = [sum(denominator) - consent, consent - supplied, supplied - typed]
    require(missing[-1] == 118 + 128, "Mok quality counts")
    tab2 = pdf(10, a, 5, 6)
    require(
        "Eleven patients had multiple mutations" in tab2
        and "118 cytologic" in tab2
        and "128 histologic" in tab2,
        "Mok supplement 2",
    )
    require(140 + 111 + 11 + 10 - 11 == 261, "Mok overlapping types")
    # Table 3. Rows cover each patient once. Columns are complete, partial,
    # stable, progression and not evaluable. Positive, negative, unknown.
    response = {
        "positive": [[3, 91, 27, 10, 1], [1, 60, 52, 14, 2]],
        "negative": [[0, 1, 35, 47, 8], [0, 20, 51, 10, 4]],
        "unknown": [[2, 165, 120, 72, 27], [0, 115, 183, 46, 50]],
    }
    events = {"positive": [97, 111], "negative": [88, 70], "unknown": [268, 316]}
    require(
        columns(events.values()) == [453, 497] and 453 + 497 == 950, "Mok PFS counts"
    )
    require(
        [sum(row) for row in response["positive"]] == [132, 129],
        "Mok mutation positive",
    )
    require(
        [sum(row) for row in response["negative"]] == [91, 85], "Mok mutation negative"
    )
    require([sum(row) for row in response["unknown"]] == [386, 394], "Mok unknown")
    require(sum(missing) == 386 + 394, "Mok missing status")
    totals = [columns([row[k] for row in response.values()]) for k in range(2)]
    require(
        totals == [[5, 257, 182, 129, 36], [1, 195, 286, 70, 56]],
        "Mok response reconciliation",
    )
    # Verify the table transcription against the PDF. Percentages are in parentheses.
    data = (
        pdf(10, a, 7, 8)
        .split("Best Overall Response CR ")[1]
        .split(" Analysis of Objective")[0]
    )
    data = data.replace(" 6 SD ", " SD ")  # printed footer between the PR and SD rows
    counts = list(map(int, re.findall(r"\b\d+\b", re.sub(r"\([^)]*\)", "", data))))
    all_rows = totals + [r for pair in response.values() for r in pair]
    expected = [v for col in zip(*all_rows) for v in col] + [
        sum(r[:k]) for k in (2, 3) for r in all_rows
    ]
    require(counts == expected, "Mok Table 3 extracted cells")
    require(measure(reg, 2) == (denominator, [262, 196]), "Mok registry responses")
    # Safety Table 4 and its pre-specified registry outcomes in registry order.
    safety = [
        (4, 385),
        (5, 29),
        (1, 202),
        (11, 56),
        (30, 411),
        (398, 132),
        (274, 128),
        (74, 260),
        (59, 193),
        (57, 6),
    ]
    s4 = pdf(10, a, 10)
    for i, (x, y) in enumerate(safety, 3):
        require(measure(reg, i) == ([607, 589], [x, y]), "Mok safety registry")
        require(re.search(rf"\b{x} \([^)]*\) {y} \(", s4), "Mok safety PDF")
    raw = [table(x, 607, y, 589)["fisher_p"] for x, y in safety]
    groups = {
        k: table(sum(x[:2]), sum(x), sum(y[:2]), sum(y))
        for k, (x, y) in response.items()
    }
    groups.update(
        all_randomized=table(262, 609, 196, 608), known_pooled=table(95, 223, 81, 214)
    )
    # Different estimands from the same best-response categories. Stable
    # disease (SD) counts in the second endpoint only. Exhaust every completion
    # of the two not-evaluable totals (no assumptions about missingness).
    outcomes={}
    for group,(g,c) in [('randomized',totals),*response.items()]:
        n,m=sum(g),sum(c)
        values={}
        for key,u,v in [('response',sum(g[:2]),sum(c[:2])),
                        ('stable',g[2],c[2]),('disease_control',sum(g[:3]),sum(c[:3])),
                        ('progression_as_best',g[3],c[3])]:
            possible=[100*((u+i)/n-(v+j)/m) for i in range(g[4]+1) for j in range(c[4]+1)]
            values[key]=dict(counts=[u,n,v,m],RD_Newcombe=difference(u,n,v,m),
                             fisher_two_sided=table(u,n,v,m)['fisher_p'],
                             completions=len(possible),extremes=[min(possible),max(possible)])
        assert isclose(values['disease_control']['RD_Newcombe'][0],
                       values['response']['RD_Newcombe'][0]+values['stable']['RD_Newcombe'][0])
        outcomes[group]=values
    assert outcomes['randomized']['response']['extremes'][0]>0
    assert outcomes['randomized']['disease_control']['extremes'][1]<0
    trial_list=registry(10,'trial-counts.json')
    studies=trial_list['studies']
    assert len(studies)==trial_list['totalCount']
    interventional=[p for p in studies if p['protocolSection']['designModule']['studyType']=='INTERVENTIONAL']
    registry_snapshot=dict(total=len(studies),interventional=len(interventional),
                           with_posted_results=sum(bool(p['hasResults']) for p in interventional))
    return dict(
        best_response=outcomes, registry_snapshot=registry_snapshot,
        screened=screened,
        randomized=denominator,
        safety=[607, 589],
        per_protocol=[597, 580],
        quality_of_life=[590, 561],
        status_flow=[1217, consent, supplied, typed],
        missing_by_stage=missing,
        typed_percent=100 * typed / 1217,
        positive_percent_of_typed=100 * 261 / typed,
        pfs_events=events,
        pfs_events_total=950,
        registry_median_pfs_months=[5.7, 5.8],
        response=groups,
        measured_status_response_counts=[95, 81],
        safety_registry_pairs_checked=len(safety),
        largest_safety_fisher_p=max(raw),
        largest_safety_bonferroni_p=min(1, len(safety) * max(raw)),
    )



def intervals(x,n):
    z=stats.norm.ppf(.975)
    p=x/n
    mid=(p+z*z/2/n)/(1+z*z/n)
    hw=z*sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n)
    return float(mid-hw),float(mid+hw)


def difference(x,n,y,m):
    a,b=intervals(x,n)
    c,d=intervals(y,m)
    h=x/n-y/m
    return [100*z for z in [h,h-sqrt((x/n-a)**2+(d-y/m)**2),h+sqrt((b-x/n)**2+(y/m-c)**2)]]


def more():
    # Figure 2 A–D numbers at risk, every four months. Treatment then chemotherapy.
    totals=np.array([[609,363,212,76,24,5,0],[608,412,118,22,3,1,0]])
    by=np.array([[[132,108,71,31,11,3,0],[129,103,37,7,2,1,0]],
                 [[91,21,4,2,1,0,0],[85,58,14,1,0,0,0]],
                 [[386,234,137,43,12,2,0],[394,251,67,14,1,0,0]]])
    assert (by.sum(axis=0)==totals).all()
    # 2015 FDA review. Printed p. 16 continues on p. 17. PDF pp. 17–18.
    final=pdf(10,'fda-stat.pdf',24)
    table7=pdf(10,'fda-stat.pdf',18)
    table8=pdf(10,'fda-stat.pdf',19)
    for section in [pdf(10,'fda-stat.pdf',17,18),final]:
        assert '92 patients' in section and '32 were in the gefitinib arm' in section
        assert '60 in the placebo arm' in section and 'progression at baseline and previous therapy at entry' in section
    assert '97 (73.5%) 111 (86.0%)' in table7 and '0.48 (0.36, 0.64)' in table7
    assert '216 patients' in table8 and '55 (62.5%) 69 (70.4%)' in table8
    assert '261 patients, 186 (71%)' in pdf(10,'fda-stat.pdf',6)
    alpha=stats.norm.ppf(.975)
    def min_d(lower,upper):
        se=(log(upper)-log(lower))/(2*alpha)
        return dict(se=float(se),minimum_events=ceil(4/se**2))
    bound=exp(4*alpha/sqrt(92))
    out={'at_risk_matches':int(totals.size),'events_full_positive':97+111,
         'other_prose_sum':32+60,'central_events':55+69,'positive_scan_availability':table(88,132,98,129),
         'central_fraction_of_261':186/261,'hypothetical_fraction_of_216':186/216,
         'ordinary_Wald_implied':min_d(.36,.64),'ordinary_Wald_widest_rounding':min_d(.355,.645),
         'minimum_upper_over_lower_ratio_92':float(bound),'printed_upper_over_lower_ratio':.64/.36,
         'n_events_normal_approx_80pct':float(4*(alpha+stats.norm.ppf(.80))**2/log(1.2)**2),
         'power_with_944_equal':float(stats.norm.cdf(sqrt(944)*log(1.2)/2-alpha))}
    response=[(94,132,61,129),(1,91,20,85),(167,386,115,394),(95,223,81,214),(262,609,196,608)]
    out['response_RD_points_Newcombe']=[difference(*row)for row in response]
    # Even if every non-evaluable control responded, the lower contrast is positive overall.
    # Use both worst and best allocations and distinguish this from untyped biomarker records.
    missing=[(1,2),(8,4),(27,50),(9,6),(36,56)]
    out['response_bounds_pct']=[[100*(x/n-(y+v)/m),100*((x+u)/n-y/m)]
                                  for (x,n,y,m),(u,v)in zip(response,missing)]
    pos,neg=response[:2]
    def var(row):
        x,n,y,m=row
        return (x/n)*(1-x/n)/n+(y/m)*(1-y/m)/m
    delta=(94/132-61/129)-(1/91-20/85)
    se=sqrt(var(pos)+var(neg))
    out['RD_interaction_points_normal_approx']=[100*float(x)for x in [delta,delta-alpha*se,delta+alpha*se]]
    out['response_fractions_extremes']=[261/1217,(261+780)/1217]
    out['quality_of_life']={}
    reg=registry(10,"NCT00322452.json")
    for h,k in enumerate(['FACT-L','TOI','LCS'],13):
        sizes,events=measure(reg,h)
        x,y=map(int,events)
        assert sizes==[590,561]
        out['quality_of_life'][k]=dict(counts=[x,y],Newcombe_pct=difference(x,590,y,561),
            randomized_extremes_pct=[100*(x/609-(y+47)/608),100*((x+19)/609-y/608)])
    return out,totals


def cox(t,e,x,lo=0.,hi=np.inf):
    # Unadjusted binary Cox model, Efron tied event sets.
    points=np.unique(t[(e==1)&(t>lo)&(t<=hi)])
    risk0=[];risk1=[];d1=0
    for ti in points:
        r=t>=ti
        case=(t==ti)&(e==1)
        d=case.sum()
        u=x[case].sum()
        d1+=u
        r1=x[r].sum()
        r0=r.sum()-r1
        for f in np.arange(d)/d:
            risk1.append(r1-f*u)
            risk0.append(r0-f*(d-u))
    def sums(b):
        p=np.array(risk1)*exp(b)
        p=p/(np.array(risk0)+p)
        return d1-p.sum(),(p*(1-p)).sum()
    beta=brentq(lambda b:sums(b)[0],-6,6)
    se=1/sqrt(sums(beta)[1])
    return [exp(beta),exp(beta-1.95996398454*se),exp(beta+1.95996398454*se)]


def survival(t,e):
    death=np.unique(t[e==1])
    risk=np.array([(t>=v).sum()for v in death])
    count=np.array([((t==v)&(e==1)).sum()for v in death])
    surv=np.r_[1.,np.cumprod(1-count/risk)]
    def estimate(h):
        i=np.searchsorted(death,h,side='right')
        length=np.diff(np.r_[0.,death[:i],h])
        areas=surv[:i+1]*length
        left=np.cumsum(areas[::-1])[::-1][1:]
        n=risk[:i]
        d=count[:i]
        # Greenwood variance of an integrated Kaplan–Meier curve before its final event.
        variance=np.sum(left**2*d/(n*(n-d)))
        return float(surv[i]),float(sum(areas)),float(variance)
    return estimate


def downstream(totals):
    # S1 and S2 data are complete published pseudo-data tables, numbered 003 and 004.
    d1,d2=[np.loadtxt(ROOT/f'gam{i}.txt',skiprows=1,usecols=[1,2,3])for i in [3,4]]
    assert set(d1[:,2])=={1} and set(d2[:,2])=={2}
    code=(ROOT/'gam5.txt').read_text('utf8')
    assert 'factor(dtIPD$arm,labels=c("Carbo","Gefitinib"))' in code
    assert 'coxph(Surv(t,ev)~arm,dtIPD)' in code
    article=ET.parse(ROOT/'gam.xml')
    labels=[' '.join(''.join(x.itertext()).split())for x in article.iter('supplementary-material')]
    assert 'Gefitinib' in labels[2] and 'Carboplatin' in labels[3]
    t,e,arm=np.vstack([d1,d2]).T
    x=arm-1
    assert [len(d2),len(d1)]==[609,608]
    risks=[[int(((x==g)&(t>=k)).sum())for k in range(0,25,4)]for g in [1,0]]
    out={'S1_S2_N_and_events':[[len(d),int(d[:,1].sum())]for d in [d1,d2]],
         'at_risk_code_order_G_C':risks,'original_at_risk_G_C':totals.tolist(),
         'at_risk_absolute_error_by_code':int(abs(totals-np.array(risks)).sum()),
         'at_risk_absolute_error_by_caption':int(abs(totals-np.array(risks)[::-1]).sum()),
         'cox_HR_unadjusted_with_file_code_G_vs_C':cox(t,e,x),
         'cox_HR_unadjusted_if_caption_followed':cox(t,e,1-x),
         'first_six_months':cox(t,e,x,hi=6),'after_six_months':cox(t,e,x,lo=6)}
    g,c=[survival(t[x==i],e[x==i])for i in [1,0]]
    result={}
    for h in [3,4,6,8,9,10,12,15,18]:
        a,b=g(h),c(h)
        v=1.95996398454*sqrt(a[2]+b[2])
        diff=a[1]-b[1]
        result[h]=dict(pfs_G_C=[a[0],b[0]],rmst_G_C_months=[a[1],b[1]],
                       difference_and_nominal_interval_months=[diff,diff-v,diff+v])
    out['restricted_mean_by_month']=result
    out['integrated_crossing']=brentq(lambda h:g(h)[1]-c(h)[1],6,16)
    return out

def area(image,settings,threshold=144,mode="middle",flip=0):
    from scipy.ndimage import label,median_filter
    xl,xr,dy,swap,limits=settings
    xx=np.arange(xl,xr+1)
    y,x=np.ogrid[:image.shape[0],:image.shape[1]]
    mask=np.zeros(image.shape,dtype=bool)
    for a,b,c,d in limits:
        mask |= (x>=a)&(x<b)&(y>=c)&(y<=d)
    labs,_=label((image<threshold)&mask,np.ones((3,3)))
    lengths=np.bincount(labs.ravel())
    binary=(labs>0)&(lengths[labs]>5)
    rows=[]
    for p in xx:
        yy=np.flatnonzero(binary[:,p])
        if not len(yy):
            rows.append(np.nan)
            continue
        outer=int(yy[-1]-yy[0])
        delta=np.diff(yy)
        inner=max([0]+[int(u) for u in delta if u>2])
        rows.append({'inner':inner,'outer':outer,'middle':(outer+inner)/2 if inner else 0}[mode])
    v=np.array(rows)
    v=np.interp(xx,xx[np.isfinite(v)],v[np.isfinite(v)])
    v[0]=0
    gaps=median_filter(v,3)*np.where(xx<swap+flip,-1,1)/dy
    axis=(xx-xl)*24/(xr-xl)
    from scipy.integrate import cumulative_trapezoid
    area=cumulative_trapezoid(gaps,axis,initial=0)
    return axis,gaps,area

A=(222,632,264,324,[(225,318,90,249),(318,339,201,271),(339,446,219,351),(446,502,287,353)])
B=(859,1273,265,0,[(863,951,91,240),(951,989,165,286),(989,1022,189,337),(1022,1123,214,354)])
C=(222,634,261,999,[(227,300,599,836),(300,316,670,836),(316,372,694,856),(372,431,810,859),(431,443,838,859)])
D=(861,1276,263,958,[(865,950,598,758),(950,975,695,781),(975,996,724,814),(996,1090,735,860),(1090,1123,802,861)])


def figure_values(path):
    with fitz.open(path) as doc:
        pix=doc[17].get_pixmap(colorspace=fitz.csGRAY,matrix=fitz.Matrix(2.7,2.7),clip=fitz.Rect(66,69,562,493))
        image=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width)
    assert image.shape==(1146,1340)
    out={}
    for name,panel in zip(['pooled','measured_positive','measured_negative','unknown'],[A,B,C,D]):
        horizons=[3,6,8,10,12] if panel==C else [3,6,8,10,12,15]
        # The signed area between the scanned curves. Axes calibrated from 0–24 and 0–1.
        def point(mode,threshold,flip):
            x,g,d=area(image,panel,threshold,mode,flip)
            v=list(np.interp(horizons,x,d))
            if panel==A:
                i=np.flatnonzero((x>6)&(d>0))[0]
                v.append(x[i-1]-d[i-1]*(x[i]-x[i-1])/(d[i]-d[i-1]))
            return v
        cen=point('middle',144,0)
        vals=np.array([point(m,t,f)for m,t,f in product(['middle','inner','outer'],[90,144,200],[-3,0,3])])
        out[name]=dict(horizons=horizons,columns="area difference by horizon, with pooled crossover month appended only to panel A",
                       middle=cen,smallest=list(vals.min(axis=0)),largest=list(vals.max(axis=0)))
    return out

def documents():
    az=pdf(10,'CSR-D791AC00007.pdf',4,6,7,10,11)
    assert all(s in az for s in ['adjusted for WHO performance status','35% prolongation','not constant over time','HR 2.85','HR 0.48'])
    final=pdf(10,'CSR-D791AC00007A.pdf',4,5,6)
    assert all(s in final for s in ['954 patients had died','0.901','1.002','1.181'])
    ema=pdf(10,'ema.pdf',28,29)
    assert all(x in ema for x in ['0.741','0.743','0.735','0.745','0.737'])
    sx=pdf(10,'cross.pdf',14)
    assert all(x in sx for x in ['9.5 months','6.3 months','186 patients','0.55'])
    # Lanreotide: transcription of FDA PDF p. 141 Table 4 (the indexed text is garbled).
    # Check assignment against the CLARINET registry, not an IPASS control arm.
    cl=registry(10,'clarinet.json')
    assert 'Lanreotide' in cl['protocolSection']['identificationModule']['briefTitle']
    assert len(fitz.open(ROOT/'lanreotide.pdf'))==199
    clcounts=[32,60]
    cln=[101,103]
    assert [round(100*x/n,1)for x,n in zip(clcounts,cln)]==[31.7,58.3]
    # Check denominators and windows for main Table 2 vs supplemental Table 4.
    tr=registry(10,'NCT00322452.json')
    windows=set(r['timeFrame'] for r in tr['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][3:13])
    assert len(windows)==1 and '+1 day' in next(iter(windows)) and '21 days' in next(iter(windows))
    # Each pair below in the order gefitinib, carboplatin/paclitaxel.
    special=[(402,132,398,132),(283,128,274,128),(101,261,74,260),(78,196,59,193),
             (66,412,30,411),(22,387,4,385),(13,61,11,56),(9,202,1,202)]
    rows=[]
    for i,(x,y,v,w) in enumerate(special):
        n,m=(607,589)if i<5 else (599,577)
        a=x/n-y/m
        b=v/607-w/589
        rows.append(dict(table2=[x,n,y,m],S4=[v,607,w,589],differences_points=[100*a,100*b]))
    assert all(u['differences_points'][0]*u['differences_points'][1]>0 for u in rows)
    records=[(609,453,608,497),(597,446,580,489),(609,453,608,497),
             (609,444,608,484),(609,442,608,467)]
    return dict(EMA_PFS_events_by_analysis=[x+y for n,x,m,y in records],
                observed_12_month_contrast_points=24.9-6.7,constant_rate_projection_pct=(1/.74-1)*100,
                final_death_fraction=954/1217,lanreotide_table4=[clcounts,cln],
                matched_safety_terms=['rash','diarrhea','nausea','vomiting','neurotoxicity','neutropenia','anemia','leukopenia'],
                safety_comparisons=rows,fatal_adverse_event_outcome=table(23,607,16,589))

summary,counts=more()
print(json.dumps(dict(article=mok(),checks=summary,reconstruction=downstream(counts),scan=figure_values(ROOT/'article.pdf'),documents=documents()),indent=2,allow_nan=False))
