"""Check Paez Tables S1-S3, reference groups, note 20 and published reuse.
Only aggregate counts are emitted. Requires the filenames listed in README.
"""
import sys
import json
import re
from collections import Counter
from math import comb, isclose
from pathlib import Path
from xml.etree import ElementTree as ET

import fitz
from scipy import stats

root = Path(sys.argv[1])
article = fitz.open(root / "article.pdf")
supp = fitz.open(root / "1099314s.pdf")


def page(pdf, number):
    return " ".join(pdf[number-1].get_text().split()).replace("ﬁ", "fi").replace("ﬂ", "fl")


def comparison(x, n, y, m):
    """Count positive, total, positive, total. Also check Fisher by integer weights."""
    t = [[x, n-x], [y, m-y]]
    positive = x+y
    weights = {i: comb(n, i)*comb(m, positive-i)
               for i in range(max(0, positive-m), min(n, positive)+1)}
    total = comb(n+m, positive)
    assert sum(weights.values()) == total
    tail = sum(w for w in weights.values() if w <= weights[x])
    assert isclose(tail/total, stats.fisher_exact(t)[1], rel_tol=1e-10, abs_tol=0)
    pearson = stats.chi2_contingency(t, correction=False)
    return dict(counts=[x,n,y,m], difference=x/n-y/m, pearson=float(pearson.pvalue),
                min_expected=float(pearson.expected_freq.min()),
                exact=tail/total, equally_or_less_likely=tail, allocations=total,
                upper=sum(w for i,w in weights.items() if i>=x)/total)


def fixed(x, n, p):
    chi = (x-n*p)**2/(n*p*(1-p))
    return dict(x=x, n=n, p=p, chi2=chi, pearson=float(stats.chi2.sf(chi,1)),
                exact=float(stats.binomtest(x,n,p).pvalue))


def stratify(observed, keep_both):
    # S2 positives by sex and 4 origin x histology strata.
    # Keep the published total of 45 women, 14 in 41 Japanese adenocarcinomas.
    # Allocate the other 31 subject to the positive counts. Under the null of
    # exchangeable sex labels within each stratum, the female-positive total is
    # hypergeom(41,14,14) + hypergeom(17,u,1) + hypergeom(29,v,1) + 0.
    # With 9 positives, 8 already in stratum 1, require at least one feasible
    # assignment of one female and one male positive to strata 2 and 3.
    tails = {}
    for u in range(int(keep_both),18):
        for v in range(int(keep_both),30):
            if not 0 <= 31-u-v <= 32:
                continue
            if not keep_both and not ((u>0 and v<29) or (v>0 and u<17)):
                continue
            w = [comb(14,i)*comb(27,14-i) for i in range(15)]
            y = [(17-u)*(29-v),u*(29-v)+(17-u)*v,u*v]
            num = sum(a*b for i,a in enumerate(w) for j,b in enumerate(y) if i+j>=observed)
            den = comb(41,14)*17*29
            assert sum(w)*sum(y) == den
            tails[(u,v,31-u-v)] = num/den
    return dict(feasible=len(tails),round_to_point009=sum(round(x,3)==.009 for x in tails.values()),
                minimum=min(tails.values()),maximum=max(tails.values()),
                at_min=min(tails,key=tails.get),at_max=max(tails,key=tails.get))


text = " ".join(page(article,i) for i in [2,3,4]).replace("- ", "")
assert all(part in text for part in ("9/45","7/74","14/41","32%","8/14","0.0027","10.4%","0.025"))
screen = " ".join(page(supp,i) for i in range(6,11))
keys = re.findall(r"\b(\S{1,22})\s+([A-Z]{2}_\d+)(?:\.\d+)?\s+(\S{1,8})",screen)
genes = {g for g,r,e in keys}
assert len(genes)==47 and len(set(keys))==106
s2 = re.findall(r"\b(S\d{4}) (adenocarcinoma|large cell ca\.) (U\.S\.|Japan) ([FM]) (\d+)",page(supp,11))
assert len(s2) == len({r[0] for r in s2}) == 16
sex = Counter(r[3] for r in s2)
assert sex == {"F":10, "M":6}
subgroups = Counter(" ".join(r[1:4]) for r in s2)
adeno = sum(h=="adenocarcinoma" for _,h,*_ in s2)
jp = sum(s=="Japan" for _,_,s,*_ in s2)
ja = sum(h=="adenocarcinoma" and s=="Japan" for _,h,s,*_ in s2)
assert (jp,adeno,ja)==(15,15,14) and subgroups["adenocarcinoma Japan F"]==8
untreated = dict(genes=len(genes), distinct_gene_transcript_exon_keys=len(set(keys)),
    positives=len(s2),sex=sex,cells=subgroups, origin=comparison(jp,58,16-jp,61),
    histology=comparison(adeno,70,16-adeno,49), origin_among_adeno=comparison(ja,41,adeno-ja,29),
    percent_japan_adeno=100*ja/41, sex_in_text=comparison(9,45,7,74),
    sex_S2_fixed=comparison(sex["F"],45,sex["M"],74),
    sex_S2_one_denominator_shift=comparison(10,46,6,73),
    sex_japan_adeno=comparison(8,14,6,27),one_sided_stratified_S2=stratify(10,True),
    one_sided_stratified_text=stratify(9,False))
s3 = page(supp,12)
treated = re.findall(r"\b([YN]) [A-Z0-9]+ (?:adenocarcinoma|bronchioloalveolar carcinoma|NSCLC) U\.S\. [MF] [0-9-]+ (None detected|Del-\d|Substitution)", s3)
positive = Counter(c for c,k in treated if k!="None detected")
assert Counter(c for c,k in treated)=={"Y":5,"N":4} and positive=={"Y":5}
assert "Y in vitro" in s3 and s3.count("None detected")==4
resp = comparison(positive["Y"],5,positive["N"],4)
us = comparison(5,5,1,61)
assert resp["exact"]==1/126 and us["exact"]==6/comb(66,5)
treated_results = dict(selected=resp, omit_one_responder=comparison(4,4,0,4),
    omit_two_distinct_responders=comparison(3,3,0,4),
    move_symptoms_to_other_group=comparison(4,4,1,5),
    move_two_if_distinct_to_other_group=comparison(3,3,2,6),
    selected_vs_untreated_US=us, exact_to_asymptotic=us["exact"]/us["pearson"],
    marker_interval_in_selected_response_95pct=list(stats.binomtest(5,5).proportion_ci()),
    marker_interval_in_selected_progressors_95pct=list(stats.binomtest(0,4).proportion_ci()))
historical = dict(untreated=fixed(1,61,.104),responders=fixed(5,5,.104),
    endpoints=[fixed(5,5,p) for p in [.1035,.1045]])
assert round(historical["untreated"]["pearson"],3)==.025
assert all(e["pearson"]>1e-12 for e in historical["endpoints"])
assert isclose(historical["responders"]["exact"],.104**5) and us["pearson"]<1e-12

def authors(file):
    return {e.text.lower() for e in ET.parse(root/file).findall(".//AuthorList/Author/LastName")}

A,B = authors("pubmed.xml"),authors("follow-1.xml")
assert len(A)>8 and len(B)>8 and not A&B
# S3 and Lynch Table 2. Broad comparable classes, counting only positive responders.
# One exact deletion interval plus the recurrent substitution. Never link records.
paez = Counter(k for c,k in treated if c=="Y")
lynch_text = page(fitz.open(root/"lynch.pdf"),5).split("Patients with a response to gefitinib")[-1].split("Patients with no exposure")[0]
assert lynch_text.count("L858R")==2 and lynch_text.count("2240–2257")==2
lynch = Counter({"Substitution":2,"Del-4":2,"other":4})
overlap = dict(author_surname_intersection=len(A&B),byline_sizes=[len(A),len(B)],
               responder_class_ceiling=sum((paez & lynch).values()),
               assumptions="Same reported classes, no additional or missed lesion. No donor linkage.")
assert overlap["responder_class_ceiling"]==2
# Direct visual reading from Figure 3B, in micromolar. Last two values are bounds.
later = ET.parse(root/"PMC2642732.xml")
row = next(r for t in later.iter("table-wrap") if t.get("id","").endswith("t003")
           for r in t.iter("tr") if "".join(r.itertext()).strip().startswith("H3255"))
entry = ["".join(c.itertext()).strip() for c in row.findall("td")]
assert entry[-3:]==["18","0.09","5"]
models = dict(fold_first=2/.04,fold_other_two_strict_lower_bound=10/.04,
              later_copy_number=int(entry[-3]),later_IC50=float(entry[-2]))
# Visual reading of Rosell pp. 26, 28 and 30. Scanned reprint on PDF pp. 7, 9, 11.
# The possibilities for the later study are conditional, not corrections.
reuse = dict(quoted_sex=comparison(9,45,7,74),quoted_smoking=comparison(13,37,6,62),
    quoted_smoking_percentages=[1300/37,600/62],smoking_events=13+6,
    own_table1=comparison(7,8,3,24),own_table2_keep_eight_positive=comparison(8,8,2,24),
    own_table2_including_separate_stable_case=comparison(8,9,2,23),
    own_table2_exclude_footnoted=comparison(7,7,2,24),
    table1_histology_if_ordinary_two_groups=comparison(8,8,20,26))
# Later trial appendix. Read the two response rows; treated totals are in the headers.
# This scan has no default layer configuration. Keep library diagnostics out of JSON.
fitz.TOOLS.mupdf_display_errors(False)
ipass = page(fitz.open(root/"ipass.pdf"),7)
fitz.TOOLS.mupdf_display_errors(True)
def row_of_eight(s):
    line = re.sub(r"\([^)]*\)","",s)
    return [int(x) for x in re.findall(r"\b\d+\b",line)[:8]]
complete = row_of_eight(ipass.split("Response CR ")[1].split(" PR ")[0])
partial = row_of_eight(ipass.split(" PR ")[1])
totals = list(map(int,re.findall(r"\(n=(\d+)\)",ipass)))
responses = [a+b for a,b in zip(complete,partial,strict=True)]
assert totals==[609,608,132,129,91,85,386,394]
assert responses==[262,196,94,61,1,20,167,115]
later_trial = {label: comparison(responses[i],totals[i],responses[i+1],totals[i+1])
               for i,label in [(0,"all"),(2,"positive"),(4,"negative"),(6,"unknown")]}
later_trial["risk_difference_interaction"] = later_trial["positive"]["difference"] - later_trial["negative"]["difference"]
print(json.dumps(dict(ipass=later_trial, untreated=untreated,treated=treated_results,historical=historical,
                      lynch=overlap,models=models,rosell=reuse),indent=2,sort_keys=True))
