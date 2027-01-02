"""Lynch 2004, with separate checks on the IPASS report.
Usage: python -I audit.py lynch04
All inputs are local. Requires PyMuPDF. No individual records are downloaded.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from xml.etree import ElementTree as ET
import hashlib
import json
import re
import sys

import fitz


def test(a, n, b, m, verbose=False):
    """Condition on both margins. Add all tables no more probable than observed."""
    k = a + b
    w = {x: comb(n, x) * comb(m, k-x)
         for x in range(max(0, k-m), min(k, n)+1)}
    total = comb(n+m, k)
    assert sum(w.values()) == total
    upper = F(sum(z for x, z in w.items() if x >= a), total)
    both = F(sum(z for z in w.values() if z <= w[a]), total)
    print(f"{a}/{n} vs {b}/{m}    two-sided {float(both):.9f}    upper {float(upper):.9f}")
    if verbose:
        print("Favourable placements by count among responders", w)
        print("Equally likely allocations", total, "exact two-sided", both, "upper", upper)
    return both, upper


def km(times):
    """An unmarked time ends the interval. '>' is right censoring.
    Death and cessation of treatment are separate endpoints.
    """
    events = sorted((float(v.lstrip('>')), not v.startswith('>')) for v in times)
    prob, mid = F(1), None
    print("Months  at risk  events  censored  estimated fraction still on therapy or alive")
    for t in sorted({u for u, _ in events}):
        n = sum(u >= t for u, _ in events)
        d = events.count((t, True))
        c = events.count((t, False))
        prob *= F(n-d, n)
        if mid is None and prob <= F(1, 2):
            mid = t
        print(f"{t:5.1f}  {n:7}  {d:6}  {c:8}  {str(prob):>5}  {float(prob):.6f}")
    print("Kaplan-Meier median", mid)
    return mid


def xml_text(f):
    return " ".join("".join(t.itertext()) for t in ET.parse(f).findall(".//AbstractText"))


root = Path(sys.argv[1])
paper = root / "article.pdf"
assert hashlib.sha256(paper.read_bytes()).hexdigest() == (
    "a63635a07ec565966b3f15a0a6c019b18d0b09558b5d20697ded87f834a9d522")
pdf = fitz.open(paper)
assert len(pdf) == 11
pages = [re.sub(r"\s+", " ", p.get_text().replace("-\n", "")) for p in pdf]
plain = " ".join(pages)
treated = int(re.search(r"A total of (\d+) patients were treated", plain)[1])
responders = int(re.search(r"(\d+) patients were identified by physicians", plain)[1])
assert "P<0.001 by a two-sided Fisher" in plain
assert "no mutations were observed in seven patients" in plain
assert "greater than 16 months" in plain and "exceeded 18 months" in plain
negatives = 7
# Table 1. Extract each row up to the response label, omitting free text.
pattern = (r"(\d) ([FM]) (\d+) (BAC|Adeno) (\d+) (Never|Former) "
           r"(>?\d+\.\d) (>?\d+\.\d) (Yes|No) (Major|Minor|Partial)")
people = re.findall(pattern, pages[2])
assert [int(p[0]) for p in people] == list(range(1, 10))
n = len(people)
pos = sum(p[8] == "Yes" for p in people)
assert (n, pos) == (9, 8)
# Table 2. Distinct effects as grouped by the paper, not a new variant annotation.
table2 = pages[4].split("Table 2.")[-1].split("Patients with no exposure")[0]
ids = re.findall(r"Patient ([1-9]) ", table2)
assert ids == [p[0] for p in people if p[8] == "Yes"]
effects = [re.search(r"(?:Deletion of \d+ nucleotides|at nucleotide) \(?(\d+(?:–\d+)?)", t)[1]
           for t in re.split("Patient [1-9] ", table2)[1:]]
# The two response-associated forms selected for Figure 3 occur in patients 3–6.
assert effects[2] == effects[3] and effects[4] == effects[5]
assert len(set(effects)) == 6
print("2004 clinical series")
print(f"Physician-identified responses {responders}/{treated} = {responders/treated:.3%}")
print(f"Tissue among identified responders {n}/{responders} = {n/responders:.1%}")
print("Women, never smokers, BAC, zero prior regimens:",
      *[sum(p[i] == label for p in people) for i, label in
        [(1, 'F'), (5, 'Never'), (3, 'BAC'), (4, '0')]])
print("Women with BAC and no smoking history:",sum(p[1]=='F' and p[3]=='BAC' and p[5]=='Never' for p in people))
print("Tumour-positive cases matched between Tables 1 and 2", len(ids))
print("Figure 3 covers 2 of", len(set(effects)), "distinct tumour changes and 4 of", pos, "positives")
print("Matched normal available for", re.search(r"Matched normal tissue was available for Patients ([\d, and]+) and showed",plain)[1])
assert test(pos, n, 0, negatives, True) == (F(1,715), F(1,1430))
print("\nDescriptive subsets. Hold the same seven comparators fixed.")
for typ in ("Partial", "Other"):
    group = [r for r in people if (r[9] == "Partial") == (typ == "Partial")]
    print(typ, end="   ")
    test(sum(p[8] == "Yes" for p in group), len(group), 0, negatives)
print("Omit each responder in turn. Range of two-sided p values")
hold = {(pos-int(p[8] == "Yes"), n-1) for p in people}
pvals = [test(a,b,0,negatives)[0] for a,b in sorted(hold)]
print(f"{float(min(pvals)):.9f} to {float(max(pvals)):.9f}")
print("Stress tests. One and two positive controls in place of negatives")
for i in (1,2):
    test(pos,n,i,negatives)
print("All possible completions of the missing responder results. No imputation.")
rest = responders-n
for extra in range(rest+1):
    print(f"{extra:2d} more positive    {pos+extra:2}/{responders}    {(pos+extra)/responders:.1%}")
print("Additional positives needed for majority:", responders//2+1-pos)
print("Separate unexposed series (Table 2 footnote): 2/25 = 8%, including 2/15 BAC")
assert "2 (Patients A and B)" in pages[4]
print("\nDuration of treatment (months)")
assert km([p[6] for p in people]) == 15.6
print("Overall survival (months)")
assert km([p[7] for p in people]) == 18.8
print("Possible sample medians from the displayed lower limits, with no KM assumption")
for j in (6,7):
    obs = [p[j] for p in people]
    x = [float(p.strip('>')) for p in obs]
    # Give each censored person a slightly longer time, or a very long time.
    assert sum(t.startswith('>') for t in obs) >= 5
    near = sorted(t + .01 * raw.startswith('>') for raw,t in zip(obs,x))[4]
    lower = sorted(x)[4]
    print("Duration" if j == 6 else "Survival", "infimum", lower,
          "example near it", round(near, 2), "upper bound not finite")

print("\nFigure 3D, descriptive check of the three printed response curves")
paths = pdf[7].get_drawings()
# Calibrate using the axis endpoints on this exact PDF (page points).
# Check that the black axis and baseline remain at the inspected locations.
assert abs(paths[23]['rect'].y0-248.885) < .02
assert abs(paths[24]['rect'].y0-312.48) < .02
y100, y0 = paths[23]['rect'].y0, paths[24]['rect'].y0
# Numbered paths belong to the linked edition. Read just their mean vertices.
dose = [0, .002, .02, .2, 2.]
for index,name in [(21,"Wild type"),(19,"L858R"),(17,"Deletion")]:
    lines = paths[index]["items"]
    assert len(lines) == 4 and all(x[0] == 'l' for x in lines)
    verts = [l[1] for l in lines] + [lines[-1][2]]
    assert all(abs(v.x-x)<.6 for v,x in zip(verts,[423.3,439.65,455.66,472.14,488.41]))
    y = [100*(y0-p.y)/(y0-y100) for p in verts]
    assert all(a>b for a,b in zip(y,y[1:]))
    i, = [i for i in range(4) if y[i]>50>y[i+1]]
    f = (y[i]-50)/(y[i]-y[i+1])
    l,r = dose[i:i+2]
    assert l>0
    print(name,"activation (%)",*[f"{v:.1f}" for v in y])
    print(f"50% bracket {l:g} to {r:g}. Linear interpolation {l+(r-l)*f:.4f}, "
          f"log interpolation {l*(r/l)**f:.4f}. Units as in panel D.")
print("Interpolation illustrates sensitivity. Neither rule recovers the raw assay.")

print("\nSeparate evidence: IPASS 2009 and final survival report")
# Row order below follows the trial report, not Lynch's retrospective groups.
# Baseline numbers at risk in Figure 2A-D, pp. 952-953 (Japanese archive scan).
# Percentages from the Results on p. 952. Counts here are reconstructed.
for name, size in [("200924023A0006.pdf",20), ("200924023A0007.pdf",20)]:
    assert len(fitz.open(root/name)) == size
def infer(n, percent_tenths):
    # Positive percentages rounded half up to one decimal place.
    k, = [j for j in range(n+1) if (2000*j+n)//(2*n) == percent_tenths]
    return k
source = json.loads((root/'ipass.json').read_text('utf-8-sig'))
assert source['protocolSection']['identificationModule']['nctId'] == 'NCT00322452'
orr, = [x for x in source['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
        if x['title'].startswith('Objective Tumour Response Rate')]
assert [x['title'] for x in orr['groups']] == ['Gefitinib','Carboplatin/Paclitaxel']
def pair(l):
    d={x['groupId']:int(x['value']) for x in l}
    return [d[x['id']] for x in orr['groups']]
tot=pair(orr['denoms'][0]['counts'])
events=pair(orr['classes'][0]['categories'][0]['measurements'])
assert tot == [609,608] and events == [infer(609,430),infer(608,322)]
print("Registry participants", tot, "and responses", events)
genotype = [("Positive", [132,129], [712,473]), ("Negative", [91,85], [11,235])]
results = []
for label,ns,pcts in genotype:
    x,y = (infer(n,v) for n,v in zip(ns,pcts))
    a,b = ns
    rd=x/a-y/b
    print(f"{label}: {x}/{a} vs {y}/{b}. Response difference {100*rd:+.3f} points")
    results.append((x,y,rd))
print(f"Unadjusted difference of response differences {100*(results[0][2]-results[1][2]):+.3f} points")
missing = [tot[t]-sum(row[1][t] for row in genotype) for t in range(2)]
untyped = [events[t]-sum(row[t] for row in results) for t in range(2)]
assert missing == [386,394] and untyped==[167,115]
print("No mutation result",missing,"including responses",untyped)
print(f"Genotype measured {sum(tot)-sum(missing)}/{sum(tot)} = {1-sum(missing)/sum(tot):.2%}")
print(f"Mutation-positive among typed gefitinib responders {results[0][0]}/{events[0]-untyped[0]}")
print("Allow any completion among all gefitinib responders:")
print(f"{results[0][0]}/{events[0]} to {results[0][0]+untyped[0]}/{events[0]} "
      f"= {results[0][0]/events[0]:.1%} to {(results[0][0]+untyped[0])/events[0]:.1%}")
print("Minimum additional positives for a majority:",events[0]//2+1-results[0][0])
mok = xml_text(root/'follow-10.xml')
final = xml_text(root/'abstract-21670455.xml')
nej = xml_text(root/'follow-12.xml')
assert all(str(t) in mok for t in [261,176,0.48,2.85])
assert "interaction P = .480" in final and "64.3%" in final
assert "10.8 months" in nej and "5.4 months" in nej
print("Abstract cross-checks only. No survival curves were refitted for these trials.")
print("IPASS PFS hazard ratios by status 0.48, 2.85. OS interaction P = .480.")
print("NEJ002 median PFS 10.8 vs 5.4 months.")
print("\nFollow-up records")
from bs4 import BeautifulSoup

feature = BeautifulSoup((root/'news.html').read_bytes(), 'html.parser')
assert any('nejmoa040938' in a.get('href','').lower() for a in feature.select('p a'))
assert 'first nine patients with EGFR mutations' in feature.get_text(' ',strip=True)
assert people[-1][8] == 'No'
longest = max(people, key=lambda p: float(p[6].lstrip('>')))
assert longest == people[-1]
print("Linked 2024 news account describes nine with mutations.")
print("Table 1 responder with longest listed treatment follow-up:", longest[0], longest[6], "months, detected:",longest[8])
registry = json.loads((root/'trials.json').read_text('utf8'))
assert registry['totalCount']==len(registry['studies'])
trials = [v for v in registry['studies']
          if v['protocolSection']['designModule']['studyType']=='INTERVENTIONAL']
print("Search snapshot, all completed matches",registry['totalCount'])
print("Interventional",len(trials),"with registry results",sum(v['hasResults'] for v in trials))

# Public appendices, both retrieved after the first review.
print("\nArchived Lynch appendix, page 3")
def checkedpdf(name,h):
    file=root/name
    assert hashlib.sha256(file.read_bytes()).hexdigest()==h
    return fitz.open(file)
panel=checkedpdf("nejmoa040938_appendix.pdf","070a0765aa74b51ab9a46bb0e713984a33814f11fcc5a24e47637143fb18e041")
assert len(panel)==3
t=' '.join(panel[2].get_text().split()).split('Cancer-derived cell lines:')[1]
lung=t.split('Specific cell lines were: ')[1].split('. In addition')[0].split(',')
other=t.split('following histologies: ')[1].split('The head and neck cancer cell-lines')[0]
group_sizes=[len(g.split(',')) for g in re.findall(r'\(([^()]+)\)',other)]
assert len(lung)==14 and group_sizes==[15,9,11,5,2,5,5,34,1,7]
print('Lung lines',len(lung),'additional groups in printed order',group_sizes)
print('Lung subtotal from appendix categories',sum([5,6,1,1,1]))
print('All line labels',len(lung)+sum(group_sizes),'primary tumours counted separately',sum([15,20,16,40,4]))
assert '94 cancer-derived cell lines' in t
print('Counting labels does not verify independent donors or identify stocks.')

print("\nArchived IPASS appendix, Supplemental Table 3 on PDF pages 7 to 9")
ip=checkedpdf("nejm_mok_947sa1.pdf","33d8ab59885f25c84d4c13efaf7ada11d49d80f988673cb7f2e12060a8012006")
assert len(ip)==17
# The archived PDF has a layer warning. Compare the extracted numbers to page images.
fitz.TOOLS.mupdf_display_errors(False)
s=' '.join(' '.join(ip[i].get_text() for i in (6,7,8)).split())
fitz.TOOLS.mupdf_display_errors(True)
nn=[int(x) for x in re.findall(r'\(n=(\d+)\)',s)]
assert nn==tot+genotype[0][1]+genotype[1][1]+missing
def values(begin,end):
    fragment=s.split(begin,1)[1].split(end,1)[0]
    clean=re.sub(r'\([0-9.]+\)','',fragment)
    # Reproduction includes one page label between PR and SD.
    return [int(x) for x in re.findall(r'\b\d+\b',clean)]
cr=values('Best Overall Response CR ',' PR ')
pr=values(' PR ',' SD ')
assert len(pr)==9 and pr.pop()==6
sd=values(' SD ',' Progression ')
pd=values(' Progression ',' Not Evaluable ')
ne=values(' Not Evaluable ',' Objective Tumor Response ')
printed=values('Objective Tumor Response (CR+PR) ',' Disease Control')
for r in (cr,pr,sd,pd,ne,printed):
    assert len(r)==8 and all(r[i]==r[i+2]+r[i+4]+r[i+6]for i in [0,1])
assert [sum(v) for v in zip(cr,pr,sd,pd,ne)]==nn
assert [x+y for x,y in zip(cr,pr)]==printed
assert printed==events+[a for r in results for a in r[:2]]+untyped
print('Columns: overall, positive, negative, unknown. Each pair is gefitinib then chemotherapy.')
print('Denominators',nn)
print('Complete',cr,'partial',pr)
print('Responses in supplement',printed,'all match earlier reconstruction')
