"""Counts in Davies 2002 pp. 949-953 and two later reports. No network.
Use the specific editions listed in review.json. Patent image entries and prose
targets are manual transcriptions. Counts from the PDFs and workbook are read
at run time. All tests are exploratory sensitivities, with no sample exclusions
in the source counts. Workbook macros and downloaded programs are not run.
"""
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from math import comb
from pathlib import Path
from statistics import mean, median
from xml.etree import ElementTree as ET
import re
import sys

import fitz
from scipy.stats import binomtest, fisher_exact
import xlrd

folder = Path(sys.argv[1])
article = fitz.open(folder / 'article.pdf')
assert 'nature00766' in article[4].get_text()
book = xlrd.open_workbook(folder / '41586_2002_BFnature00766_MOESM1_ESM.xls',
                         on_demand=True)


def exact(a, n, b, m):
    return float(fisher_exact([[a, n-a], [b, m-b]], alternative="two-sided").pvalue)


def pct(a, n):
    return f"{a}/{n} = {100*a/n:.4f}%"


def estimate(a, n):
    lo, hi = binomtest(a, n).proportion_ci()
    return f"{pct(a,n)}, illustrative exact 95% [{100*lo:.3f}, {100*hi:.3f}]%"


def grid(page):
    return [((x+x1)/2, y, t) for x, y, x1, _, t, *_ in page.get_text('words')]


def across(words, y, lower=0, upper=612):
    return sorted((x,t) for x,top,t in words if lower < x < upper and abs(top-y)<2)


# Read Table 1 as columns centred on the 15 denominator cells. Implicit blanks
# are zero in this count table only. Require all row and column sums.
g = grid(article[1])
cols, ns = zip(*across(g, 708.34, lower=139))
den = list(map(int,ns))
assert len(set(cols)) == len(cols) == 15


def aligned(y):
    v = [0]*15
    seen = set()
    for x,t in across(g,y,139):
        ix = min(range(15),key=lambda i:abs(x-cols[i]))
        assert ix not in seen and abs(x-cols[ix])<4
        v[ix] = int(t)
        seen.add(ix)
    assert sum(v[:-1]) == v[-1]
    return v


table = {t:aligned(y) for x,y,t in g if 109 < x < 138 and 530 < y < 697
         and re.fullmatch('[A-Z][0-9]+[A-Z]',t)}
hit = aligned(700.63)
assert len(table)==14 and len(den)==15 and sum(den[:-1])==den[-1]
assert hit==list(map(sum,zip(*table.values())))
names = ("line-melanoma line-colorectal line-glioma line-lung line-sarcoma "
         "line-breast line-ovarian line-other short-culture-melanoma "
         "primary-melanoma primary-colorectal primary-ovarian primary-sarcoma "
         "primary-other overall").split()
print("Table 1, page 950")
for name,a,n,(_,lab) in zip(names,hit,den,across(g,716.05,139),strict=True):
    dec = Decimal(lab[:-1])
    nearest = (Decimal(100*a)/n).quantize(dec,rounding=ROUND_HALF_UP)
    print(name,pct(a,n),"printed",lab,"one-step rounding",nearest)
print("BRAF established", pct(sum(hit[:8]),sum(den[:8])))
print("BRAF other", pct(sum(hit[8:-1]),sum(den[8:-1])))
print("Non-STC positives outside established lines",sum(hit[9:-1]))
mel = (0,8,9)
for take in [(0,),(8,),(9,),(8,9),mel]:
    print("Melanoma",take,estimate(sum(hit[i] for i in take),sum(den[i] for i in take)))
print("Melanoma records from cultures",pct(den[0]+den[8],sum(den[i] for i in mel)))
hot = table['V599E']
print("V599E across all cancers",sum(hot[:8]),"+",sum(hot[8:-1]),pct(hot[-1],hit[-1]))
print("V599E among positives, melanoma",pct(sum(hot[i] for i in mel),sum(hit[i] for i in mel)))
print("V599E among all melanoma",pct(sum(hot[i] for i in mel),sum(den[i] for i in mel)))
n599 = hot[-1]+table['V599D'][-1]
print("Loop and other segment counts",
      sum(r[-1] for name,r in table.items() if name.startswith('G4')),hit[-1]-sum(r[-1] for name,r in table.items() if name.startswith('G4')))
print("V599 both forms",n599,"other",hit[-1]-n599)
assert (hit[-1],den[-1],n599)==(71,923,58)
print("P. 950 ovarian borderline vs other, exploratory Fisher",
      pct(4,10),pct(1,35-10),f"{exact(4,10,1,25):.8f}")


def norm(x):
    if isinstance(x,float) and x.is_integer():
        x = int(x)
    return re.sub('[^a-z0-9]','',str(x).lower())


def roster(index):
    sh = book.sheet_by_index(index)
    result = {}
    for i in range(1,sh.nrows):
        v = sh.row_values(i)
        if not all(v[:2]):
            continue
        key = norm(v[0])
        assert key and key not in result
        result[key] = (i+1,v)
    return result


def tissue(col):
    return col[1].lower().strip()


def category(t):
    if 'sarcoma' in t:
        return 4
    return {'melanoma':0,'colorectal ca':1,'glioma':2,'nsclc':3,
            'breast ca':5,'ovarian ca':6}.get(t,7)


def literal(dat):
    return {row[0] for _,row in dat.values()}


b, r, roster_all = map(roster,[1,3,4])
assert (len(b),len(r),len(roster_all)) == (43,71,545)
print("\nWorkbook, distinct names with a tissue label")
print("BRAF, RAS, screened",len(b),len(r),len(roster_all))
hist = Counter((v[3].strip(),category(tissue(v))) for _,v in b.values())
assert sum(hist[key,i] == counts[i] for key,counts in table.items() for i in range(8)) == 112
assert sum(hist.values()) == sum(hit[:8])
print("BRAF cells matched",len(table)*8)
for what,x in (("BRAF",b),("RAS",r)):
    print(what,"literal",len(literal(x)&literal(roster_all)),
          "typographic match",len(x.keys()&roster_all.keys()),
          "unmatched",sorted((i,v[0]) for k,(i,v) in x.items() if k not in roster_all))
raw = Counter(tissue(v) for _,v in roster_all.values())
print("Screened labels",sorted(raw.items()))
print("Three explicit lung labels",sum(raw[x] for x in ('nsclc','sclc','lung ca')))
print("RAS ovarian rows and corresponding screened rows",
      [(i,v[0],roster_all.get(k,[None])[0]) for k,(i,v) in r.items() if tissue(v)=='ovarian ca'])
for name in ('MDAH-2774','M14','MDA-MB-435','NCI-ADR-RES','OVCAR8',
             'DLD-1','HRT-18','MAwi','HMV-II','COLO-829'):
    key = norm(name)
    print(name,"screened, BRAF and RAS row numbers",
          [x.get(key,[None])[0] for x in (roster_all,b,r)])

print("\nOverlap, page 952")
V = {k for k,(_,v) in b.items() if v[3].startswith('V599')}
joint = b.keys()&r.keys()
print("BRAF/RAS literal overlap",len(literal(b)&literal(r)),"normalized",len(joint))
print("Linked sheet rows",sorted((b[k][0],r[k][0]) for k in joint))
print("Workbook alone, other then V599, Fisher",
      pct(len(joint-V),len(b)-len(V)),pct(len(joint&V),len(V)),
      f"{exact(len(joint-V),len(b)-len(V),len(joint&V),len(V)):.9f}")
nscreen = len(b)+22
missing = nscreen-51-12
print("Screened per prose",nscreen,"partition",51+12,"gap",missing)
print("Smallest possible V599 count if all distinct",nscreen-(hit[-1]-n599))
print("Printed groups, Fisher",f"{exact(4,12,0,51):.9f}")
# Counterfactual extension if screening began on 65 distinct records and the
# two missing outcomes were unreported. Include the possibility of extra hits.
all_p = []
for add_to_other in range(missing+1):
    other = 12+add_to_other
    v = nscreen-other
    if v>n599 or other>hit[-1]-n599:
        continue
    for i,j in product(range(1+add_to_other),range(v-51+1)):
        value = exact(4+i,other,j,v)
        print("possible completion",pct(4+i,other),pct(j,v),f"Fisher {value:.9f}")
        all_p.append(value)
print("Min and max",len(all_p),f"{min(all_p):.9f}",f"{max(all_p):.9f}")

print("\nTable 2 and adjacent prose, p. 952")
g = grid(article[3])
foci = [float(t.replace(',','')) for x,y,t in sorted(g,key=lambda v:v[1])
        if 118<x<155 and 91<y<148]
assert foci == [1.3,180,0,90,0,130,90,12000]
print("Nonzero table entries divided by reference", [round(v/foci[0],3) for v in foci if v])
print("Comparison in prose, from counts",round(foci[-1]/foci[1],4),
      "from displayed folds",round(9200/138,4),"prose",50)
print("If rounded even to nearest 1000 and 10 respectively, minimum ratio",round(11500/185,5))
print("Same position has two labels on p. 952",
      [v for v in ('T598','S598') if v in article[3].get_text()])

# Figure 3a. Use the native image grid. Bar interiors exclude side strokes.
# For every bar look for the most continuous dark horizontal line above
# baseline. Error caps are shorter than the bar. Examine boundary choices.
import numpy as np
pic = fitz.Pixmap(fitz.csRGB,fitz.Pixmap(article,article[2].get_images()[0][0]))
assert (pic.width,pic.height)==(470,687)
ink = 255-np.frombuffer(pic.samples,np.uint8).reshape(pic.height,pic.width,3).mean(axis=2)
def centre(a,y,h):
    zone = np.arange(y-h,y+h+1)
    return float(np.average(zone,weights=a[zone]))
tick = ink[:,98:102].mean(axis=1)
t0,t15,t30 = [centre(tick,y,1) for y in [250,150,49]]
print("\nFigure 3a tick rows", np.round([t0,t15,t30],3))
for trim in [0,1,2]:
    tops = []
    for mid in [122,152,180,210,239,290,319,348,378,407]:
        intensity = np.quantile(ink[:,mid-10+trim:mid+11-trim],.07,axis=1)
        ix = int(np.argmax(intensity[:249]))
        tops.append(centre(intensity,ix,1))
    height = t0-np.array(tops)
    print("Trim",trim,"top centres",np.round(tops,2))
    print("Scale from ticks",np.round(30*height/(t0-t30),2))
    print("Second / first, same label left to right",np.round(height[5:]/height[:5],2))
    print("Minimum paired height difference in pixels",round(min(height[5:]-height[:5]),2))
    assert np.all(height[5:]>height[:5]+4)

print("\nTable 3, p. 952. NA designates an explicitly unmeasured response.")
panel = {}
for x,y,t in sorted(g,key=lambda w:w[1]):
    if x>80 or not 580<y<749:
        continue
    name,tissue_text,ras,braf,a,u = [s for _,s in across(g,y)]
    key = norm(name.replace("NCl-","NCI-"))  # capital I read as lowercase L
    assert key not in panel
    panel[key] = (ras,braf,int(a),int(u) if u!='ND' else None)
assert len(panel)==22
for label,dat,col in (('screen',roster_all,None),('BRAF',b,1),('RAS',r,0)):
    expected = {k for k,v in panel.items() if col is None or v[col]!='WT'}
    print(label,"matched",len(expected & dat.keys()),"of",len(expected),
          "absent labels",sorted(expected-dat.keys()))
assert 'mawi' in roster_all and 'mawi' not in b and panel['mawi']==('WT','V599E',5,8)
print("Colorectal BRAF list", [v[0] for _,v in b.values() if tissue(v)=='colorectal ca'])
group = {k:v for k,v in panel.items() if v[1].startswith('V599')}
rare = {k:v for k,v in panel.items() if v[1]!='WT' and k not in group}
print("First response, V599",sorted(v[2] for v in group.values()),
      "other BRAF-positive",sorted(v[2] for v in rare.values()))
assert max(v[2] for v in group.values()) < min(v[2] for v in rare.values())
print("Chance of the displayed ordering under exchangeability for fixed labels, descriptive only",
      f"1/{comb(len(group)+len(rare),len(rare))}")
measured = {k:v[3] for k,v in group.items() if v[3] is not None}
negative = [v[3] for v in panel.values() if v[1]=='WT' and v[3] is not None]
# Hand transcription from the patent scan, WO 2003/056036 Table 3, PDF p. 64.
# WM-115/WM-266-4 are combined there. Do not treat that row as identical.
patent = {'mawi':80,'a2058':68,'colo741':76,'skmel28':98,'chl':51,
          'ncih2087':56,'sw620':92}
print("S-phase pairs, (name, article, filing)",
      [(k,panel[k][3],u) for k,u in patent.items()])
print("WM row, qualified comparison",panel['wm2664'][3],">99")
for label,vals in [('as printed',list(measured.values())),
                   ('substitute only MaWi',list({**measured,'mawi':patent['mawi']}.values())),
                   ('omit MaWi',[v for k,v in measured.items() if k!='mawi']),
                   ('BRAF WT, descriptive only',negative)]:
    print(label,sorted(vals),f"mean {mean(vals):.3f}, median {median(vals):.2f}",
          f"at least 50% (illustrative) {sum(x>=50 for x in vals)}/{len(vals)}")
print("Unmeasured in V599",len(group)-len(measured))
for cutoff in [10,25,50,75,90]:
    print("Sensitivity, >= threshold",cutoff,"as printed",sum(x>=cutoff for x in measured.values()),
          "substitute",sum(x>=cutoff for x in {**measured,'mawi':80}.values()))
cc = (folder / 'cellosaurus.txt').read_text(encoding='utf-8').splitlines()
assert any('CVCL_S810' in row for row in cc)
print("Cellosaurus MaWi BRAF source",
      [re.findall(r'PubMed=(\d+)',line) for line in cc if line.startswith('CC') and 'BRAF;' in line])

print("\nCurtin 2005 appendix, Table 1, PDF pp. 5-8")
d = fitz.open(folder / 'curtin-appendix.pdf')
labels = ('CSD','non-CSD','acral','mucosal')
cases = {}
for page in range(4,8):
    w = d[page].get_text("words")
    for item in w:
        if item[4] not in labels:
            continue
        # Rotated scan. Advance from left to right on the displayed table.
        row = [v[4] for v in sorted(w,key=lambda x:-x[1]) if abs(v[0]-item[0])<2.8]
        if row[1] not in labels:
            continue  # legend
        case,kind = row[:2]
        assert case not in cases and set(row[-2:]) <= {'Wt','Mut','NA'}
        cases[case] = (kind,*row[-2:])
assert len(cases)==126
for k in (*labels,'all'):
    x = [(b1,r1) for t,b1,r1 in cases.values() if k in (t,'all')]
    print(k,len(x),"BRAF",pct(sum(q=='Mut' for q,u in x),sum(q!='NA' for q,u in x)),
          "NRAS",pct(sum(u=='Mut' for q,u in x),sum(u!='NA' for q,u in x)),
          "pairs",sorted(Counter(x).items()))
print("One test missing only",[(k,v) for k,v in cases.items() if v.count('NA')==1])
print("Complete CSD comparison",f"{exact(22,37,3,27):.9f}")
pvals = [exact(22+i,40,3+j,30) for i,j in product(range(4),repeat=2)]
print("Every possible completion of three unmeasured in each group",
      len(pvals),f"{min(pvals):.10f}",f"{max(pvals):.10f}")
print("Positive for either, non-CSD",
      pct(sum('Mut' in v[1:] for v in cases.values() if v[0]=='non-CSD'),
          sum('NA' not in v[1:] for v in cases.values() if v[0]=='non-CSD')))

print("\nLater reference checks, by original bibliographic identifier")
for f in ('study-6.xml','study-18.xml','study-71.xml','study-76.xml'):
    root = ET.parse(folder / f)
    refs = [ref.get('id') for ref in root.findall('.//ref') if any(
        x.text in {'12068308','10.1038/nature00766'} for x in ref.findall('.//pub-id'))
        or 'Mutations of the BRAF gene in human cancer' in ''.join(ref.itertext())]
    assert len(refs)==1,(f,refs)
    cites = [x for x in root.findall('.//body//xref') if refs[0] in x.get('rid','').split()]
    print(f,refs[0],"explicit body cross-references",len(cites))
print("Sosman 2012 screening",pct(184,328),"tested",pct(328,344))

control_refs = ET.parse(folder / 'abstract-16354586.xml').findall('.//ReferenceList/Reference')
assert control_refs[11].findtext(".//ArticleId[@IdType='pubmed']")=='12068308'
print("McIntyre 2005, reference 12, Table 3 BRAF labels for the three named lines",
      [panel[norm(k)][1] for k in ('HT-29','Colo205','MAWI')])
press = (folder / 'sanger-2002.html').read_text(encoding='utf-8')
assert 'no longer responsive' in press and '70 percent' in press
print("Sanger announcement, melanoma vs colorectal in the two columns",
      pct(38,58),pct(hit[1]+hit[10],den[1]+den[10]))
