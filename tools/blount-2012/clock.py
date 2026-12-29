"""Check Blount et al. (Nature 2012) Fig. 1 from its published summary counts.

Usage: python clock.py /path/to/source
Inputs: final.pdf (the typeset PDF) and NIHMS402795-supplement-3.zip.
Dependencies: numpy, scipy, lxml, PyMuPDF (1.25.1 for path numbers).
No sequences, variant descriptions, genome positions or external programs are used.
The Table 2 presence marks and Fig. 1 topology are inputs, not independently validated.
"""
from collections import Counter
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import sys
import fitz
from lxml import html
import numpy as np
from scipy.optimize import minimize


def source(name, expected):
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("source")
    path = folder / name
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Unexpected file " + name)
    return path


pdf = source("final.pdf", "4f74cb1d87124ecf515b37ba52c498b72f0da4c691b645df6b823d868b1635da")
table = source("NIHMS402795-supplement-3.zip", "9856a6f62c37ae8507711e421b55bd62f5d28cbf5be2a4cfa393b7baaf7e4778")
with ZipFile(table) as z:
    summary = html.fromstring(z.read("supplement/summary.html"))
trs = summary.xpath("//tr")
headers = [[td.text_content().strip() for td in tr.xpath("./th|./td")[5:34]] for tr in trs[:3]]
labels = headers[1]
times = np.array([float(x.removesuffix("K")) for x in headers[2]])
marks = [[td.get("bgcolor") for td in tr.xpath("./td")[5:34]]
         for tr in trs if len(tr.xpath("./td")) == 35]
assert set(mark for row in marks for mark in row) == {None, "Blue"}
data = np.array(marks, dtype=object) == "Blue"
assert data.shape == (710, 29) and int(data.sum()) == 2631
totals = data.sum(axis=0)
print("Table 2", data.shape, "marked cells", data.sum())
print("Totals in table order", list(map(int, totals)))

# Figure 1 is page 514 in the printed article. Path numbers start at zero.
with fitz.open(pdf) as doc:
    paths = doc[1].get_drawings()
def middle(i):
    b = paths[i]["rect"]
    return np.array([(b.x0+b.x1)/2, (b.y0+b.y1)/2])
def xy(x, y):
    # Horizontal ticks 0 and 40,000. Vertical limits 0 and 450.
    ticks = paths[273]["items"]
    x0, x1 = [(ticks[i][1].x0+ticks[i][1].x1)/2 for i in [0,4]]
    y0 = ticks[0][1].y0
    y1 = paths[269]["items"][0][1].y
    return ((x-x0)*40/(x1-x0), (y0-y)*450/(y0-y1))

blue = sorted([xy(*middle(i)) for i in [278,280,282,289,293,308]])
assert all(paths[i]["fill"] == paths[278]["fill"] for i in [280,282,289,293,308])
# Search for any additional blue path in the inset, including outlines.
blue_paths = [i for i,r in enumerate(paths) if r["fill"] == paths[278]["fill"]
              and r["rect"].x0>182 and r["rect"].y0>238 and r["rect"].y1<315]
assert blue_paths == [278,279,280,281,282,283,289,290,293,294,308,309],blue_paths
print("C2 inset blue symbols (thousand generations, event total)",
      [(round(x,3),round(y,3)) for x,y in blue])
print("C2 Table 2",[(labels[j],float(times[j]),int(totals[j])) for j in range(11,18)])
assert abs(blue[1][1]-77) < .02 and len(blue) == 6
for name, sl in [("Non-mutators",slice(0,26)),("Mutators",slice(26,29))]:
    print(name, "OLS slope and intercept per thousand generations",np.polyfit(times[sl],totals[sl],1))
print("Non-mutators if 38k point alone left out",
      np.polyfit(np.delete(times[:26],16),np.delete(totals[:26],16),1))
print("Non-mutators if forced through zero",times[:26]@totals[:26]/(times[:26]@times[:26]))

# A drawn line is an outlined path. Average its two sides at each end of each dash.
for name,i in [("Solid",274),("Dashed",275)]:
    ends = np.array([xy(pt.x,pt.y) for item in paths[i]["items"]
                     if item[0]=="l" for pt in item[1:]]).reshape(-1,4,2)
    center = ((ends[:,:2,:]+ends[:,3:1:-1,:])/2).reshape(-1,2)
    print(name,"drawn slope and intercept per thousand generations",np.polyfit(*center.T,1))

# Internal nodes transcribed from Figure 1. Consecutive zero-based columns
# of Table 2, inclusive. The value is the path of the horizontal branch bar.
# The 20k tips are interpreted in the table order. Splits coincident in the
# drawing are collapsed. CZB152 is rightmost in the drawing although it is
# column 23. A branch can contain 24..28 but not 23, consistent with that tip.
nodes = {(0,28):169,(1,28):167,(2,28):165,(2,3):97,(4,28):163,(4,7):107,
         (5,7):105,(6,7):103,(8,28):161,(8,9):111,(11,17):131,(11,13):119,
         (12,13):117,(14,17):129,(15,17):127,(16,17):125,(18,28):157,
         (19,28):155,(20,28):153,(24,28):149,(25,28):146,(26,28):144,(27,28):142}
leaves = [(i,i) for i in range(29)]
branches = list(nodes)+leaves
parent = {b:min((k for k in nodes if k!=b and k[0]<=b[0] and k[1]>=b[1]),
                key=lambda k:k[1]-k[0], default=None) for b in branches}
# Root is the unmarked ancestral state. Under irreversibility, a change is
# placed on each maximal all-marked descendant group for the row.
state = {b:data[:,b[0]:b[1]+1].all(axis=1).astype(int) for b in branches}
state[None] = np.zeros(len(data),dtype=int)
events = np.array([state[b]-state[parent[b]] for b in branches])
m = events.sum(axis=0)
counts = events.sum(axis=1)
print("Number of rows by branch multiplicity", sorted(Counter(map(int,m)).items()))
assert int(counts.sum()) == 736 and int((m>1).sum()) == 17
# Calibrate the y-axis of the phylogram using 0 and 40k generation ticks.
zero, forty = middle(90)[1], middle(176)[1]
plotted = {k:(zero-middle(i)[1])*40/(zero-forty) for k,i in nodes.items()}
plotted.update({b:times[i] for i,b in enumerate(leaves)})
plotted[None] = 0.

# Separate rates on the five branches of the last three tips, including
# their common stem, and the rest. The paper does not give this assignment
# as a machine-readable file. Fit under a fixed topology, in 1,000 generations.
fast = np.array([b[0]>=26 for b in branches])
groups = np.stack([~fast,fast]).astype(float)

def fit(n,fixed=None,from_fig=False):
    fixed = fixed or {}
    free = [b for b in nodes if b not in fixed]
    times0 = {**plotted,**fixed}
    if not from_fig:
        # Independent feasible start using only leaf dates and topology.
        # When a date is fixed, choose each ancestor before the fixed node.
        for b in free:
            cap = min(times[b[0]:b[1]+1])
            for k,value in fixed.items():
                if b[0]<=k[0] and k[1]<=b[1]:
                    cap = min(cap,value)
            times0[b] = .5*(times0[parent[b]]+cap)
    start = np.array([times0[b] for b in free])
    d0 = np.array([times0[b]-times0[parent[b]] for b in branches])
    assert d0.min()>0
    inc = np.array([[int(b==k)-int(parent[b]==k) for k in free] for b in branches])
    def loss(x):
        duration = np.maximum(d0+inc@(x-start),1e-10)
        # The conditional MLEs are count / elapsed time in each group.
        rate = (groups@n)/(groups@duration)
        mu = duration*(groups.T@rate)
        return (mu-n*np.log(mu)).sum(),inc.T@(groups.T@rate-n/duration)
    floor = np.where(n>0,1e-7,0.)
    opt = minimize(loss,start,method="SLSQP",jac=True,
        constraints={"type":"ineq","fun":lambda x:d0+inc@(x-start)-floor,
                     "jac":lambda x:inc},options={"ftol":1e-10,"maxiter":1000})
    if not opt.success:
        raise ValueError(opt.message)
    dates = {**times0,**dict(zip(free,opt.x))}
    durations = d0+inc@(opt.x-start)
    rates = (groups@n)/(groups@durations)
    assert np.all(durations >= -1e-7)
    return dates,rates,opt.fun

for label,n in [("All rows",counts),("Single-origin rows only",events[:,m==1].sum(axis=1))]:
    dates,rates,loss = fit(n)
    alt,_,loss2 = fit(n,from_fig=True)
    assert abs(loss-loss2)<1e-6
    print(label,"branch totals",groups@n,"rates",rates)
    print("C1 vs C2+C3, C2 vs C3, early positive clade MRCA",
          [round(1000*dates[k]) for k in [(4,28),(8,28),(20,28)]])
    fixed,_,at15 = fit(n,fixed={(4,28):15.})
    print("Twice log-likelihood difference constraining the first split to 15,000",
          round(2*(at15-loss),4))
    if label=="All rows":
        errs=np.array([abs(dates[b]-plotted[b])*1000 for b in nodes])
        print("23 internal dates compared to diagram, absolute error median and max",
              round(float(np.median(errs)),2),round(float(errs.max()),2))
        print("Internal nodes (inclusive column indices, plotted, fitted generations)")
        for b in nodes:
            print(b,round(plotted[b]*1000),round(dates[b]*1000))
