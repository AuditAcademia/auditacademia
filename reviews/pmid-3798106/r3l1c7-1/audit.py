"""Slamon et al. Science 235 (1987). Entered counts are from the printed pages.
Python 3.11+, NumPy, SciPy, PyMuPDF. No downloading and no access to patient files.
"""
import hashlib
import sys
from pathlib import Path
from math import sqrt, erfc, exp, comb
import numpy as np
from scipy.stats import chi2_contingency, fisher_exact
import fitz

folder = Path(sys.argv[1])
for fn, digest in (
    ('article.pdf', '35cd5ddf30d5c8ce6851cd32ed249a50e37bbbf3277a16640f2b28b61eeb735b'),
    ('study-60.pdf', '93f492341bb71131227be61271a4d38ebbe341920dcc64985bf3f2d8e9a15559'),
):
    assert hashlib.sha256((folder / fn).read_bytes()).hexdigest() == digest, fn

# Columns are single copy, 2–5, 5–20, >20. Rows are positive/negative for
# receptors, ascending bins for size (2, 5 cm), age (50 y) and nodes
# (0, 1–3, >3). The final row of size, age and nodes is unknown in T1/T3.
# T2 contains only node-positive cases and has no unknown rows.
survey = dict(
    ER=[[53,2,9,1],[31,1,2,4]],
    PgR=[[42,2,6,2],[42,1,5,3]],
    size=[[13,1,1,0],[34,1,5,1],[17,1,2,2],[20,0,3,2]],
    age=[[21,1,2,1],[52,2,7,4],[11,0,2,0]],
    nodes=[[30,0,3,1],[20,0,1,1],[17,2,4,2],[17,1,3,1]])
follow = dict(
    ER=[[38,21,5,1],[14,2,4,1]],
    PgR=[[31,18,4,1],[21,5,5,1]],
    size=[[18,8,3,0],[28,12,2,1],[6,3,4,1]],
    age=[[16,12,6,1],[36,11,3,1]],
    nodes=[[31,7,5,0],[21,16,4,2]])
combined = dict(
    ER=[[91,23,14,2],[45,3,6,5]],
    PgR=[[73,20,10,3],[63,6,10,4]],
    size=[[31,9,4,0],[62,13,7,2],[23,4,6,3],[20,0,3,2]],
    age=[[37,13,8,2],[88,13,10,5],[11,0,2,0]],
    nodes=[[30,0,3,1],[51,7,6,1],[38,18,8,4],[17,1,3,1]])
reported = [[.99,.85,.82,.83,.11],[.05,.14,.09,.06,.06],[.05,.06,.19,.11,.002]]
expected = [[84,3,11,5],[52,23,9,2],[136,26,20,7]]
unknown = ('size','age','nodes')
cells = 0
for key, rows in combined.items():
    x = np.zeros_like(rows)
    offset = int(key == 'nodes')
    x[offset:offset+len(follow[key])] = follow[key]
    assert np.array_equal(x + survey[key], rows)
    cells += x.size
print('Pooled cells checked against individual surveys:', cells)
print('Pearson chi-square without continuity correction. Merge last 2 bins as printed.')
print('Table factor N printed_P recalculated_P minimum_expected n_expected_below_5')
matched = 0
for k, table in enumerate((survey,follow,combined)):
    for (key, rows), pub in zip(table.items(),reported[k]):
        x = np.array(rows)
        assert x.sum(0).tolist() == expected[k]
        if k != 1 and key in unknown:
            x = x[:-1]
        merged = np.column_stack((x[:,:2], x[:,2:].sum(1)))
        _, prob, _, counts = chi2_contingency(merged, correction=False)
        matched += round(prob,3 if pub==.002 else 2) == pub
        print(k+1, key, x.sum(), pub, f'{prob:.8f} {counts.min():.3f}', (counts<5).sum())
print('Matching nearest printed digits:',matched,'of 15')
print('Amplified in the three tables')
for x in expected:
    print(sum(x[1:]), sum(x), f'{sum(x[1:])/sum(x):.5%}')
print('Worst-case bounds for 14 exclusions in the second series and pooled')
print([round((34+d)/100,5) for d in [0,14]], [round((53+d)/203,5) for d in [0,14]])

def exact(a,n,b,m):
    # Cross-check the probability-ordering definition with integer weights.
    k = a+b
    vals = [comb(n,i)*comb(m,k-i) for i in range(k+1)]
    prob = sum(z for z in vals if z<=vals[a])/comb(n+m,k)
    assert abs(prob-fisher_exact([[a,n-a],[b,m-b]]).pvalue) < 1e-11
    print(f'{a}/{n} vs {b}/{m}  delta_pp={100*(a/n-b/m):+.3f} Fisher={prob:.8g}')

print('Exploratory partitions. Correlated comparisons, no multiplicity adjustment.')
print('Table 1 0 / 1–3 / >3 nodes. Prose on p.179 uses 2/20 for middle group')
for row in survey['nodes'][:3]:
    print(sum(row[1:]), sum(row), f'{sum(row[1:])/sum(row):.4%}')
exact(8,25,6,56)                 # >3 vs 0–3
print('Second vs first series. All rows, then only known node-positive rows')
exact(34,86,19,103)
pos1 = np.sum(survey['nodes'][1:3],axis=0)
pos2 = np.sum(follow['nodes'],axis=0)
print('Both node-positive samples, first then second', pos1, pos2)
for label,part in [('all amplified',slice(1,None)),('low bin',slice(1,2)),('two upper bins',slice(2,None))]:
    print(label)
    exact(int(pos2[part].sum()),86,int(pos1[part].sum()),47)
# Use the node-count distribution in the 86 as a common reference. Not an adjustment for other factors.
st = [(sum(a[1:])/sum(a)+sum(b[1:])/sum(b))/2 for a,b in
      (survey['nodes'][1:3],follow['nodes'])]
print('Equal weight to 1–3 and >3 nodes', *[f'{t:.5%}' for t in st])
print('Table 2, >3 vs 1–3 nodes, all / lower / upper')
for take in (slice(1,None),slice(1,2),slice(2,None)):
    a,b = follow['nodes']
    exact(sum(b[take]),sum(b),sum(a[take]),sum(a))
print('Table 3, known nodes, 0 / 1–3 / >3. Three different binary questions')
xx = np.array(combined['nodes'][:3])
for start,stop in [(1,4),(1,2),(2,4)]:
    yes = xx[:,start:stop].sum(1)
    no = xx.sum(1)-yes
    print((start,stop), yes, xx.sum(1), f'Pearson P={chi2_contingency(np.column_stack((yes,no)), correction=False).pvalue:.7f}')

# Figure 1 labels. The authors call them examples.
fig = [
    [3,4,*range(10,16),20,23,24,25,27,28,29,31,38,*range(42,47),48,49,52,55,61,65,66,71,72,74],
    [1,2,5,7,9,16,17,19,21,22,32,35,36,47,50,54,56,57,58,60,62,70,75,76,77],
    [6,8,26,34,37,39,40,41,51,53,63,64,67,69,73,79],
    [18,30,33,59,68,78]]
assert sorted(sum(fig, [])) == list(range(1,80))
shown = np.array(list(map(len,fig)))
for label,row in (('Figure 1',shown),('Unshown if bins align',expected[2]-shown)):
    assert min(row)>=0
    print(label, row, row[1:].sum(),row.sum(), f'{row[1:].sum()/row.sum():.4%}')
print('Positions 77–79, one-based bins', [next(k for k,a in enumerate(fig,1)if i in a) for i in (77,78,79)])

def wald(label,b,se,pub,events=None):
    z = abs(b)/se
    pv = erfc(z/sqrt(2))
    lo = erfc((abs(b)+.00005)/(se-.00005)/sqrt(2))
    hi = erfc((abs(b)-.00005)/(se+.00005)/sqrt(2))
    print(f'{label}  {b:+.4f} {se:.4f}  P_print={pub} Wald={pv:.7g} rounding_bounds={lo:.7g},{hi:.7g}')
    if events:
        print(f'per unspecified unit HR={exp(b):.5f} Wald95={exp(b-1.96*se):.5f},{exp(b+1.96*se):.5f}')
        # For ordinary model-based Cox information, each event contributes
        # a weighted variance <= range^2/4. Profiling nuisance covariates
        # cannot increase information. Efron and Breslow ties use a total
        # of one variance term per event. Allow the largest rounded SE.
        print(f'min range for {events} events = {2/(sqrt(events)*(se+.00005)):.4f}')
        print(f'SE floors if coded 0/1 or 0–3 = {2/sqrt(events):.5f}, {2/(3*sqrt(events)):.5f}')
        assert 2/(sqrt(events)*(se+.00005))>3

print('Table 4 adjusted estimates, two-sided normal Wald checks. No refit.')
wald('survival nodes', .0938,.0256,'.0003')
wald('survival HER2', .0872,.0388,'.02',29)
wald('survival log ER',-.5158,.2414,'.03')
wald('relapse nodes', .0849,.0266,'.001')
wald('relapse HER2', .1378,.0425,'.001',35)
print('Figure 3 N, panels A/B then C/D, assuming bins match')
print(52+34, 52+11, 'difference',34-11)
print('Patent 4,968,603, cols. 7–8. Unknown-node row in III vs printed total')
print(17+1+2+1,22,'vs 1987 paper',sum(combined['nodes'][-1]))
print('1989 follow-up. Science 244, p.709')
print('positive-node group',101,345,f'{101/345:.4%}', 'printed 27%')
print('integer counts compatible with 27% of 345', [k for k in range(346) if round(k*100/345)==27])
print('with negative-node group added',101+45,345+181, f'{146/526:.4%}')
wald('DFS nodes', .0818,.0214,'<.0001')
wald('DFS HER2', .1142,.0413,'.006')
wald('survival nodes', .0912,.0346,'<.0001')
wald('survival HER2', .0864,.0288,'.045')
print('1989 Table 2, ovarian cases. Check totals against p.711')
for row in [[64,17,6],[44,16,7],[27,10],[36,32,4]]:
    print(row,sum(row))

# Read horizontal steps in the public scan. Axes read independently in PDF
# points. Timing in months. Multiple curves can meet or cross. Return bands
# without guessing a patient history or attaching statistics to unlabeled rows.
axes = {
    'A': (254.0,409.4,525.6,616.0),
    'B': (253.95,398.0,630.65,714.40),
    'C': (423.15,568.7,530.35,615.6),
    'D': (423.15,567.4,629.7,714.0),
}
def bands(page, panel, month, scale, threshold, half=0.28, offset=0):
    x0,x84,y1,y0 = axes[panel]
    center = x0 + offset + month*(x84-x0)/84
    patch = page.get_pixmap(matrix=fitz.Matrix(scale,scale), colorspace=fitz.csGRAY,alpha=False,
                            clip=fitz.Rect(center-half,y1-1.5,center+half,y0-4.0))
    fg = np.frombuffer(patch.samples,dtype=np.uint8).reshape(patch.height,patch.width) <= threshold
    hits = np.flatnonzero(fg.mean(axis=1)>=.68)
    rows = np.split(hits, np.flatnonzero(np.diff(hits)>1)+1)
    centers = [(y0-(patch.y+row.mean()+.5)/scale)/(y0-y1) for row in rows
               if len(row) and len(row)<=1.65*scale]
    return [float(round(v,4)) for v in centers]
print('Figure 3 horizontal bands, 21 months. 3 scales x 3 greys x 3 x-shifts.')
with fitz.open(folder/'article.pdf') as pages:
    page = pages[2]
    for panel in 'ABCD':
        xy = [bands(page,panel,21,s,u,offset=dx) for s in (4,5,7)
              for u in (110,150,190) for dx in (-.20,0,.20)]
        assert all(len(v)==2 for v in xy)
        print(panel,'upper/lower minima',np.min(xy,0),'maxima',np.max(xy,0))
    # Work on the original pixel grid. Axis positions in the same image.
    ref = page.get_images(full=True)[0][0]
    pix = fitz.Pixmap(fitz.csGRAY,fitz.Pixmap(pages,ref))
    x0,y0,x1,y1 = page.get_image_rects(ref)[0]
    assert (pix.width,pix.height)==(1224,1584)
    data = np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width)
    def native(label,t,cut,shift):
        xl,xr,yt,yb = axes[label]
        x = int((xl + (xr-xl)*t/84 - x0)*pix.width/(x1-x0)) + shift
        top,bottom = [(z-y0)*pix.height/(y1-y0) for z in (yt,yb)]
        col = np.median(data[:,x-1:x+2],axis=1)
        ink = np.flatnonzero(col<=cut)
        ink = ink[(ink>top-2)&(ink<top+55)]
        rows = np.split(ink,np.flatnonzero(np.diff(ink)>1)+1)
        assert len(rows)==2
        y = np.array([row.mean()+.5 for row in rows])
        return y,(bottom-y)/(bottom-top)
    times = (21,26,31)
    print('Figure 3B,D. Months, native y-band centres from top and survival.')
    for t in times:
        for lab in 'BD':
            y,v = native(lab,t,160,0)
            print(t,lab,y,np.round(v,5))
    # The 52 comparison patients should have the same survival in both
    # panels. Determine which alignment makes the closest match each time.
    changes = []
    gaps = []
    for u in (100,140,160,205):
        for k in (-1,0,1):
            levels = []
            for t in times:
                y,vals = native('B',t,u,k)
                _,dvals = native('D',t,u,k)
                distances = abs(vals-dvals[0])
                assert distances[0]<distances[1] and min(vals)>dvals[1]+.05
                gaps.append(distances)
                levels.append(y[1])
            assert min(np.diff(levels))>0
            changes.append(levels[-1]-levels[0])
    print('Distance to D upper from B upper / B lower, min and max',
          np.round(np.min(gaps,0),5),np.round(np.max(gaps,0),5))
    print('Observed drop of B lower, pixels, range:', min(changes),max(changes))
    height = (axes['B'][3]-axes['B'][2])*pix.height/(y1-y0)
    # Two drops cost at least two original patients if this is an
    # ordinary unweighted Kaplan-Meier curve with everyone in at time 0.
    for n in (34,52):
        print(f'N={n} two-event floor {2/n:.6f}, {height*2/n:.3f} native pixels')
    for tol in (0,1,2):
        print('Allow',tol,'pixels on each endpoint, fixed axes. Possible total drop',
              min(changes)-2*tol, max(changes)+2*tol)
    print('Scan diagnostic only. At two pixels the apparent discrepancy can disappear.')
