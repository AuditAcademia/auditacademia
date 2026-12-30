"""Read centers from centres.csv. Run inside this folder with Python, NumPy and SciPy."""
import csv, math
from itertools import combinations
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.stats import t, rankdata

root = Path(__file__).resolve().parent
def write(name, rows):
    with (root / name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k: f'{v:.8g}' if isinstance(v, float) else v for k,v in r.items()})

# Original embedded raster, pixel centers. Upper and lower tick y and values.
ticks = {'2B':(380,80,660,30),'2E':(1144.5,80,1419,30),
         '4A':(62.5,55,423.5,40),'4C':(681.5,80,1067,30)}
def slope(panel):
    y0,v0,y1,v1 = ticks[panel]
    return (v0-v1)/(y1-y0)
groups, points = {}, []
for row in csv.DictReader((root/'centres.csv').read_text().splitlines()):
    panel, group = row['panel'],row['group']
    y0,v0,*_ = ticks[panel]
    values = []
    for i in range(1,6):
        x,y = row[f'x{i}'],row[f'y{i}']
        value = v0-(float(y)-y0)*slope(panel) if y else None
        if y:
            values.append(value)
        points.append(dict(panel=panel, group=group, marker=i, x=x, y=y,
                           approx_um=round(value,2) if y else '',
                           status='obscured_or_absent' if not y else
                           'overlap_approx' if row['markers']=='overlap' else 'estimated',
                           used=group!='saline_only'))
    groups[panel,group] = np.array(values)
assert sum(p['used'] for p in points)==115 and len(points)==135
write('points.csv', points)

# Exact two-sided rank randomization. Double ranks avoid rounding in comparisons.
def exact(a,b):
    r = np.round(rankdata(np.r_[a,b])*2).astype(int)
    n = len(a)
    ctr = n*(len(r)+1)
    d = abs(r[:n].sum()-ctr)
    choices = [sum(c) for c in combinations(r,n)]
    return sum(abs(z-ctr) >= d for z in choices)/len(choices)

def adjust(p,bh=False):
    ix = np.argsort(p)
    n = len(p)
    raw = np.asarray(p)[ix]
    out = (np.minimum.accumulate((raw*n/np.arange(1,n+1))[::-1])[::-1] if bh else
           np.maximum.accumulate(raw*np.arange(n,0,-1)))
    return np.minimum(1,out[np.argsort(ix)])

# Secondary linear contrasts of independent group means, unequal variances.
def contrast(panel, weights):
    avg=se2=den=0.
    for key,w in weights.items():
        x = groups[panel,key]
        avg += w*x.mean()
        part = w*w*x.var(ddof=1)/len(x)
        se2 += part
        den += part**2/(len(x)-1)
    df = se2**2/den
    se = math.sqrt(se2)
    margin = t.ppf(.975,df)*se
    return dict(mean_delta=avg, ci_low=avg-margin, ci_high=avg+margin,
                welch_df=df, welch_p=2*t.sf(abs(avg/se),df))

pairs = [(p,'L'+str(i),'S'+str(i)) for p in ['2B','2E'] for i in range(5,9)]
pairs += [('4A','LPS','depleted'),('4A','LPS','inhibited'),
          ('4C','WT_L','WT_S'),('4C','KO_L','KO_S')]
rows=[]
for (panel,x,y),stars in zip(pairs,'011100111110'):
    a,b = groups[panel,x],groups[panel,y]
    assert len(a)==len(b)==5
    gap = np.subtract.outer(a,b)
    # Conservative perturbation bounds assuming untied underlying measurements.
    # +/- 2 pixels per marker, 4 pixels relative. Include every U between extremes.
    delta = 4*slope(panel)
    low,high = int((gap>delta).sum()),int((gap>=-delta).sum())
    perm = [sum(c)-15 for c in combinations(range(1,11),5)]
    raw = [sum(abs(z-12.5)>=abs(u-12.5) for z in perm)/252 for u in range(low,high+1)]
    rows.append(dict(panel=panel, first=x, second=y, printed='**' if stars=='1' else 'NS',
        median_a=np.median(a),median_b=np.median(b),median_diff=np.median(a)-np.median(b),
        min_a_minus_max_b=gap.min(), U=(gap>0).sum()+.5*(gap==0).sum(),
        exact_p=exact(a,b),p_low=min(raw),p_high=max(raw), **contrast(panel,{x:1,y:-1})))

def apply(indices,col,name,bh=False):
    vals=adjust([rows[i][col] for i in indices],bh)
    for i,v in zip(indices,vals):
        rows[i][name]=v
for ids in [range(4),range(4,8),range(8,10),range(10,12)]:
    apply(ids,'exact_p','holm_panel')
for ids in [range(8),range(8,12)]:
    for col in ['exact_p','p_low','p_high','welch_p']:
        apply(ids,col,'holm_figure_'+col)
apply(range(12),'exact_p','holm_all')
apply(range(12),'exact_p','BH_all',True)
write('comparisons.csv',rows)
for row in rows:
    print(row['panel'],row['first'],row['second'],*[round(row[k],5) for k in
          ('median_diff','min_a_minus_max_b','U','exact_p','holm_panel','holm_figure_exact_p','holm_all','BH_all','p_low','p_high','holm_figure_welch_p')])

extra=[]
for panel in ['2B','2E']:
    # Slope in the LPS minus control difference per equal log10 step.
    w={}
    for i in range(5,9):
        w['L'+str(i)]=(i-6.5)/5
        w['S'+str(i)]=-(i-6.5)/5
    extra.append(dict(panel=panel,question='linear dose trend',**contrast(panel,w)))
extra.append(dict(panel='4C',question='interaction WT response minus KO response',
                  **contrast('4C',{'WT_L':1,'WT_S':-1,'KO_L':-1,'KO_S':1})))
for r,p in zip(extra,adjust([q['welch_p'] for q in extra])):
    r['holm_secondary_3']=p
    print(r)
write('secondary.csv',extra)

# Exact stratified rank test for a common direction across doses, no trend assumption.
# Each independent block is one dose in one strain. Conditions on pooled ranks by block.
omni=[]
for panel in ['2B','2E']:
    counts = Counter({0:1})
    obs=0
    for p,x,y in pairs:
        if p!=panel:
            continue
        rr = np.rint(2*rankdata(np.r_[groups[p,x],groups[p,y]])).astype(int)
        obs += sum(rr[:5])-55
        null=Counter(sum(z)-55 for z in combinations(rr,5))
        new=Counter()
        for u,c in counts.items():
            for v,m in null.items():
                new[u+v] += c*m
        counts = new
    num=sum(m for u,m in counts.items() if abs(u)>=abs(obs))
    den=sum(counts.values())
    assert den==252**4
    omni.append(dict(panel=panel, extreme=num, assignments=den, exact_p=num/den))
for r,p in zip(omni,adjust([q['exact_p'] for q in omni])):
    r['holm_two_strains']=p
    print(r)
write('overall.csv',omni)
