"""Local reversible parsimony check for published Table 2.
Run python -I -X utf8 neighbors.py source. Uses only the yes/no table.
No historical program, sequencing records or external code are executed.
"""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
from functools import lru_cache
from collections import Counter
from itertools import combinations
from lxml import html
import sys
import numpy as np

folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent / 'source'
table = folder/'NIHMS402795-supplement-3.zip'
assert sha256(table.read_bytes()).hexdigest() == '9856a6f62c37ae8507711e421b55bd62f5d28cbf5be2a4cfa393b7baaf7e4778'
with ZipFile(table) as z:
    trs=html.fromstring(z.read('supplement/summary.html')).xpath('//tr')
data=np.array([[v.get('bgcolor')=='Blue' for v in t.xpath('./td')[5:34]]
               for t in trs if len(t.xpath('./td'))==35])
assert data.shape==(710,29) and data.sum()==2631
times=np.array([float(x.text_content().strip()[:-1]) for x in trs[2].xpath('./th|./td')[5:34]])
# Column -1 denotes a synthetic all-absent ancestor as an outgroup.
mask=(1<<710)-1
marks={i:int.from_bytes(np.packbits(data[:,i],bitorder="little").tobytes(),"little") for i in range(29)}
marks[-1]=0

# Represent each descendant group as a sorted tuple. The ancestor is
# joined to the final Fitch score, not one of the 29 sampled leaves.
def merge(*children):
    return tuple(sorted(children,key=smallest))
def smallest(node):
    return node if isinstance(node,int) else smallest(node[0])

def source_tree(X,Y):
    c1=(4,(5,(6,7)))
    c2=((11,(12,13)),(14,(15,(16,17))))
    c3=(18,(19,Y))
    later=replace(replace(X,40,c2),41,c3)
    return (0,(1,((2,3),(c1,later))))

def replace(tree,key,value):
    if tree==key:return value
    if isinstance(tree,int):return tree
    return merge(*(replace(t,key,value) for t in tree))

# The visible topology contains two polytomies, with 4 and 5 children.
def refinements(items):
    if len(items)==1:
        yield items[0]
        return
    for size in range(len(items)-1):
        for extra in combinations(items[1:],size):
            left=(items[0],)+extra
            right=tuple(x for x in items if x not in left)
            for a in refinements(left):
                for b in refinements(right):
                    yield merge(a,b)

X=((8,9),10,40,41)
Y=(20,21,22,23,(24,(25,(26,(27,28)))))
visible=source_tree(X,Y)

def sankoff(tree):
    # Costs conditional on each of the two possible states.
    if isinstance(tree,int):
        v=data[:,tree].astype(int)
        return v,1-v
    a,b=np.sum([sankoff(t) for t in tree],axis=0)
    return np.minimum(a,b+1),np.minimum(a+1,b)

@lru_cache(20000)
def fitch(node):
    if isinstance(node,int):
        ones=marks[node]
        return mask ^ ones,ones,0
    a,b,c=fitch(node[0]);d,e,f=fitch(node[1])
    g,h=a&d,b&e
    switch=mask ^ (g|h)
    return g|switch,h|switch,c+f+switch.bit_count()

def score(tree):
    a,b,c=fitch(tree)
    return c+(mask ^ a).bit_count()

def nni(node):
    if isinstance(node,int):return
    for i in range(2):
        child,sister=node[i],node[1-i]
        if isinstance(child,int):continue
        a,b=child
        yield merge(a,merge(sister,b))
        yield merge(b,merge(sister,a))
        for new_child in nni(child):
            yield merge(new_child,sister)

def splits(tree):
    if isinstance(tree,int):return frozenset({tree}),set()
    parts,children=zip(*(splits(v) for v in tree))
    leaves=frozenset.union(*parts)
    return leaves, set.union(*children)|{leaves}

# Dates on tied binary refinements, allowing inferred zero-mark edges
# to have nonnegative duration. Disjoint child sets have no unknown
# order supplied by the supplementary table except for the figure itself.
from scipy.optimize import minimize

@lru_cache(1024)
def common(S):
    return int(data[:,tuple(S)].all(axis=1).sum())

def dated(tree):
    clades=splits(tree)[1]
    keys=sorted(clades, key=lambda x:(-len(x),tuple(sorted(x))))
    parents={s:min((a for a in keys if s<a), key=len,default=None) for s in keys}
    tips=[frozenset([i]) for i in range(29)]
    for i,k in enumerate(tips):
        parents[k]=min((a for a in keys if k<a),key=len)
    rows=keys+tips
    n=np.array([common(k)-(common(parents[k]) if parents[k] is not None else 0) for k in rows])
    assert int(n.sum())==736 and n.min()>=0
    assert all(n[i]==0 for i,k in enumerate(keys) if k not in visible_splits)
    speed=np.array([min(k)>=26 for k in rows])
    groups=np.stack([~speed,speed]).astype(float)
    change=np.array([[int(k==j)-int(parents[k]==j)for j in keys]for k in rows])
    t0=np.r_[np.zeros(len(keys)),times]
    # Stable feasible start based entirely on observed tip times.
    seed={None:0.}
    for k in keys: seed[k]=.5*(seed[parents[k]]+min(times[list(k)]))
    x0=np.array([seed[k]for k in keys])
    def objective(x):
        lengths=np.maximum(t0+change@x,1e-10)
        rates=(groups@n)/(groups@lengths)
        mu=lengths*(groups.T@rates)
        return (mu-n*np.log(mu)).sum(),change.T@(groups.T@rates-n/lengths)
    floor=np.where(n>0,1e-7,0.)
    opt=minimize(objective,x0,method="SLSQP",jac=True,options={'ftol':1e-9,'maxiter':1000},
                 constraints={'type':'ineq','fun':lambda x:t0+change@x-floor,
                              'jac':lambda x:change})
    if not opt.success:raise RuntimeError(opt.message)
    assert (t0+change@opt.x).min() > -1e-7
    d=dict(zip(keys,opt.x))
    # MRCA of C1 and C2+C3; C2 versus C3; common ancestor of 9 positive tips.
    dates=[d[frozenset(range(4,29))],d[frozenset(range(11,29))],d[frozenset(range(20,29))]]
    return [1000*x for x in dates]+[opt.fun]

visible_splits=splits(visible)[1]
def main():
    print("Reversible two-state score with all-absent ancestral outgroup")
    print("Unresolved four/five-way splits, Sankoff score",sankoff(visible)[0].sum())
    xs=list(refinements(X));ys=list(refinements(Y))
    opts={source_tree(x,y) for x in xs for y in ys}
    assert len(opts)==1575
    costs=Counter(score(v) for v in opts)
    print("Binary refinements",len(xs),"x",len(ys))
    print("Resolved scores",sorted(costs.items()))
    best=min(costs)
    print("Best score",best)
    near={}
    for v in opts:
        for u in nni(v):
            if u not in near:near[u]=score(u)
    print("Unique candidates in union of one-step neighborhoods (includes refinements)",len(near))
    print("All refinements are in that union",opts.issubset(near))
    print("Neighbor scores",sorted(Counter(near.values()).items()))
    assert opts.issubset(near)
    ties=[v for v in near if near[v]<=best]
    assert set(ties).issubset(opts)
    outsiders={v:s for v,s in near.items() if v not in opts}
    mn=min(outsiders.values())
    print("Other topologies",len(outsiders),"minimum score",mn)
    print("Equally good or better trees changing a visible split",sum(s<=best for s in outsiders.values()))
    alternatives=[v for v,s in outsiders.items() if s==mn]
    print("Near ties",len(alternatives))
    print("Displaced split indices (first, last inclusive), count")
    print(sorted(Counter((min(s),max(s)) for u in alternatives for s in visible_splits-splits(u)[1]).items()))
    print("Independent Sankoff checks")
    # Confirm all refinements and all closest alternatives with an
    # independent dynamic program on arrays instead of Fitch bit sets.
    for u in list(opts)+alternatives:
        assert int(sankoff(u)[0].sum())==near[u]
    print("Sankoff checks passed",len(opts)+len(alternatives))
    assert all(frozenset(range(11,29)) in splits(u)[1] for u in ties)
    print("C2+C3 group present in all best refinements",len(ties))
    # Hold the curated membership marks and the main branch groups fixed.
    dates=np.array([dated(v) for v in ties])
    assert len(dates)==315
    print("All tied resolutions give 736 irreversible changes")
    print("Range of conditional clock estimates, generations")
    for i,title in enumerate(["C1 vs C2+C3","C2 vs C3","Positive tips' common ancestor"]):
        print(title,round(float(dates[:,i].min()),2),round(float(dates[:,i].max()),2))
    print("Twice log-likelihood range",round(float(2*np.ptp(dates[:,3])),5))
if __name__=='__main__':
    main()
