"""Independent draws from the uniform fixed-margin null for overlap statistics.
Run pairs.py first. This sampler does not use a Markov chain.
"""
from itertools import combinations
from pathlib import Path
import json, numpy as np
from math import sqrt
cfg=json.loads(Path('sampling.json').read_text(encoding='utf8'))
seed=22759861
N=500000
rng=np.random.default_rng(seed)
big=cfg['dominant']
counts=np.array(cfg['counts'])
G=len(counts)
small=np.arange(G)!=big
labels=np.repeat(np.arange(G,dtype=np.int16)[small],counts[small])
i,j,low,high,high2=np.array(cfg['rules']).T
patterns=cfg['patterns']
tot=sum(t for a,b,t in patterns)
quotas=rng.multinomial(N,[t/tot for a,b,t in patterns])
hits=np.zeros(5,dtype=np.int64)
rb=cfg['names'].index('RB1')
em,fat=map(cfg['names'].index,('EMR3','FAT3'))
# For overlap counts within a pattern, the labels of the sample columns
# are immaterial. Each matrix has the same number of stub orderings in it.
for (a,b,_),want in zip(patterns,quotas):
    start=0
    edges=[]
    for group in (a,b):
        for degree,n in enumerate(group,1):
            for z in range(n):
                edges.extend(combinations(range(start,start+degree),2))
                start+=degree
        if group is a: boundary=start
    assert start==len(labels) and sum(b)==3
    l,r=np.array(edges).T
    # Fill this pattern's full quota before moving on, even if acceptance
    # probabilities differ. Thus rejection cannot alter its mixture weight.
    while want:
        batch=min(10000,max(24,int(want*9)))
        d=rng.permuted(np.broadcast_to(labels,(batch,start)),axis=1)
        d=d[(d[:,l]!=d[:,r]).all(axis=1)][:want]
        n=len(d)
        if not n:continue
        want-=n
        u,v=d[:,l],d[:,r]
        codes=np.minimum(u,v)*G+np.maximum(u,v)
        offset=np.arange(n)[:,None]
        ov=np.bincount((G*G*offset+codes).ravel(),minlength=G*G*n).reshape(n,G,G)
        tp=counts-np.bincount((G*offset+d[:,boundary:]).ravel(),minlength=G*n).reshape(n,G)
        ov[:,big,:]=tp
        ov[:,:,big]=tp
        o=ov[:,i,j]
        assert np.all(o.sum(axis=1)==85+15*3+2*6)
        fewer=np.any(o<=low,axis=1)
        hits+=np.array([fewer.sum(),(fewer|np.any(o>=high,axis=1)).sum(),
                         np.any(o>=high2,axis=1).sum(),(tp[:,rb]<=4).sum(),(ov[:,em,fat]>=2).sum()])
result=dict(draws=N,seed=seed,numpy=np.__version__)
for k,h,ref in zip(('fewer','either','more','rb1_tp53','emr3_fat3'),hits,
                   (cfg['exact_exclusion'],None,None,cfg['cutoff'],0.026654725656)):
    p=h/N
    se=sqrt(p*(1-p)/N)
    if ref is not None:assert abs(p-ref)<5*se
    result[k]=dict(hits=int(h),fraction=p,mc_se=se)
s=json.dumps(result,indent=2)
print(s)
Path('simulation.json').write_text(s+'\n',encoding='utf8')
