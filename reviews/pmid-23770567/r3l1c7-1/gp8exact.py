"""Second check using independent enumeration and polynomial products.
Enumerate all 3^7 states per sample for selected genes. Compute P(0)
from a Beta ratio via SciPy. Reduce state vectors to ranked pairs, weight
their point masses, and multiply the polynomials (numpy convolve).
"""
import itertools
import numpy as np
from scipy.special import betaln
from scipy.stats import false_discovery_control as bh


def cross(T, y, Nall, nall, background, rank_mode, bins=1000):
    # Axes are subject and unsorted original category.
    subj = nall.sum(axis=0)
    norm = Nall[-1]
    xs = background[1]*(nall.sum(axis=1)/subj.sum())*(subj/subj.mean())[:,None]
    Ns = background[2]*(Nall.sum(axis=1)/norm.sum())*(norm/norm.mean())[:,None]
    a = xs+1.
    b = Ns-xs+1.
    t = T.T.astype(float)
    z = np.exp(betaln(a,b+t)-betaln(a,b))
    one = np.where(t>0,np.exp(betaln(a+1,b+t-1)-betaln(a,b))*t,0.)
    many = np.where(t>=2,np.maximum(1-z-one,0),0.)
    priority = np.argsort(-one,kind='stable',axis=1)
    m = len(t)
    def sort(a):
        return np.take_along_axis(a,priority,axis=1)
    frequencies = np.stack([sort(z),sort(one),sort(many)],axis=2)
    states = np.array(list(itertools.product(range(3),repeat=7)))
    probs = np.ones((m,len(states)))
    for j in range(7):
        probs *= frequencies[:,j,:][:,states[:,j]]

    def degree(counts):
        # Count ranks from low to high. Degree = last occupied rank and
        # last rank still occupied after removing its final observation.
        seq = (counts[:,::-1].cumsum(1)>0).sum(1)
        rem = (counts[:,::-1].cumsum(1)>1).sum(1)
        return seq*8+rem

    codes = degree(states)
    observed = degree(sort(y.T))
    pm = np.stack([np.bincount(codes,weights=row,minlength=64) for row in probs])
    penalties = np.zeros_like(pm)
    with np.errstate(divide='ignore'):
        for code in np.unique(codes[codes>0]):
            u,v = divmod(code,8)
            if u==v:
                val = frequencies[:,u-1,2]
            elif not v:
                val = frequencies[:,u-1,1]
            else:
                val = frequencies[:,u-1,1]*frequencies[:,v-1,1]
            if rank_mode==2:
                penalty = 3*int(u==7)
            else:
                penalty = 3*(priority[:,u-1]==6)*int(rank_mode==1 or v==0)
            penalties[:,code] = penalty - np.log10(val)
    scale = penalties[np.arange(m),observed].sum()/(1.25*bins)
    assert scale>0 and np.isfinite(scale)
    idx = np.floor(.5+np.minimum(penalties/scale,bins)).astype(int)
    hist = np.array([1.])
    for c,w in zip(idx,pm):
        factor = np.bincount(c,weights=w,minlength=bins+1)
        hist = np.convolve(hist,factor)[:bins]
    return 1.-hist.sum()


def confirm(symbols, data, background, runs):
    cov,expected,T,y,bases,counts,Nall,nall = data
    print('Independent enumeration by subject, 2187 states. Column order is',
          'category seven alone, leading category seven, highest rank.')
    for name in symbols:
        g = cov.index.get_loc(name)
        pvals = [cross(T[g],y[g],Nall,nall,background[g],mode) for mode in range(3)]
        original = [runs[i][g,0] for i in range(3)]
        print(name, ' '.join('%.9g'%x for x in pvals),
              'max absolute difference %.4g'%max(np.abs(np.subtract(pvals,original))))
        assert np.allclose(pvals,original,atol=2.e-7,rtol=.002)
    for m,r in enumerate(runs[:3]):
        q = bh(r[:,0])
        print('Independent adjusted list, mode',m,','.join(sorted(cov.index[q<=.10])))
