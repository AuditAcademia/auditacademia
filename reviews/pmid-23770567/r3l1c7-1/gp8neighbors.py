"""Reconstruct the selected background counts. Independent numerical formulas.
Requires the data reader in gp8data.py, Numpy, Numba and pandas.
"""
import math
import numpy as np
from numba import njit, prange, get_num_threads, set_num_threads
set_num_threads(min(get_num_threads(), 6))


@njit
def log_ratio(b, a):
    # log Gamma(b+a) - log Gamma(b) without subtracting large log factorials
    d = 0.
    while b < 20:
        d -= math.log1p(a/b)
        b += 1
    r = 1/b
    t = 1/(a+b)
    def remainder(x):
        return x/12 - x**3/360 + x**5/1260 - x**7/1680 + x**9/1188
    return (a*math.log(b) + (a+b-.5)*math.log1p(a/b) - a
            + remainder(t) - remainder(r) + d)


@njit
def no_event(n, a, b):
    if n <= 0:
        return 1.
    return math.exp(log_ratio(b,a) - log_ratio(b+n,a))


@njit
def tails(k, n, x, total):
    """CDF at k and the excluded atom p(k) for the p. 25 predictive check."""
    a, b = x+1., total-x+1.
    m = no_event(n,a,b)
    f = m
    for v in range(k):
        m *= (n-v)*(v+a)/((v+1.)*(b+n-v-1.))
        f += m
    return min(f,1.), m


@njit(parallel=True)
def nearest(z, reverse=False):
    # O(G^2) comparisons, keep the nearest 50. Stable for equal distances.
    n = len(z)
    rank = np.empty((n,50),np.int32)
    for g in prange(n):
        distances = np.empty(50)
        distances[:] = np.inf
        filled = 0
        for step in range(n):
            h = n-1-step if reverse else step
            if h==g:
                continue
            r = 0.
            common = 0
            for c in range(z.shape[1]):
                diff = z[g,c]-z[h,c]
                if math.isfinite(diff):
                    r += diff*diff
                    common += 1
            dist = r/common if common else np.inf
            if filled >= 50 and dist >= distances[49]:
                continue
            i = min(filled,49)
            while i>0 and dist<distances[i-1]:
                distances[i] = distances[i-1]
                rank[g,i] = rank[g,i-1]
                i -= 1
            distances[i] = dist
            rank[g,i] = h
            filled += 1
    return rank


@njit
def backgrounds(order, counts, bases, inclusive=False):
    n = len(order)
    fits = np.empty((n,3),np.int64)
    for g in range(n):
        u = counts[g,1]+counts[g,2]
        v = bases[g,1]+bases[g,2]
        obs, denom, members = u, v, 0
        for h in order[g]:
            k = counts[h,1]+counts[h,2]
            ntr = bases[h,1]+bases[h,2]
            f, atom = tails(k,ntr,u,v)
            if min(f,1-f+(atom if inclusive else 0.)) < .025:
                break
            obs += k
            denom += ntr
            members += 1
        fits[g,0] = members
        fits[g,1] = obs
        fits[g,2] = denom
    return fits


def neighbors(cov, reverse=False):
    mat = np.ascontiguousarray(cov.to_numpy(),dtype=float)
    z = (mat - np.nanmean(mat,axis=0))/np.nanstd(mat,axis=0,ddof=1)
    return nearest(z,reverse)
