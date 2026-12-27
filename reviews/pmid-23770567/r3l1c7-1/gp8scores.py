"""Aggregate reanalysis from public mutation and coverage counts.
Derive patient probabilities as a mixture, then convolve between patients.
No vendor routines are imported or executed. Inputs have seven categories.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import math

from numba import njit, prange
import numpy as np
from gp8neighbors import no_event


def scale(coverage, calls):
    # A category's relative event count and a person's relative event count
    # are both normalized to the full mutation count. Category seven's
    # coverage equals all bases. Its event count is NOT the sum.
    n = calls.sum()
    N = coverage[-1].sum()
    p = calls.shape[1]
    return (np.ascontiguousarray(np.outer(calls.sum(0)/n,calls.sum(1)/n)*p),
            np.ascontiguousarray(np.outer(coverage[-1]/N,coverage.sum(1)/N)*p))


@njit
def project(T,y,x,denom,weights,exposure,mode):
    # mode 0 = category seven, only when there is no second event
    #      1 = category seven on top regardless of other event
    #      2 = use top ordinal rank as in the printed rule on p.29
    #      3 = category seven in either of the retained positions
    #      4 = no boost
    count = T.shape[1]
    masses = np.empty((count,36))
    scores = np.empty_like(masses)
    observed = 0.
    singleton = np.empty(7)
    zero = np.empty(7)
    mult = np.empty(7)
    ranks = np.empty(7,np.int64)
    events = np.zeros(5,np.int64)
    err = 0.
    for person in range(count):
        for c in range(7):
            n = T[c,person]
            a = 1.+x*weights[person,c]
            b = 2.+denom*exposure[person,c]-a
            if b<=0:
                raise ValueError('invalid effective beta shape')
            q = no_event(n,a,b)
            zero[c] = q
            singleton[c] = q*n*a/(b+n-1) if n else 0.
            mult[c] = max(0.,(1-q)-singleton[c]) if n>1 else 0.
            # Order from smallest probability of one event to largest.
            # At equal probabilities, use the larger category index first.
            i = c
            while i and singleton[c]<=singleton[ranks[i-1]]:
                ranks[i] = ranks[i-1]
                i -= 1
            ranks[i]=c
        if ranks[0]!=6:
            events[0] += 1
        best, runner = -1,-1
        for i in range(7):
            c = ranks[i]
            if y[c,person]:
                if best>=0:
                    runner = c
                    break
                best = c
                if y[c,person]>1:
                    runner = c
                    break
        if best==6:
            events[1 if runner<0 else 2] += 1
        elif runner==6:
            events[3] += 1
        if best==ranks[0]:
            events[4] += 1
        qclear = 1.
        t = 0
        mass_sum = 0.
        for i in range(7):
            u = ranks[i]
            pending = qclear
            for j in range(i,8):
                v = ranks[j] if j<7 else -1
                if i==j:
                    value = mult[u]
                    mass = pending*value
                    pending *= singleton[u]
                elif j==7:
                    value = singleton[u]
                    mass = pending
                else:
                    value = singleton[u]*singleton[v]
                    mass = pending*(singleton[v]+mult[v])
                    pending *= zero[v]
                extra = ((mode==0 and u==6 and v<0) or (mode==1 and u==6) or
                         (mode==2 and i==0) or (mode==3 and (u==6 or v==6)))
                score = (-math.log10(value) if value>0 else math.inf)+(3. if extra else 0.)
                if best==u and runner==v:
                    observed += score
                scores[person,t] = score
                masses[person,t] = mass
                mass_sum += mass
                t += 1
            qclear *= zero[u]
        masses[person,t] = qclear
        scores[person,t] = 0.
        err = max(err,abs(1.-mass_sum-qclear))
    return masses,scores,observed,events,err


@njit
def tail(masses,scores,threshold,bins):
    # Add overflow directly to avoid losing tiny tail probabilities to
    # rounding in 1 - retained mass. Keep the latter for comparison.
    if threshold==0:
        return 1.,1.
    if not math.isfinite(threshold):
        raise ValueError('infinite observed score')
    left = np.zeros(bins)
    left[0] = 1.
    total = 0.
    buf = np.empty_like(left)
    running = np.empty(bins+1)
    running[bins] = 0.
    for person in range(len(masses)):
        buf[:] = 0.
        for s in range(bins-1,-1,-1):
            running[s] = running[s+1]+left[s]
        for j in range(36):
            prob = masses[person,j]
            if not prob:
                continue
            score = scores[person,j]
            shift = bins if score>=threshold else int(.5+bins*(score/threshold))
            total += prob*running[bins-shift]
            for s in range(bins-shift):
                buf[s+shift] += prob*left[s]
        buf,left = left,buf
    return min(1.,total),max(0.,1.-left.sum())


@njit(parallel=True)
def run(indices,T,y,fit,weights,exposure,mode=0,bins=1000):
    results = np.empty((len(indices),9))
    for k in prange(len(indices)):
        g = indices[k]
        m,s,o,e,err = project(T[g],y[g],fit[g,1],fit[g,2],weights,exposure,mode)
        p,sub = tail(m,s,o/1.25,bins)
        results[k,0] = p
        results[k,1] = sub
        results[k,2] = o
        results[k,3:8] = e
        results[k,8] = err
    return results


def adjust(p):
    idx = np.argsort(p)
    out = np.empty_like(p)
    bound = p[idx]*len(p)/np.arange(1,len(p)+1)
    out[idx] = np.minimum(1.,np.minimum.accumulate(bound[::-1])[::-1])
    return out
