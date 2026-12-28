"""Offline, exact numerical controls for the filter. No study or third-party code runs.

Usage: python -I moments.py
"""
from fractions import Fraction as Q

def sg(h):
    # Degree-4 intercept fit. Symmetry eliminates the odd terms.
    t=range(-h,h+1)
    gram=[[Q(sum(k**(2*i+2*j) for k in t)) for j in range(3)]+[Q(i==0)] for i in range(3)]
    for i in range(3):
        gram[i]=[v/gram[i][i] for v in gram[i]]
        for j in range(3):
            if j!=i:gram[j]=[v-gram[j][i]*u for v,u in zip(gram[j],gram[i])]
    w=[sum(gram[i][-1]*k**(2*i) for i in range(3)) for k in t]
    n=2*h+1
    # Source savgol.cpp stores weights for offset k in ((n-k)%n)+1.
    slots={((n-k)%n)+1:v for k,v in zip(t,w)}
    old=[slots[1-k] if k<=0 else slots[2*h-k] for k in t]
    fixed=[slots[1-k] if k<=0 else slots[n+1-k] for k in t]
    assert w==fixed
    def moments(row):
        return [sum(q*k**j for k,q in zip(t,row)) for j in range(5)]
    assert moments(w)==[1,0,0,0,0]
    # Inputs are positive to avoid the post-convolution clamp.
    def ramp(row):return sum(q*(100+k) for q,k in zip(row,t))
    print(f'half width {h}, old constant {sum(old)} ({float(sum(old)):.9f}), old 100+k {float(ramp(old)):.9f}, right slot for +1: {2*h-1} vs {n}')
    print('  old moments',*(str(q) for q in moments(old)))
    print('  fixed constant',sum(w),'fixed 100+k',ramp(w))
    assert sum(old)!=1 and ramp(old)!=100
    # A window ending exactly on the last sample is complete, even if the
    # upper bound used in a half-open loop is equal to vector length.
    size=4*h+1
    i=size-h-1
    assert i+h+1==size
    print('  final complete window, centered unit impulse: source condition predicts 1 (both), polynomial fit',w[h])
    assert w[h]!=1


for h in [5,10]:sg(h)
