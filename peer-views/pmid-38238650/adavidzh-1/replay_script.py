"""Offline, Python 3.10+. No external packages. See README.md for sources and scope."""
import sys
from collections import Counter
from csv import DictReader
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path

def fisher(a,n,b,m):
    # Two-sided probability ordering with margins fixed. Use exact integer weights.
    good=a+b
    weights={k:comb(n,k)*comb(m,good-k) for k in range(max(0,good-m),min(n,good)+1)}
    return Fraction(sum(w for w in weights.values() if w<=weights[a]),sum(weights.values()))

def conditional(patient_rows):
    # Hold both margins fixed separately for each patient. Each possible assignment
    # of that patient's observed signature count to their lesions has equal weight.
    hist=Counter({0:1})
    informative=[]
    for i,growths in patient_rows.items():
        n=len(growths)
        a=sum(u for u,v in growths)
        b=sum(v for u,v in growths)
        if 0<a<n and 0<b<n: informative.append(i)
        new=Counter()
        for j in range(max(0,b+a-n),min(a,b)+1):
            ways=comb(a,j)*comb(n-a,b-j)
            for k,w in hist.items():
                new[k+j]+=ways*w
        hist=new
    observed=sum(u*v for vv in patient_rows.values() for u,v in vv)
    mean=Fraction(sum(k*v for k,v in hist.items()),sum(hist.values()))
    tail=Fraction(sum(v for k,v in hist.items() if k<=observed),sum(hist.values()))
    print('  Informative IDs',informative,'observed overlap',observed,'expected',mean,
          'P(overlap <= observed)',tail,'(exploratory, exchangeability assumed)')
    return hist

data=Path(sys.argv[1]).read_bytes().replace(b'\r\n',b'\n')
print('counts.csv SHA256 (LF)',sha256(data).hexdigest())
assert sha256(data).hexdigest()=='0a746fb5075e7e58842141e32759854aab1b3bbb789ae0ef510d24c3e99e6ad6'
rows=list(DictReader(data.decode().splitlines()))
pt={}
lesions={}
for r in rows:
    i=int(r['study_id'])
    case=int(r['T1_APC_count'])>0
    a=int(r['stool']) if r['stool'] else None
    calls=sum(int(r[k])>0 for k in ['SBS88','ID18'] if r[k])
    b=int(calls>0) if r['T2_WGS_n'] else None
    pt[i]=(case,a,b,calls)
    g=[tuple(map(int,s.split(':')[1])) for s in r['S2_WGS_growths'].split()]
    assert len(g)==int(r['T2_WGS_n'] or 0)
    if g:
        assert any(v for u,v in g)==bool(b)
        lo,hi=sorted(int(r[k]) for k in ['SBS88','ID18'])
        if not hi<=sum(v for u,v in g)<=hi+lo:
            print('ID',i,'Table 2 positive growth count range',hi,hi+lo,
                  'vs supplemental Table 2',sum(v for u,v in g))
        if case: lesions[i]=g
    if (r['T1_APC_count'],r['T1_growths'])!=(r['S2_APC_count'],r['S2_growths']):
        print('ID',i,'APC-compatible, Table 1',r['T1_APC_count']+'/'+r['T1_growths'],
              'vs supplemental Table 2',r['S2_APC_count']+'/'+r['S2_growths'])
assert len(pt)==29 and len(lesions)==18
print('Counts of people with both tests in order: both+, stool only, WGS only, neither')
for flag in [True,False]:
    c=Counter((a,b) for group,a,b,k in pt.values() if group==flag)
    print('Cases' if flag else 'Controls',[c[v] for v in [(1,1),(1,0),(0,1),(0,0)]],
          'incomplete',sum(w for v,w in c.items() if None in v))
print('Dual-positive case IDs and counts of distinct signature types',
      {i:k for i,(group,a,b,k) in pt.items() if group and a and b})
for name,fn in [('stool',lambda a,b:a),('WGS',lambda a,b:b),
                ('either',lambda a,b:a or b),('both',lambda a,b:a and b)]:
    values=[]
    for flag in [True,False]:
        hits=[fn(a,b) for group,a,b,k in pt.values() if group==flag
              and (name in ('stool','WGS') or None not in (a,b))]
        measured=[v for v in hits if v is not None]
        values.extend([sum(measured),len(measured)])
    prob=fisher(*values)
    a,n,b,m=values
    print(f'{name:7} {a}/{n} vs {b}/{m}, two-sided Fisher p={float(prob):.8f}')
    if name=='stool':
        from math import erfc, sqrt
        upper=sum(comb(n,k)*comb(m,a+b-k) for k in range(a,min(n,a+b)+1))
        chi2=(n+m)*(a*m-b*n)**2/(n*m*(a+b)*(n+m-a-b))
        print('  One-sided Fisher upper tail', upper/comb(n+m,a+b), 'Pearson uncorrected',erfc(sqrt(chi2/2)))
    if name=='either': print('  Four-comparison Bonferroni illustration only',float(min(1,4*prob)))
print('Possible either-positive totals if all 29 had both tests')
for flag in [True,False]:
    r=[(a,b) for group,a,b,k in pt.values() if group==flag]
    print('Cases' if flag else 'Controls',sum(1 in v for v in r),'to',
          sum(v!=(0,0) for v in r),'of',len(r))
print('If all missing results were negative, Fisher p',float(fisher(13,20,2,9)))
print('If only the missing control result were positive, Fisher p',float(fisher(13,20,3,9)))
print('Growth counts in order: both+, compatible only, WGS only, neither')
for hypothetical in [None,0,2]:
    tmp={i:list(g) for i,g in lesions.items()}
    if hypothetical is not None:
        u,v=tmp[6][hypothetical]
        assert v==0
        tmp[6][hypothetical]=(u,1)
    c=Counter(pair for g in tmp.values() for pair in g)
    scenario='As shaded' if hypothetical is None else f'ID 6 T{hypothetical+1} also positive'
    print(scenario,[c[v] for v in [(1,1),(1,0),(0,1),(0,0)]])
    hist=conditional(tmp)
    if hypothetical is None:
        assert hist=={1:48,2:48,3:12}
        print('Only observed overlap in study ID(s)',[i for i,g in tmp.items() if (1,1) in g])
