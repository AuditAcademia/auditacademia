"""Figure 3. Exact conditional tails for each unordered gene pair.
Python 3.10+, standard library. Run beside figure3.csv, then run sample.py.
Rows here are genes. Column positions are exchangeable only under the
specified null. The original MuSiC analysis settings are unknown.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, prod
from fractions import Fraction as F
import csv, json

def load():
    with open('figure3.csv',encoding='utf8') as f:
        r=csv.reader(f)
        names=next(r)[1:]
        cols=[tuple(map(int,x[1:])) for x in r]
    assert len(cols)==316 and len(names)==12
    return names,cols

def state(cols):
    sums=tuple(map(sum,zip(*cols)))
    hist=Counter(map(sum,cols))
    assert max(hist)<=4
    return sums,tuple(hist[i] for i in range(1,5))

# h[j-1] = number of columns needing j more marks. A row chooses
# k[j-1] of these. Every subset within a class has the same completion count.
@lru_cache(None)
def choices(h,n):
    if n<0 or n>sum(h): return ()
    if n>sum(h)//2:
        return tuple((tuple(a-b for a,b in zip(h,k)),w) for k,w in choices(h,sum(h)-n))
    a,b,c,d=h
    out=[]
    for l in range(min(n,d)+1):
        for k in range(min(n-l,c)+1):
            m=n-l-k
            for j in range(max(0,m-a),min(b,m)+1):
                i=m-j
                out.append(((i,j,k,l),comb(a,i)*comb(b,j)*comb(c,k)*comb(d,l)))
    return tuple(out)

def reduce_h(h,k):
    a,b,c,d=h
    i,j,l,m=k
    return (a-i+j,b-j+l,c-l+m,d-m)

@lru_cache(None)
def ways(rows,h):
    if not rows: return int(not any(h))
    if rows[0]>sum(h) or any(h[len(rows):]): return 0
    if not h[1] and not h[2] and not h[3]:
        n=h[0]
        v=1
        for x in rows:
            v*=comb(n,x)
            n-=x
        return v
    return sum(w*ways(rows[1:],reduce_h(h,k)) for k,w in choices(h,rows[0]))

# If special columns in a class were hit by the first row, the number
# also hit by the next row has integer hypergeometric weights.
@lru_cache(None)
def overlap_hist(h,special,n):
    result=[1]
    for a,b,m in zip(h,special,n):
        if not m: continue
        row=[comb(b,i)*comb(a-b,m-i) for i in range(min(m,b)+1)]
        if len(row)==1:
            result=[x*row[0] for x in result]
        else:
            old=result
            result=[0]*(len(old)+len(row)-1)
            for i,x in enumerate(old):
                for j,y in enumerate(row): result[i+j]+=x*y
    return tuple(result)

def dist(sums,h,i,j):
    # Place the largest row first. Its marked columns drop one class.
    # For pairs not involving that row, next place i and j in turn.
    big=sums.index(max(sums))
    if sums[i]<sums[j]: i,j=j,i
    rest=tuple(sorted((s for t,s in enumerate(sums) if t not in {big,i,j}),reverse=True))
    states=Counter()
    for k,w in choices(h,sums[big]):
        g=reduce_h(h,k)
        if i==big:
            states[g,k[1:]+(0,)]+=w
        else:
            for z,v in choices(g,sums[i]):
                states[reduce_h(g,z),z[1:]+(0,)]+=w*v
    counts=[0]*(sums[j]+1)
    for (g,marked),weight in states.items():
        for b,_ in choices(g,sums[j]):
            n=ways(rest,reduce_h(g,b))
            if not n: continue
            mass=weight*n
            for t,part in enumerate(overlap_hist(g,marked,b)):
                counts[t]+=mass*part
    return counts

def tail(d,x): return F(sum(d[:x+1]),sum(d))

def exclusion_union(sums,h,thresholds):
    # For this panel only pairs involving the dominant gene can cross the
    # observed exclusion threshold. Count the complement. A column initially
    # left unmarked by that gene stays in a separate class until exhausted.
    big=sums.index(max(sums))
    order=tuple(sorted((v,thresholds[i]) for i,v in enumerate(sums) if i!=big))[::-1]
    @lru_cache(None)
    def ok(t,a,b):
        if t==len(order): return int(not any(a) and not any(b))
        n,limit=order[t]
        total=0
        for x in range(max(0,n-sum(b),limit+1),n+1):
            for u,w in choices(a,x):
                left=reduce_h(a,u)
                for v,z in choices(b,n-x):
                    total+=w*z*ok(t+1,left,reduce_h(b,v))
        return total
    safe=0
    for k,w in choices(h,sums[big]):
        safe+=w*ok(0,k[1:]+(0,),tuple(i-j for i,j in zip(h,k)))
    return 1-F(safe,ways(tuple(sorted(sums,reverse=True)),h))

def pair_check(cols,idx,rb):
    counts,h=state(cols)
    d=dist(counts,h,idx,rb)
    assert sum(d)==ways(tuple(sorted(counts,reverse=True)),h)
    return tail(d,sum(c[idx]*c[rb] for c in cols))

def main():
    names,cols=load()
    counts,h=state(cols)
    big=names.index('TP53')
    rb=names.index('RB1')
    rest=tuple(sorted([n for t,n in enumerate(counts) if t!=big],reverse=True))
    total=ways((counts[big],)+rest,h)
    print('Row sums', counts,'positive degree histogram',h,flush=True)
    print('Distinct labeled matrices',total,flush=True)
    by_size={}
    pairs={}
    for i,j in combinations(range(len(names)),2):
        key=tuple(sorted([counts[i],counts[j]]))
        if key not in by_size: by_size[key]=dist(counts,h,i,j)
        d=by_size[key]
        assert sum(d)==total
        x=sum(col[i]*col[j] for col in cols)
        pairs[i,j]=(d,x,tail(d,x),F(sum(d[x:]),total))
    exc=min(p[2] for p in pairs.values())
    co=min(p[3] for p in pairs.values())
    cut=min(exc,co)
    assert cut==exc
    limits={}
    rules=[]
    with open('pairs.csv','w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['gene_a','gene_b','overlap','expected_overlap','p_fewer','p_more',
                    'at_most_for_min_p','at_least_for_min_p','at_least_for_min_concurrence'])
        for (i,j),(d,x,lo,hi) in pairs.items():
            low=max((t for t,m in enumerate(d) if m and tail(d,t)<=cut),default=-1)
            def upper(z):return min((t for t,m in enumerate(d) if m and F(sum(d[t:]),total)<=z),default=len(d))
            high=upper(cut)
            secondary=upper(co)
            if low>=0:
                assert big in (i,j)
                limits[j if i==big else i]=low
            expect=F(sum(i*v for i,v in enumerate(d)),total)
            w.writerow([names[i],names[j],x,float(expect),float(lo),float(hi),low,high,secondary])
            rules.append([i,j,low,high,secondary])
            if lo==exc or hi==co:
                print('Minimum',names[i],names[j],x,float(expect),float(lo),float(hi))
    print('Fewer overlaps cutoff', {names[k]:v for k,v in limits.items()})
    exact=exclusion_union(counts,h,{i:limits.get(i,-1) for i in range(len(names))})
    print('Exact family probability for exclusion only',float(exact))
    print('Either direction, min exact pair probability',float(cut))
    print('Concurrence only, min exact pair probability',float(co))
    print('Only two row totals fixed, RB1/TP53',sum(comb(299,i)*comb(17,6-i) for i in range(5))/comb(316,6))
    # Probability weights of patterns of residual column sizes after TP53.
    patterns=[]
    for k,w in choices(h,counts[big]):
        g=reduce_h(h,k)
        mass=w*ways(rest,g)
        if mass: patterns.append([list(k[1:]+(0,)),[i-j for i,j in zip(h,k)],mass])
    assert sum(p[-1] for p in patterns)==total
    with open('sampling.json','w',encoding='utf8') as f:
        json.dump(dict(names=names,counts=counts,dominant=big,patterns=patterns,rules=rules,
                       exact_exclusion=float(exact),cutoff=float(cut)),f,indent=1)
        f.write('\n')
    # Adding marks to TP53 only. Columns are exchangeable within each class here.
    a=[i for i,c in enumerate(cols) if c[rb] and not c[big]]
    b=[i for i,c in enumerate(cols) if sum(c)>0 and not c[big] and not c[rb]]
    e=[i for i,c in enumerate(cols) if sum(c)==0]
    assert [len(a),len(b),len(e)]==[2,1,14]
    with open('sensitivity.csv','w',newline='',encoding='utf8') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['added_tp53','in_rb1_only','in_other_nonempty','in_empty','assignments','p_fewer'])
        for n in (0,1,4):
            weights=0
            for ra in range(min(n,2)+1):
                for lb in range(min(n-ra,1)+1):
                    ne=n-ra-lb
                    c=[list(u) for u in cols]
                    for t in (a[:ra]+b[:lb]+e[:ne]):c[t][big]=1
                    p=pair_check(c,big,rb)
                    w=comb(2,ra)*comb(14,ne)
                    weights+=w
                    out.writerow([n,ra,lb,ne,w,float(p)])
                    print('Add',n,ra,lb,ne,w,float(p),flush=True)
            assert weights==comb(17,n)
if __name__=='__main__': main()
