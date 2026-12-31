"""Secondary results of the audit, re-derived with separate code."""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from recheck_audit import R,names,X,Y,Z,P,split,full
from math import log10
def disc(V): return sum(1 for i in range(31) for j in range(i) if (V[i]-V[j])*(Z[i]-Z[j])<0)
s,ic=0.532638064,-7.610810165
for tag,V in(("100p",[x*(y+2) for x,y in zip(X,Y)]),("100000p",[x*(y+5) for x,y in zip(X,Y)]),("N/8",[(x-log10(8))*y for x,y in zip(X,Y)]),("N/80",[(x-log10(80))*y for x,y in zip(X,Y)]),("log ratio y-x",[y-x for x,y in zip(X,Y)]),("OLS residual",[y-ic-s*x for x,y in zip(X,Y)])):
    g,b=split(list(zip(names,V)));print(f"score {tag}: reversed pairs {disc(V)}, split {31-len(g)}/{len(g)}, labels changed {len(g^full)}")
def w(rows,k):
    W=[(10**y)**k for _,y,_ in rows];t=sum(W);a=sum(q*r[0] for q,r in zip(W,rows))/t;b=sum(q*r[1] for q,r in zip(W,rows))/t
    xy=sum(q*(r[0]-a)*(r[1]-b) for q,r in zip(W,rows));xx=sum(q*(r[0]-a)**2 for q,r in zip(W,rows));yy=sum(q*(r[1]-b)**2 for q,r in zip(W,rows))
    return xy*xy/xx/yy,[q/t for q in W]
for k in(0,1,2):
    r2,sh=w(P,k);i=[q[2] for q in P].index("BCC");print(f"pooled weights p^{k}: R2 {100*r2:.2f}%, BCC share {100*sh[i]:.2f}%, R2 without BCC {100*w([q for q in P if q[2]!='BCC'],k)[0]:.2f}%")
def two(rows):
    A=[(1,log10(r[2]),log10(r[3])) for r in rows];y=[log10(r[1]) for r in rows]
    M=[[sum(a[i]*a[j] for a in A) for j in range(3)]+[sum(a[i]*t for a,t in zip(A,y))] for i in range(3)]
    for i in range(3):
        M[i]=[v/M[i][i] for v in M[i]]
        for j in range(3):
            if j!=i: M[j]=[a-M[j][i]*b for a,b in zip(M[j],M[i])]
    c=[m[3] for m in M];rss=lambda c:sum((t-sum(p*q for p,q in zip(a,c)))**2 for a,t in zip(A,y))
    def F(bs,bd):
        i=sum(t-bs*a[1]-bd*a[2] for a,t in zip(A,y))/len(A);return ((rss([i,bs,bd])-rss(c))/2)/(rss(c)/(len(A)-3))
    return c,F(1,1),F(1,3)
c,f11,f13=two([r for r in R if r[3]>0]);print(f"two predictors, 28 rows: stem cells {c[1]:.5f}, turnover {c[2]:.5f}; F(1,1) {f11:.2f}, F(1,3) {f13:.2f}")
risk=.0203*.5
for off in(18.49,18.491137,20.790363):
    print(f"Lotz threshold, offset {off}: {100*(10**(-off/log10(risk))+2)/(162*3.8e9):.3f}% ; score at 1% {off+log10(risk)*log10(162*3.8e9*.01-2):+.3f}")
print("measurement-error upper end:",round(.532638064/.646301118,6),"; bone sites sum",sum(r[1] for r in R if r[0].startswith("Osteo ")))
