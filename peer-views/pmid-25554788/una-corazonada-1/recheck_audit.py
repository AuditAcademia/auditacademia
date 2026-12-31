"""Re-derive the audit's main claims with separate code. Imports only the typed table from independent_check.py."""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from independent_check import R
from math import log10,log,log1p,sqrt
names=[r[0] for r in R];X=[log10(r[4]) for r in R];Y=[log10(r[1]) for r in R];Z=[x*y for x,y in zip(X,Y)]
def split(items):
    s=sorted(items,key=lambda t:t[1]);best=None
    for i in range(1,len(s)):
        a=[v for _,v in s[:i]];b=[v for _,v in s[i:]];q=lambda w:sum(v*v for v in w)-sum(w)**2/len(w)
        c=q(a)+q(b)
        if best is None or c<best[0]-1e-12: best=(c,i,(sum(a)/len(a)+sum(b)/len(b))/2)
    return {n for n,_ in s[best[1]:]},best
def ols(x,y):
    n=len(x);a,b=sum(x)/n,sum(y)/n;sx=sum((i-a)**2 for i in x);sl=sum((i-a)*(j-b) for i,j in zip(x,y))/sx;ic=b-sl*a
    e=sum((j-ic-sl*i)**2 for i,j in zip(x,y));return sl,ic,sqrt(e/(n-2)/sx),1-e/sum((j-b)**2 for j in y)
full,b=split(list(zip(names,Z)));print(f"A. Full split: {31-len(full)}/{len(full)}, midpoint {b[2]:.4f}, SSE {b[0]:.4f}")
print("B. Leave one out and refit, surviving labels that change:")
hits=0
for k in range(31):
    s,_=split([(n,z) for i,(n,z) in enumerate(zip(names,Z)) if i!=k]);d=(s^full)-{names[k]}
    if d: hits+=1;print("   omit",names[k],"->",sorted(d))
print("   omissions that change a label:",hits)
z=[X[i]*(log10(.5) if names[i]=="Colorectal FAP" else Y[i]) for i in range(31)];print("C. FAP risk 0.5 instead of 1, changes:",sorted(split(list(zip(names,z)))[0]^full) or "none")
def ward(p):
    C={i:[i] for i in range(31)};D={(i,j):abs(Z[i]-Z[j])**p for i in C for j in C if i<j}
    while len(C)>2:
        a,b=min(D,key=D.get);dab=D[a,b];na,nb=len(C[a]),len(C[b])
        for c in list(C):
            if c in(a,b):continue
            nc=len(C[c]);k1,k2=tuple(sorted((a,c))),tuple(sorted((b,c)));D[k1]=((na+nc)*D[k1]+(nb+nc)*D[k2]-nc*dab)/(na+nb+nc)
        C[a]+=C.pop(b);D={k:v for k,v in D.items() if b not in k}
    return {names[i] for i in max(C.values(),key=lambda g:sum(Z[i] for i in g)/len(g))}
print("D. Ward on plain distances, changes:",sorted(ward(1)^full),"| Ward on squared distances:",sorted(ward(2)^full) or "none")
s,i,se,r2=ols(X,Y);print(f"E. OLS slope {s:.6f}, intercept {i:.6f}, SE {se:.6f}, R2 {r2:.6f}; t vs slope 1 = {(s-1)/se:.3f}; 100-fold N -> {100**s:.2f}-fold risk")
K=[k for k in range(31) if R[k][1]<1];s,i,se,r2=ols([X[k] for k in K],[log10(-log1p(-R[k][1])) for k in K]);print(f"F. Exact-link slope, 30 rows: {s:.5f} (SE {se:.5f})")
pool={"Head neck":.0145,"Hepatocellular":.00774,"Lung nonsmokers":.0276};drop={"Colorectal FAP","Colorectal Lynch","Duodenum FAP","Head neck HPV","Hepatocellular HCV","Lung smokers"}
P=[(X[k],log10(pool.get(names[k],R[k][1])),names[k]) for k in range(31) if names[k] not in drop]
for tag,Q in(("25 pooled",P),("21 pooled, bone total only",[q for q in P if not q[2].startswith("Osteo ")])):
    s,i,se,r2=ols([q[0] for q in Q],[q[1] for q in Q]);print(f"G. {tag}: n={len(Q)} slope {s:.5f}, r {sqrt(r2):.4f}")
mel=Z[names.index("Melanoma")];s2,b2=split([(n,q) for n,q in zip(names,Z) if n!="Colorectal FAP"]);print(f"H. Melanoma raw score {mel:.4f}: adjusted {mel-b[2]:+.2f} with all rows, {mel-b2[2]:+.2f} without FAP colorectal")
s3,b3=split([(q[2],q[0]*q[1]) for q in P]);print(f"I. Pooled 25-row split: {25-len(s3)}/{len(s3)}; high: {sorted(s3)}")
