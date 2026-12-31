"""Redoes the main tests of PMID 25751261 from its published patient-level table (S1 Table, a Word file).
Standard library only. Usage: python audit.py path/to/journal.pone.0119462.s001.docx
The file is at https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0119462.s001"""
import sys, hashlib, zipfile, xml.etree.ElementTree as T
from math import atanh, comb, erfc, exp, lgamma, log, sqrt
def chi_p(x, df):
    if x <= 0: return 1.0
    a, h = df/2, x/2
    if h > a+1:   # continued fraction for the upper tail
        b=h+1-a; c=1e300; d=1/b; f=d
        for i in range(1,500):
            an=-i*(i-a); b+=2; d=an*d+b; d=1/(d or 1e-300); c=b+an/c; c=c or 1e-300; f*=d*c
            if abs(d*c-1)<1e-14: break
        return f*exp(-h+a*log(h)-lgamma(a))
    t=s=1/a; k=a
    while t>1e-16*s: k+=1; t*=h/k; s+=t
    return 1-s*exp(-h+a*log(h)-lgamma(a))
def fisher(a,n,b,m):
    k=a+b; N=n+m; pr=lambda i: comb(n,i)*comb(m,k-i)/comb(N,k); p0=pr(a)
    return min(1.0,sum(pr(i) for i in range(max(0,k-m),min(n,k)+1) if pr(i)<=p0*(1+1e-7)))
def ranks(v):
    o=sorted(range(len(v)),key=lambda i:v[i]); r=[0]*len(v); i=0; ties=0
    while i<len(o):
        j=i
        while j+1<len(o) and v[o[j+1]]==v[o[i]]: j+=1
        for k in range(i,j+1): r[o[k]]=(i+j)/2+1
        t=j-i+1; ties+=t**3-t; i=j+1
    return r,ties
def kruskal(*g):
    v=[x for q in g for x in q]; n=len(v); r,t=ranks(v); h=0; i=0
    for q in g: h+=sum(r[i:i+len(q)])**2/len(q); i+=len(q)
    h=(12/(n*(n+1))*h-3*(n+1))/(1-t/(n**3-n)); return chi_p(h,len(g)-1)
def wilcoxon(d):
    d=[x for x in d if x]; n=len(d); r,t=ranks([abs(x) for x in d]); w=sum(q for q,x in zip(r,d) if x>0)
    mu=n*(n+1)/4; sd=sqrt(n*(n+1)*(2*n+1)/24-t/48); z=(abs(w-mu)-.5)/sd; return erfc(max(z,0)/sqrt(2))
def spearman(x,y):
    a,b=ranks(x)[0],ranks(y)[0]; n=len(x); m=(n+1)/2; r=sum((p-m)*(q-m) for p,q in zip(a,b))/sqrt(sum((p-m)**2 for p in a)*sum((q-m)**2 for q in b))
    return r, erfc(abs(atanh(r))*sqrt((n-3)/1.06)/sqrt(2))
def quantile(v,q):
    v=sorted(v); h=(len(v)-1)*q; i=int(h); return v[i]+(h-i)*(v[min(i+1,len(v)-1)]-v[i])

path = sys.argv[1] if len(sys.argv) > 1 else "supp/s001.docx"
raw = open(path, "rb").read(); W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
print("S1 Table sha256", hashlib.sha256(raw).hexdigest())
tabs = [[["".join(x.text or "" for x in c.iter(W+"t")).strip() for c in r.iter(W+"tc")] for r in t.iter(W+"tr")]
        for t in T.fromstring(zipfile.ZipFile(path).read("word/document.xml")).iter(W+"tbl")]
S = {}
for t in tabs:
    for r in t[1:]: S.setdefault(r[0], {}).update(zip(t[0], r))
num = lambda v: None if v in ("NA", "ND", "") else float(v)
for s in S.values(): s["FF"] = s["Specimen Type"] == "FF"; s["seg"] = {"Rectum": "rectum", "RSJ": "junction", "NA": "unknown"}.get(s["Site"], "colon")
pat = {}
for s in S.values(): pat.setdefault((s["FF"], s["Patient"]), {})[s["Tissue type"]] = s
for p in pat.values():
    for s in p.values(): s["stage"] = p.get("T", {}).get("Stage", "NA")
allT = [p["T"] for p in pat.values() if "T" in p]
FT = [s for s in allT if s["FF"]]; FN = [p["N"] for k, p in pat.items() if k[0] and "N" in p]
print(f"samples {len(S)}; fresh-frozen patients {len(FT)}; archived tumours {len(allT)-len(FT)}")
def cnt(G, x, f=lambda s: True):
    v = [num(s[x]) > 0 for s in G if f(s) and num(s[x]) is not None]; return sum(v), len(v)
def two(a, b): return f"{a[0]}/{a[1]} v {b[0]}/{b[1]}, Fisher P {fisher(*a, *b):.2g}"
late = lambda s: s["stage"] in ("III", "IV"); early = lambda s: s["stage"] in ("I", "II")
E1, AF, PK, FB = "ETBF", "afaC+ E. coli", "ClB+ E. coli", "FB"

print("1. How often each bacterium was found, fresh-frozen samples (tumour, normal) beside Table 4")
for x, pr in ((FB, "58/71, 48/59"), (AF, "19/53, 17/54"), (PK, "12/54, 13/55"), ("EF", "11/40, 7/38"), (E1, "14/54, 15/53"), ("EPEC", "6/54, 3/54")):
    a, b = cnt(FT, x), cnt(FN, x); print(f"  {x:14s} {a[0]}/{a[1]} = {100*a[0]/a[1]:.0f}%, {b[0]}/{b[1]} = {100*b[0]/b[1]:.0f}%; printed {pr}")
a = cnt(allT, FB); print(f"  Fusobacterium, all tumours with a value {a[0]}/{a[1]} = {100*a[0]/a[1]:.0f}%; archived tumours without a value {sum(num(s[FB]) is None for s in allT if not s['FF'])}")
print("2. Tumour against normal tissue in the same patient (Wilcoxon signed rank)")
for x in (FB, AF, PK, "EF", E1, "EPEC"):
    q = [(num(p["T"][x]), num(p["N"][x])) for k, p in pat.items() if k[0] and "T" in p and "N" in p]; q = [u for u in q if None not in u and max(u) > 0]
    print(f"  {x:14s} pairs {len(q)}, higher in tumour {sum(u[0]>u[1] for u in q)}, lower {sum(u[0]<u[1] for u in q)}, P {wilcoxon([u[0]-u[1] for u in q]):.2g}")
print("3. ETBF and stage (III/IV v I/II)")
for n, G in (("tumour", FT), ("normal", FN)): print(f"  {n}:", two(cnt(G, E1, late), cnt(G, E1, early)))
print("4. Fusobacterium amount in tumour and stage (Kruskal-Wallis)")
fb = lambda G, f: [num(s[FB]) for s in G if f(s) and num(s[FB]) is not None]
print(f"  III/IV v I/II, fresh-frozen: medians {quantile(fb(FT,late),.5):.0f} v {quantile(fb(FT,early),.5):.0f}, P {kruskal(fb(FT,late), fb(FT,early)):.2g}")
print("5. Colon against rectum, all fresh-frozen patients")
seg = lambda g, rt=None: (lambda s: s["seg"] == g and (rt is None or s["RT"] == rt))
for x in (E1, AF):
    for n, G in (("tumour", FT), ("normal", FN)): print(f"  {x:14s} {n}:", two(cnt(G, x, seg("colon")), cnt(G, x, seg("rectum"))))
print("6. Radiotherapy or chemotherapy before surgery (column RT of S1 Table)")
for g in ("colon", "junction", "rectum"): print(f"  treated, {g}: {sum(s['RT']=='Y' for s in FT if s['seg']==g)} of {sum(s['RT'] in 'YN' for s in FT if s['seg']==g)}")
for x in (E1, AF):
    for n, G in (("tumour", FT), ("normal", FN)): print(f"  {x:14s} {n}, treated v untreated:", two(cnt(G, x, lambda s: s["RT"] == "Y"), cnt(G, x, lambda s: s["RT"] == "N")))
print("7. Colon against rectum, untreated patients only")
for x in (E1, AF):
    for n, G in (("tumour", FT), ("normal", FN)): print(f"  {x:14s} {n}:", two(cnt(G, x, seg("colon", "N")), cnt(G, x, seg("rectum", "N"))))
print("8. Stage, untreated patients only")
for n, G in (("tumour", FT), ("normal", FN)): print(f"  ETBF {n}, III/IV v I/II:", two(cnt(G, E1, lambda s: late(s) and s["RT"] == "N"), cnt(G, E1, lambda s: early(s) and s["RT"] == "N")))
for rt, l in (("N", "untreated"), ("Y", "treated")):
    u, v = fb(FT, lambda s: late(s) and s["RT"] == rt), fb(FT, lambda s: early(s) and s["RT"] == rt); print(f"  Fusobacterium tumour, {l}: medians {quantile(u,.5):.0f} (n={len(u)}) v {quantile(v,.5):.0f} (n={len(v)}), P {kruskal(u,v):.2g}")
print("9. Fusobacterium and MSI-H")
hi = lambda s: s["MSI"] == "MSI-H"; lo = lambda s: s["MSI"] in ("MSS", "MSI-L")
print(f"  MSI-H tumours: fresh-frozen {sum(hi(s) for s in FT)}, archived {sum(hi(s) and not s['FF'] for s in allT)}. MSS or MSI-L: fresh-frozen {sum(lo(s) for s in FT)}, archived {sum(lo(s) and not s['FF'] for s in allT)}")
print(f"  fresh-frozen only: {len(fb(FT,hi))} v {len(fb(FT,lo))}, P {kruskal(fb(FT,hi), fb(FT,lo)):.2g}")
L = fb(allT, lo); H = fb(allT, hi); lod = [num(s["FB LOD"]) for s in allT if hi(s) and num(s[FB]) is None]
for l, e in (("as in the paper, undetected archived tumours left out", []), ("undetected set to zero", [0]*len(lod)), ("undetected set to half the detection limit", [i/2 for i in lod]), ("undetected set to the detection limit", lod)):
    print(f"  with archived tumours, {l}: {len(H+e)} v {len(L)}, P {kruskal(H+e, L):.2g}")
print("  detection limits of the undetected tumours:", sorted(lod), "; of fresh-frozen samples: 2")
print("10. Fusobacterium and age, fresh-frozen tumours")
ag = [(num(s["Age"]), num(s[FB])) for s in FT if num(s["Age"]) is not None and num(s[FB]) is not None]
print("  split at each age:", ", ".join(f"{c}: P {kruskal([f for z,f in ag if z<c],[f for z,f in ag if z>=c]):.2g}" for c in (45, 50, 55, 60, 65, 70)))
r = spearman(*zip(*ag)); print(f"  age as a number, Spearman {r[0]:.2f}, P {r[1]:.2g}")
print("11. Table 2 arithmetic, genome copies per ng = 1000 / (Mb / 978)")
for n, mb, k, pr in (("Fusobacterium", 2.8, 5, 1.8e6), ("E. faecalis", 3.34, 4, 1.2e6), ("ETBF", 5.49, 1, 1.8e5), ("S. gallolyticus", 2.35, 1, 4e5)):
    g = 978000/mb; print(f"  {n:16s} genomes {g:.3g}, times {k} gene copies = {g*k:.3g}; printed as bacterial copies {pr:.3g}")
