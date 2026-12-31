"""Independent reconstruction of Tomasetti & Vogelstein (2015). Standard library only.
Values were typed for this check from images of Table S1 (BioNumbers 111704), not from the review's transcription.
Columns: name, lifetime incidence, stem cells s, divisions per stem cell d, printed lscd, tissue group, special-risk row."""
from math import log10,sqrt,log
import random
R=[("AML",.0041,1.35e8,960,1.299e11,"marrow",0),("BCC",.3,5.82e9,608,3.550e12,"skin basal",0),("CLL",.0052,1.35e8,960,1.299e11,"marrow",0),
("Colorectal",.048,2e8,5840,1.168e12,"colon",0),("Colorectal FAP",1,2e8,5840,1.168e12,"colon",1),("Colorectal Lynch",.5,2e8,5840,1.168e12,"colon",1),
("Duodenum",.0003,4e6,1947,7.796e9,"duodenum",0),("Duodenum FAP",.035,4e6,1947,7.796e9,"duodenum",1),("Esophageal",.001938,8.64e5,1390,1.203e9,"esophagus",0),
("Gallbladder",.0028,1.6e6,47,7.840e7,"gallbladder",0),("Glioblastoma",.00219,1.35e8,0,2.700e8,"brain",0),("Head neck",.0138,1.85e7,1720,3.186e10,"head neck",0),
("Head neck HPV",.07935,1.85e7,1720,3.186e10,"head neck",1),("Hepatocellular",.0071,3.01e9,88,2.709e11,"liver",0),("Hepatocellular HCV",.071,3.01e9,88,2.709e11,"liver",1),
("Lung nonsmokers",.0045,1.22e9,5.6,9.272e9,"lung",0),("Lung smokers",.081,1.22e9,5.6,9.272e9,"lung",1),("Medulloblastoma",.00011,1.36e8,0,2.720e8,"cerebellum",0),
("Melanoma",.0203,3.8e9,199,7.638e11,"melanocyte",0),("Osteosarcoma",.00035,4.18e6,5,2.926e7,"bone",0),("Osteo arms",.00004,6.5e5,5,4.550e6,"bone",0),
("Osteo head",.0000302,8.6e5,5,6.020e6,"bone",0),("Osteo legs",.00022,1.59e6,5,1.113e7,"bone",0),("Osteo pelvis",.00003,4.5e5,5,3.150e6,"bone",0),
("Ovarian germ",.000411,1.1e7,0,2.200e7,"ovary",0),("Pancreas ductal",.013589,4.18e9,80,3.428e11,"pancreas duct",0),("Pancreas endocrine",.000194,7.4e7,80,6.068e9,"islet",0),
("Small intestine",.0007,1e8,2920,2.922e11,"small intestine",0),("Testicular germ",.0037,7.2e6,463,3.348e9,"testis",0),
("Thyroid papillary",.01026,6.5e7,7,5.850e8,"thyroid follicular",0),("Thyroid medullary",.000324,6.5e6,7,5.850e7,"thyroid C cell",0)]
assert len(R)==31
def pear(x,y):
    a,b=sum(x)/len(x),sum(y)/len(y);return sum((i-a)*(j-b) for i,j in zip(x,y))/sqrt(sum((i-a)**2 for i in x)*sum((j-b)**2 for j in y))
def rank(v):
    s=sorted(v);return [sum(1 for q in s if q<i)+(s.count(i)+1)/2 for i in v]
def both(rows,rf=lambda r:r[1]):
    x=[log10(r[4]) for r in rows];y=[log10(rf(r)) for r in rows];return pear(x,y),pear(rank(x),rank(y))
print("1. Printed lscd against s(2+d)-2, rows off by more than 1%:")
for r in R:
    e=r[2]*(2+r[3])-2
    if abs(e/r[4]-1)>.01: print(f"   {r[0]}: formula {e:.4g}, printed {r[4]:.4g}")
p,s=both(R);print(f"2. All 31 rows: Pearson {p:.4f}, Spearman {s:.4f}, r^2 {p*p:.4f}")
seen=[];one=[r for r in R if not r[6]]
print(f"3. Without the {len(R)-len(one)} special-risk rows (n={len(one)}): Pearson {both(one)[0]:.3f}, Spearman {both(one)[1]:.3f}, r^2 {both(one)[0]**2:.3f}")
g={}
for r in one: g.setdefault(r[5],r)
u=list(g.values());print(f"   One ordinary row per tissue group (n={len(u)}): Pearson {both(u)[0]:.3f}, Spearman {both(u)[1]:.3f}, r^2 {both(u)[0]**2:.3f}")
print("4. Does r^2 measure the share of cancers that is unavoidable?")
for k in(1,.5,.1,.01): print(f"   every risk multiplied by {k}: Pearson {both(R,lambda r:r[1]*k)[0]:.4f}")
random.seed(7);print("   Suppose each tissue's risk has an avoidable part. Removing 90% everywhere leaves r unchanged (row above).")
v=[]
for _ in range(2000):
    f={t:random.uniform(.2,.95) for t in sorted({r[5] for r in R})};v.append(both(R,lambda r:r[1]*(1-f[r[5]]))[0]**2)
v.sort();print(f"   Removing a random 20-95% per tissue: median r^2 {v[1000]:.3f}, middle 95% {v[50]:.3f} to {v[1949]:.3f}")
S={r[0]:r for r in R}
print(f"5. Colon/duodenum divisions {S['Colorectal'][4]/S['Duodenum'][4]:.1f} (paper ~150); FAP risk ratio {S['Colorectal FAP'][1]/S['Duodenum FAP'][1]:.1f} (paper ~30)")
print("6. ERS = log10(risk)*log10(lscd), two clusters by exhaustive 1-D 2-means:")
E=sorted(((log10(r[1])*log10(r[4])),r[0]) for r in R);best=None
sse=lambda w:sum((i-sum(w)/len(w))**2 for i in w)
for i in range(1,31):
    c=sse([e for e,_ in E[:i]])+sse([e for e,_ in E[i:]])
    if best is None or c<best[0]: best=(c,i)
i=best[1];print(f"   {31-i} high, {i} low; high group: "+", ".join(n for _,n in E[i:]));print(f"   gap at the cut: {E[i-1]} | {E[i]}")
