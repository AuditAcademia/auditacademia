"""Independent spot checks of other review items. Own code. Reads supplied workbook / PDFs only."""
import re, numpy as np, pandas as pd, openpyxl, pymupdf as fitz
from scipy.stats import false_discovery_control as bh, mannwhitneyu
w=openpyxl.load_workbook("inputs/geo.xlsx",read_only=True,data_only=True)
raw={}
def rows(n):
    if n not in raw: raw[n]=list(w["Supplementary Table %d"%n].values)
    return raw[n]
def tb(n):
    r=rows(n); return pd.DataFrame(r[3:],columns=r[2]).dropna(how="all")
print("== Table 27 (K6, 4.11)")
for r in rows(27)[:18]: print("  ",[x for x in r if x is not None])
print("== 6.2 Katz CI for 14/27 vs 45/290")
a,n,b,m=14,27,45,290; rr=(a/n)/(b/m); se=np.sqrt(1/a-1/n+1/b-1/m)
print("  ratio %.3f CI %.2f-%.2f ; abs gap %.1f pp"%(rr,np.exp(np.log(rr)-1.96*se),np.exp(np.log(rr)+1.96*se),100*(a/n-b/m)))
print("== 7.9 ID2 MSI vs MSS rank-sum")
A=tb(12).set_index("Sample").ID2.astype(float); B=tb(38).set_index("Sample").ID2.astype(float)
print("  P = %.3g"%mannwhitneyu(A,B,method="asymptotic",use_continuity=True).pvalue)
print("== 6.4 / 7.14 multiplicity for Table 20 SBS89 (57 rows?)")
d=tb(20); p=d["p-trend"].astype(float); print("  rows",len(d),"nominal<0.05:",(p<.05).sum())
fam=d.Signature.str.extract(r"^([A-Z]+)",expand=False)
sep=p.groupby(fam).transform(bh); pooled=pd.Series(bh(p.to_numpy()),index=p.index)
i=d.index[d.Signature=="SBS89"][0]; print("  SBS89 nominal %.4f by type %.4f pooled %.4f ; counts q<.05 by type %d pooled %d"%(p[i],sep[i],pooled[i],(sep<.05).sum(),(pooled<.05).sum()))
print("== 9.39 Table 19 q<0.05 and common (>=70%) signatures")
t19=tb(19); sig=t19[t19["q-value"]<.05].Signature.tolist(); print("  rows q<.05:",len(sig))
common=[]
for n in range(11,16):
    df=tb(n).set_index("Sample"); 
    for c in df.columns:
        if (df[c].astype(float)>0).mean()>=.7: common.append(c)
print("  common signatures (>=70% of 802 positive):",common)
print("  significant AND common:",[s for s in sig if s in common])
print("== 5.9 hotspot tables min mutated samples")
for n in (23,50,54):
    v=tb(n)["Mutated samples"]; print("  T%d rows %d min %d exactly-10 %d"%(n,len(v),v.min(),(v==10).sum()))
print("== 9.37 Table 28")
t=tb(28); print("  rows",len(t)); print(t.iloc[:,1].astype(str).str.split(" ").str[0].value_counts().to_dict())
print("== 7.3 / ages at 70 using Fig 4c (n=800)")
g=np.load("fig4c_age_group.npy"); age,grp=g[:,0],g[:,1]; pos=grp>=2
print("  age==70: n %d, sig+ %d ; 70+: n %d sig+ %d ; strictly >70: n %d sig+ %d"%((age==70).sum(),(pos&(age==70)).sum(),(age>=70).sum(),(pos&(age>=70)).sum(),(age>70).sum(),(pos&(age>70)).sum()))
print("  under-40 vs >70 ratio (800 tumours): %.3f"%(((pos&(age<40)).sum()/(age<40).sum())/((pos&(age>70)).sum()/(age>70).sum())))
print("== 7.4 Fig 5 printed labels")
doc=fitz.open("inputs/pmc.pdf")
for i in (8,):
    ws=[x[4] for x in doc[i].get_text("words")]
    print("  ",[x for x in ws if re.fullmatch(r"\d+/\d+",x)])
print("== text hunts in supplement / article")
supp="".join(p.get_text() for p in fitz.open("inputs/supp.pdf")); supp=re.sub(r"\s+"," ",supp)
art=re.sub(r"\s+"," ",open("inputs/paper.txt",encoding="utf-8").read())
for k,txt,lab in [("0.046",supp,"supp"),("0.096",supp,"supp"),("7.9",supp,"supp"),("spike",supp,"supp"),("simulat",supp,"supp"),("inject",supp,"supp"),("causal",art,"article"),("median age",supp,"supp")]:
    ms=[m.start() for m in re.finditer(re.escape(k),txt)][:2]
    print("  [%s] '%s': %d hits"%(lab,k,len(re.findall(re.escape(k),txt))), *[("| "+txt[max(0,s-90):s+90]) for s in ms[:1]])
