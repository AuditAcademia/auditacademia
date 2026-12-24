"""Read-only reconstruction from the publisher workbook. No patient data written."""
import sys,hashlib
from pathlib import Path
from collections import Counter
import openpyxl
import numpy as np
from scipy.stats import false_discovery_control as bh, fisher_exact, mannwhitneyu
import pandas as pd

file=Path(sys.argv[-1])
print("Input",hashlib.sha256(file.read_bytes()).hexdigest())
book=openpyxl.load_workbook(file,read_only=True,data_only=True)
B={i:list(book["Supplementary Table "+str(i)].values) for i in range(1,58)}
def tb(j):
    t=B[j]
    return pd.DataFrame(t[3:],columns=t[2]).dropna(how="all")
def counts(j):
    d=tb(j).set_index("Sample")
    assert d.index.is_unique and d.notna().all().all()
    return d
one=B[1]
for row in [7,*range(9,43)]:
    assert sum(one[row-1][2:13])==one[row-1][13]
for lo,hi in [(9,10),(11,15),(16,19),(20,25),(26,30),(31,33),(34,42)]:
    for col in range(2,14):
        assert sum(one[i-1][col] for i in range(lo,hi+1))==one[6][col]
print("Table 1 country subtotals checked. Overall, MSS, MSI and remaining",
      one[6][13],one[33][13],one[34][13],sum(row[13] for row in one[35:42]))
mss=counts(11)
msi=counts(37)
assert set(mss.index).isdisjoint(msi.index)
for group,start in [(mss,11),(msi,37)]:
    print("Full attribution sheets before regression exclusions")
    for j in range(start,start+5):
        d=counts(j)
        assert set(d.index)<=set(group.index)
        print("T",j,d.shape,"samples and signatures")
        for k in d:
            a=d[k]
            if (a>0).mean()>=.7:
                print(k,"present",sum(a>0),"median",a.median(),"strictly above",sum(a>a.median()),"ties",sum(a==a.median()))
s=mss.SBS88>0
i=counts(12).ID18.reindex(s.index)>0
v=[[sum(s&i),sum(s&~i)],[sum(~s&i),sum(~s&~i)]]
assert v==[[93,16],[60,633]]
print("SBS88 by ID18",v,"either",sum(s|i),"two-sided Fisher P",fisher_exact(v).pvalue)
# An independent check of every published q in the listed analyses, conditional on the supplied p.
def family(d,j):
    if "Signature" in d:
        group=d.Signature.str.extract(r"^([A-Z]+)",expand=False)
        if j==18:
            group+=d["Tumor subsite"]
        return group
    if j in [56,57]:
        return d.Analysis
    return pd.Series(0,index=d.index)
js=[16,17,18,19,22,23,24,25,43,44,45,46,47,48,49,50,51,52,53,54,56,57]
num=0
for j in js:
    d=tb(j)
    recalc=d["p-value"].groupby(family(d,j)).transform(bh)
    assert recalc.notna().all() and d["q-value"].notna().all()
    largest=abs(recalc-d["q-value"]).max()
    assert largest<1e-10
    num+=len(d)
    print("Table",j,"rows",len(d),"max absolute error %.2g"%largest,"q<.05",sum(recalc<.05))
print("Total checked",num)
for j in [17,19,20]:
    d=tb(j)
    p=d["p-trend" if j==20 else "p-value"]
    pooled=bh(p)
    separate=p.groupby(family(d,j)).transform(bh)
    print("T",j,"nominal, by type, pooled",sum(p<.05),sum(separate<.05),sum(pooled<.05))
    for k in ["SBS88","ID18","ID14","SBS89","ID2","SBS_M"]:
        r=d.index[d.Signature==k][0]
        print(k,"P %.7g by type %.7g pooled %.7g"%(p[r],separate[r],pooled[r]))
print("Figure 3c printed grouped counts compared with Table 19")
for name,vector in {"SBS88":[9,16,27,28,29],"ID18":[13,27,28,46,39],"SBS89":[1,2,2,2,2],
                    "ID14":[26,68,123,242,245],"SBS_M":[5,11,18,16,21]}.items():
    a,b=sum(vector[:2]),sum(vector[2:])
    z=counts(11 if name.startswith("SBS") else 12)[name]
    assert sum(z>0)==a+b
    row=tb(19).set_index("Signature").loc[name]
    print(name,"early",a,"/97 late",b,"/705",
          "raw prevalence ratio %.6f crude odds ratio %.6f inverse adjusted OR %.6f Fisher P %.7g"%
          ((a/97)/(b/705),a*(705-b)/((97-a)*b),1/row.OR,fisher_exact([[a,97-a],[b,705-b]]).pvalue))
print("If one of the nine positives were reassigned to the early group, with the denominators held fixed:", (4/97)/(5/705))
print("ID2 all MSS values positive. No variation for any-versus-none.")
print("T19 ID2",tb(19).set_index("Signature").loc["ID2"].to_dict())
for k in ["ID2","ID1","SBS1","SBS5"]:
    j=12 if k.startswith("ID") else 11
    a,b=counts(j)[k],counts(j+26)[k]
    print(k,"MSS then MSI means",a.mean(),b.mean(),"ratio",b.mean()/a.mean(),
          "medians",a.median(),b.median(),"ratio",b.median()/a.median(),
          "two-sided rank sum P",mannwhitneyu(a,b,method="asymptotic",use_continuity=True).pvalue)
for j in [23,50,54]:
    vals=tb(j)["Mutated samples"]
    print("T",j,"hotspot rows",len(vals),"smallest count",min(vals),"exactly 10",sum(vals==10))
# What if exactly-ten carriers included additional unremarkable variants?
# Freeze every fitted P and add neutral tests at P=1, then a small P as a direction control.
for j in [50,54]:
    d=tb(j)
    a=d.index[d.iloc[:,0]=="BRAF_c.1799T>A"][0]
    p=d["p-value"].to_numpy()
    for extra in [[],[1],[1,1],[1,1,1],[0.001]]:
        print("T",j,"BRAF c.1799T>A q with hypothetical extras",extra,bh(np.r_[p,extra])[a])
d=tb(19)
switched=[sig for j in range(11,16) for sig in counts(j) if (counts(j)[sig]>0).mean()>.7]
print("MSS common among significant T19",list(d.loc[(d["q-value"]<.05)&d.Signature.isin(switched),"Signature"]))
assert len(switched)==7
print("SBS5 MSI positive",(counts(37).SBS5>0).sum())
z=tb(55)
assert len(z)==127
print("Germline records",len(z),"genes",z.Gene.nunique(),"subgroups",dict(Counter(z['Molecular subtype'])))
for subset,expected in [("MSI",37),("MSS",11)]:
    sub=z[z["Molecular subtype"]==subset]
    assert set(sub["Case ID"].str[:7]+"a")<=set(counts(expected).index)
    print(subset,"germline entries and distinct cases",len(sub),sub["Case ID"].nunique())
lynch=tb(2)
assert set(lynch["Case ID"].str[:7])==set(z.loc[(z["Molecular subtype"]=="MSI") & (z["Gene classification"]=="Lynch syndrome"),"Case ID"].str[:7])
print("Lynch matches",len(lynch),"ddPCR labels",Counter(s.split(" ")[0] for s in tb(28).iloc[:,1]))
print("HR calls",Counter(tb(4)["HR Status"]))
# Figure 5e,f, maximum probability assignments, no reconstruction of unavailable individual weights.
sbs=[(9,14),(5,129),(0,110),(12,315)]
ids=[(21,83),(2,15),(13,77)]
for title,rows in [("APC IDs",ids[:1]),("APC",sbs[:2]+ids[:1]),("all",sbs+ids)]:
    v,n=map(sum,zip(*rows))
    print(title,v,n,100*v/n)
for y,total in ids[1:]:
    print("ID18 APC vs",y,total,"two-sided Fisher P",fisher_exact([[21,62],[y,total-y]]).pvalue)
