import openpyxl, numpy as np, pandas as pd
from scipy.stats import fisher_exact
w=openpyxl.load_workbook("inputs/geo.xlsx",read_only=True,data_only=True)
def tb(n):
    r=list(w["Supplementary Table %d"%n].values); df=pd.DataFrame(r[3:],columns=r[2]).dropna(how="all"); return df
t11=tb(11).set_index("Sample"); t12=tb(12).set_index("Sample")
print("MSS samples (T11,T12):",len(t11),len(t12), "same index:",set(t11.index)==set(t12.index))
s=(t11.SBS88>0); i=(t12.ID18.reindex(t11.index)>0)
print("SBS88>0",s.sum(),"ID18>0",i.sum(),"both",(s&i).sum(),"either",(s|i).sum(),"neither",(~s&~i).sum())
tab=[[(s&i).sum(),(s&~i).sum()],[(~s&i).sum(),(~s&~i).sum()]]
OR,P=fisher_exact(tab); print("SBS88 x ID18 table",tab,"Fisher OR %.2f P %.3g"%(OR,P))
for k in ("ID14","ID2"):
    a=t12[k]; med=a.median()
    print(k,"n",len(a),"present(>0)",(a>0).sum(),"median",med,"strictly above median",(a>med).sum(),"ties at median",(a==med).sum())
t19=tb(19).set_index("Signature")
for k in ("ID18","SBS88","ID14","SBS89","ID2"):
    r=t19.loc[k]; print("T19",k,"OR %.4f (1/OR %.3f) p %.3g q %.3g | %s"%(r.OR,1/r.OR,r["p-value"],r["q-value"],r.Model))
t20=tb(20).set_index("Signature")
for k in ("ID18","SBS88","ID14","SBS89"):
    print("T20",k,t20.loc[k].iloc[0])
print("Fig3c printed ID14 counts sum", 26+68+123+242+245)
