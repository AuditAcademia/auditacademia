import openpyxl, numpy as np, pandas as pd
from scipy.stats import false_discovery_control as bh
w=openpyxl.load_workbook("inputs/geo.xlsx",read_only=True,data_only=True)
def tb(n):
    r=list(w["Supplementary Table %d"%n].values); return pd.DataFrame(r[3:],columns=r[2]).dropna(how="all"), r[0][0]
a=pd.DataFrame(list(w["Supplementary Table 12"].values)[3:],columns=list(w["Supplementary Table 12"].values)[2]).dropna(how="all").set_index("Sample")
b=pd.DataFrame(list(w["Supplementary Table 38"].values)[3:],columns=list(w["Supplementary Table 38"].values)[2]).dropna(how="all").set_index("Sample")
print("ID2 MSS n",len(a),"MSI n",len(b))
print("means  MSI/MSS = %.2f / %.2f = %.3f"%(b.ID2.mean(),a.ID2.mean(),b.ID2.mean()/a.ID2.mean()))
print("medians MSI/MSS = %.2f / %.2f = %.3f"%(b.ID2.median(),a.ID2.median(),b.ID2.median()/a.ID2.median()))
d,title=tb(54); print(title[:110]); print(d.columns.tolist()); 
p=d["p-value"].to_numpy(float); q=d["q-value"].to_numpy(float)
print("rows",len(d),"max|BH(p)-q| %.2e"%np.abs(bh(p)-q).max())
i=d.index[d.iloc[:,0].astype(str).str.startswith("BRAF_c.1799")][0]
print("BRAF c.1799T>A q",q[i],"p",p[i])
for extra in ([],[1],[1,1],[1,1,1],[0.001]):
    print("extras",extra,"-> q %.5f"%bh(np.r_[p,extra])[i])
