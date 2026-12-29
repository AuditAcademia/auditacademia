"""Independent check of paired results. python validate_joint.py matched older"""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy.stats import false_discovery_control

root, archive = map(Path, sys.argv[1:])
def load(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"])
m = load(root/"matrix.tsv")
assert not m.duplicated(["gene","dataset"]).any() and len(m)==602700
assert m.gene.nunique()==20090 and m.dataset.nunique()==30
assert m.groupby("dataset").size().eq(20090).all()
s = load(root/"joint.tsv").set_index("gene")
for i, col in enumerate(["original","alternative"]):
    q = false_discovery_control(m["p"+str(i)].to_numpy(), method="bh")
    assert np.max(abs(q-m["q"+str(i)]))<1e-12
    best = m.assign(q=q).groupby("gene").q.min()
    assert (best.index[best<.05].difference(s.index)).empty
    assert np.max(abs(best.loc[s.index]-s[col]))<1e-12
    assert s[col].lt(.05).sum()==258
    assert (s[col].lt(.05)&s.published).sum()==158
print("All 602,700 joint q values per fit agree to 1e-12.")
assert s.index[s.listed_for_exclusion].tolist()==["KRT5"]
assert s.index[(s.original<.05)^(s.alternative<.05)].tolist()==["NKX2-2","ZNF253"]
assert s.published.sum()==179
print("Lost and added",s.loc[(s.original<.05)^(s.alternative<.05)])
assert (s.loc[s.published,"original"].lt(.05)==s.loc[s.published,"alternative"].lt(.05)).all()
print("Published names falling outside both MC3 lists:",", ".join(s.index[s.published & (s.original>=.05)]))
d = load(archive/"tissue.tsv")
n = load(archive/"samples.tsv").set_index("dataset")
exclude = set(Path("excluded.txt").read_text().split())
for k,h,l in [("KICH",66,65),("PAAD",145,145),("PCPG_aug",178,178),("PRAD",497,494),("LAML_wxs_hg19",146,146)]:
    assert (n.loc[k,"retained"],n.loc[k,"under500"])==(h,l)
    z=d.loc[(d.dataset==k)&~d.gene.isin(exclude)]
    a,b,t=[set(z.gene[z[c]<.05]) for c in ("original","alternative","published")]
    assert t<=a&b and len(t)==n.loc[k,"reported"]
    print(k,"published, original, alternative",len(t),len(a),len(b),"lost",sorted(a-b),"added",sorted(b-a))
