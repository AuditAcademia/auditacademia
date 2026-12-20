"""Independent coordinate, fraction and count checks. Use with the output CSVs.
python -I crosscheck.py /path/to/inputs
Uses Biopython's alignments in the reverse direction, with pandas merges.
"""

import gzip, sys
from pathlib import Path
import pandas as pd
import numpy as np
from Bio import Align
from scipy.stats import hypergeom

d = Path(sys.argv[1])


def load(f, skip=0):
    a = pd.read_excel(d / f, skiprows=skip, keep_default_na=False)
    name = a.columns[1 if skip else 0]
    a[name] = a[name].astype(str).str.replace(r"\.0$", "", regex=True)
    a[name] = a[name].replace({"23": "X"})
    return a


org = load("pub1.xls")
a = load("craig2.xls", 6)
a = a[a.Type == "SNV"].copy()
a["start0"] = a.hg18pos - 1
# Convert the later coordinates back to the older assembly using aligned blocks.
index = {k: df.start0.sort_values() for k, df in a.groupby("Chr")}
mapped = []
with gzip.open(d / "hg18ToHg19.over.chain.gz", "rt") as f:
    for al in Align.parse(f, "chain"):
        t, q = al.target.id[3:], al.query.id[3:]
        if q not in index:
            continue
        old, new = al.coordinates
        source = index[q]
        for j in np.flatnonzero((np.diff(old) > 0) & (np.diff(new) != 0)):
            l, h = sorted((new[j], new[j + 1]))
            x, y = source.values.searchsorted([l, h])
            if x == y:
                continue
            reverse = new[j] > new[j + 1]
            for i, v in source.iloc[x:y].items():
                offset = h - 1 - v if reverse else v - l
                mapped.append((i, t, int(old[j] + offset + 1), reverse))
m = pd.DataFrame(
    mapped, columns=["row", "Chromosome", "Position", "reverse"]
).drop_duplicates()
print("reverse candidates", len(m), "multiple", m.row.duplicated(keep=False).sum())
m["multiple"] = m.row.duplicated(keep=False)
m = m.set_index("row").join(a)
for old, new in [("Reference", "Ref"), ("Mutant", "Alt")]:
    m[old] = m[new].where(
        ~m.reverse, m[new].str.translate(str.maketrans("ACGT", "TGCA"))
    )
k = ["Chromosome", "Position", "Reference", "Mutant"]
m = m.reset_index().merge(org[k], on=k, how="inner")
print("shared", len(m), "collisions", m.row.duplicated().sum(), m.duplicated(k).sum())
assert not m.row.duplicated().any() and not m.duplicated(k).any()
df = org.merge(m, on=k, how="left", validate="one_to_one")
m = df.Type == "SNV"
assert len(df) == 33345 and m.sum() == 28703
print("reverse matches", m.sum())
c = df.Chromosome
pos = df.Position
n = pd.Series(np.nan, index=df.index)
l = pd.Series(0, index=df.index)
for chrom, x, y, b, cn in load("pub5.xls").itertuples(index=False, name=None):
    n[(c == chrom) & pos.between(x, y)] = cn
for chrom, x, y in load("pub6.xls").itertuples(index=False, name=None):
    l[(c == chrom) & pos.between(x, y)] = y - x + 1
q = (c == "1") & pos.between(144101324, 247165315)
x = (c == "X") & (n == 1) & pos.between(2709521, 154584236)
other = (c != "X") & (l > 0) & ~q
outside = (c != "X") & (l == 0)
for reg, key in [(x, "X"), (other, "other_LOH"), (outside, "outside_LOH"), (q, "1q")]:
    for z in ["het", "hom"] if key == "1q" else ["het"]:
        b = reg & (df.Zygosity == z)
        match = pd.read_csv("retention.csv").set_index("region").loc[key + "_" + z]
        assert b.sum() == match.total and (b & m).sum() == match.matched
amb = df.multiple == True
print("any extra target", amb.sum())
for reg, key in [(x, "X"), (other, "other_LOH"), (outside, "outside_LOH"), (q, "1q")]:
    for z in ["het", "hom"] if key == "1q" else ["het"]:
        t = reg & m & ~amb & (df.Zygosity == z)
        print(
            "unambiguous",
            key,
            z,
            t.sum(),
            (t & (df.Reference + df.Mutant).isin(["TG", "AC"])).sum(),
        )
m1 = df[q & m]


def fraction(s):
    r = m1[s + " Alleles"].str.split(",", expand=True).astype(int)
    return r[1] / (r[0] + r[1])


v = pd.concat([fraction(s) for s in ("GSC", "Illumina", "TGen")], axis=1).median(axis=1)
band = np.floor(v * 4 + 0.5).clip(1, 4).astype(int)
change = (m1.Reference + m1.Mutant).replace(
    {"AC": "TG", "GT": "CA", "GA": "CT", "AG": "TC", "GC": "CG", "AT": "TA"}
)
obs = pd.crosstab(band, change)
exp = pd.read_csv("multiplicity.csv").set_index("band")
assert np.array_equal(obs, exp[obs.columns])
assert (fraction("Pleasance")[(change == "TG") & (band == 1)] < 0.375).all()
assert (n[q & m] == 4).all()
print("1q verified", obs.to_dict("list"))
print(
    "1q no extra target",
    pd.crosstab(band[m1.multiple == False], change).to_dict("list"),
)
for row in pd.read_csv("tests.csv").itertuples():
    x, N, y, M = row.x, row.n, row.y, row.m
    z = np.arange(max(0, x + y - M), min(x + y, N) + 1)
    w = hypergeom.logpmf(z, N + M, N, x + y)
    val = np.logaddexp.reduce(w[w <= w[z == x][0] + 1e-9])
    if row.two_sided_Fisher > 0:
        log_p = np.log(row.two_sided_Fisher)
    if row.two_sided_Fisher == 0:
        from decimal import Decimal

        source = pd.read_csv("tests.csv", dtype=str).iloc[row.Index].two_sided_Fisher
        log_p = float(Decimal(source).ln())
    assert abs(val - log_p) < 1e-6, (row.comparison, val, log_p)
print("verified probability ordering for all tests, including underflow case")
