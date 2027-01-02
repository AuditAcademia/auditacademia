"""Check saved findings with the standard library. Optional second argument checks rerun outputs."""

import csv, json, math, sys
from pathlib import Path

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results"


def obj(file):
    return json.loads((root / (file + ".json")).read_text(encoding="utf8"))


def rows(file):
    with (root / (file + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def similar(x, y):
    if isinstance(x, dict):
        return x.keys() == y.keys() and all(similar(v, y[k]) for k, v in x.items())
    if isinstance(x, list):
        return len(x) == len(y) and all(similar(a, b) for a, b in zip(x, y))
    if isinstance(x, float):
        return math.isclose(x, float(y), rel_tol=1e-8, abs_tol=1e-12)
    return x == y


r = obj("results")
c = obj("comparison")
plot = obj("figure3")
assert r["input_sha256"]["S1"] == c["S1_sha256"]
assert c["Craig_S1_sha256"] == plot["worksheet_sha256"]
genes = r["genes"]
assert genes["CT"] == dict(T=2773, U=4058, both=50, outside=16557)
total = sum(genes["CT"].values())
assert total == 23438 and sum(r["UV"]["classes"].values()) == 33345
assert genes["observed"] == total - 16557 == 6881 and 10004 - 6881 == 3123
opps = rows("opportunities")
assert sum(int(x["observed_CT"]) for x in opps) == total
expected = sum(
    int(x["observed_CT"]) * int(x["gene_sites"]) / int(x["sites"]) for x in opps
)
assert similar(expected, genes["expected"]) and round(expected, 2) == 9516.74
pairs = rows("neighbors")
assert len({p[k] for p in pairs for k in ("row_1", "row_2")}) == 2 * len(pairs) == 1040
cc = [p for p in pairs if p["event"] in ("CC>TT", "GG>AA")]
assert len(cc) == 363 and sum(int(p["cpg"]) for p in cc) == 26
assert {k for k in range(361) if round(100 * k / 360, 1) == 10} == {36}
# For p0 = 11/250 all binomial masses have denominator 250**n.
for k, n in [(36, 360), (26, 360), (26, 363)]:
    w = [math.comb(n, j) * 11**j * 239 ** (n - j) for j in range(n + 1)]
    exact = sum(v for v in w if v <= w[k]) / 250**n
    (p,) = [
        x["exact_two_sided"]
        for x in r["binomial"]
        if (x["n"], x["k"], x["p0"]) == (n, k, 0.044)
    ]
    assert math.isclose(exact, p, rel_tol=1e-10)
    print(k, n, format(exact, ".9g"))
assert len(r["S4"]["conflict"]) == 1 and r["S4"]["conflict"][0][:3] == [
    7050,
    175,
    "CLSTN2",
]
assert len(rows("codon_checks")) == 292 and not r["S4"]["mismatches"]
assert len(rows("breakpoints")) == 74 and r["S3"]["PTEN_distance"] == 12042
assert sum(r["S2"]["status"].values()) == 983 and r["S2"]["matches_exclusive"] == 680
assert [z["row"] for z in r["S2"]["predicted_coding"] if z["status"] == "N/A"] == [
    110,
    667,
    775,
]
assert r["validation"]["resolved"] == 470 and r["validation"]["label_changes"] == 61
s = rows("spectra")
for k, n, ct, pre in [("hom", 427, 352, 330), ("het", 501, 266, 242)]:
    (z,) = [
        x
        for x in s
        if (x["region"], x["subset"], x["zygosity"]) == ("1q", "isolated", k)
    ]
    assert [int(z[t]) for t in ["n", "CT", "preceding_Y_in_CT"]] == [n, ct, pre]
assert (
    c["Craig"]["ref_matches"] == 35543 and c["Craig_as_labeled"]["ref_matches"] == 7476
)
assert c["Craig_as_labeled"]["off_contig"] == 166
assert c["shared_hg19"]["n"] == c["shared_hg18"]["n"] == 28703
assert c["Pleasance"]["preceding_Y"] == r["UV"]["preceding_Y"]["events"] == 21459
assert c["Craig"]["preceding_Y"] == 23718
f = rows("figure3")
assert (
    len(f) == 96
    and round(sum(float(z["plot_pct"]) for z in f if z["change"] == "CT"), 1) == 72.8
)
n = sum(
    float(z["reverse_complement"])
    for z in f
    if z["change"] == "CT" and z["flanks"][0] in "CT"
)
assert math.isclose(n, 23718 / 35543 * 100, rel_tol=1e-10)
assert round(plot["unchanged_flanks"]["half_sum_absolute_gap_pp"], 2) == 1.80
assert round(plot["reverse_complement"]["half_sum_absolute_gap_pp"], 2) == 30.21
if len(sys.argv) > 2:
    other = Path(sys.argv[2])
    for path in root.iterdir():
        if path.suffix not in [".json", ".csv"]:
            continue
        q = other / path.name
        if path.suffix == ".json":
            assert similar(obj(path.stem), json.loads(q.read_text("utf8"))), path
        else:
            assert path.read_text("utf8") == q.read_text("utf8"), path
print("Gene, doublet, validation, timing and downstream checks passed.")
