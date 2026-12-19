"""Independent checks using the original workbook, decimal BH and exact combinatorics."""

from pathlib import Path
from decimal import Decimal as D, localcontext
from collections import Counter
from math import comb, isclose, log10, sqrt
import sys, csv, json
import xlrd

book = xlrd.open_workbook(sys.argv[1])
out = Path(sys.argv[2])
s = book.sheet_by_name("S5-qscore")
tests = {
    i: D(str(s.cell_value(i, 12)))
    for i in range(2, s.nrows)
    if s.cell_type(i, 12) == xlrd.XL_CELL_NUMBER
}
positive = {i: p for i, p in tests.items() if s.cell_value(i, 5)}


def adjust(values):
    q = {}
    v = D(1)
    for rank, i in reversed(list(enumerate(sorted(values, key=values.get), 1))):
        v = min(v, values[i] * len(values) / rank)
        q[i] = v
    return q


def names(indices):
    return {s.cell_value(i, 1) for i in indices}


with localcontext() as ctx:
    ctx.prec = 32
    a = adjust(positive)
    b = adjust(tests)
    score = {i: round(-log10(max(a.get(i, 1), 1e-16)), 2) for i in tests}
    assert all(score[i] == s.cell_value(i, 16) for i in tests)
    assert len(tests) == 17691 and len(a) == 3311
    pub = names(i for i, x in score.items() if x >= 1)
    pre = names(i for i, x in a.items() if x <= D("0.1"))
    post = names(i for i, x in b.items() if x <= D("0.1"))
    assert (len(pub), len(pre), len(post)) == (77, 74, 21)
    assert post < pre < pub and pub - pre == {"MNAT1", "EXOC2", "ROS1"}
    assert all(tests[i] == 1 for i in tests if i not in positive)
    union = names(i for i in tests if s.cell_value(i, 19) == "Y")
    assert pub < union and len(union) == 112
    if (out / "all_rows.csv").exists():
        with (out / "all_rows.csv").open(encoding="utf8") as f:
            rows = list(csv.DictReader(f))
        assert len(rows) == len(tests)
        for row in rows:
            i = int(row["s5_row"]) - 1
            assert isclose(float(row["q_positive"]), float(a.get(i, 1)), rel_tol=1e-12)
            assert isclose(float(row["q_all"]), float(b[i]), rel_tol=1e-12)

panel = book.sheet_by_index(2)
j = panel.row_values(1).index("GPCR")
genes = {
    panel.cell_value(i, 1) for i in range(2, panel.nrows) if panel.cell_value(i, j) == 1
}
ss = book.sheet_by_index(3)
ad = "Lung Cancer (Adenocarcinoma)"
cases = Counter(
    r[14]
    for r in (ss.row_values(i) for i in range(2, ss.nrows))
    if r[1] in genes and r[3] == "protein-altering" and r[15] == ad
)
assert (sum(cases.values()), len(cases)) == (58, 32)
assert book.sheet_by_index(1).col_values(1).count(ad) == 57
f = book.sheet_by_index(17).cell_value(2, 4)
tail = sum(comb(156, k) * f**k * (1 - f) ** (156 - k) for k in range(7, 157))
assert isclose(tail, 0.6342826, abs_tol=1e-7)
z = json.loads((out / "summary.json").read_text("utf8"))
assert sorted(post) == z["BH"]["passed_full"]
assert z["BH"]["conditional"] == dict(genes=23, rows=66)
assert z["BH"]["gene_Bonferroni_BH"] == 18
assert z["selection35"]["both_same_group"] == 12
assert len(z["selection35"]["no_combined_pass_has_hit"]) == 9
assert [z["S7"][k] for k in ["above_one", "match_event"]] == [40, 231]
assert [
    z["predictions"][k]
    for k in ["multi_path_match", "unique_majority", "printed_majority"]
] == [52, 331, 717]
assert len(z["predictions"]["S5_mut_differences"]) == 21
x = json.loads((out / "colony_check.json").read_text("utf8"))["unpaired_replication"]
assert x["exact_MWU"] == x["p_permutation"] == 2 / comb(6, 3)
# With df=4 the two-tailed t probability integrates to 1 - (3u-u^3)/2.
t = (
    (904 - 596)
    / 3
    / sqrt(
        (
            sum((v - 904 / 3) ** 2 for v in (268, 312, 324))
            + sum((v - 596 / 3) ** 2 for v in (216, 184, 196))
        )
        / 6
    )
)
u = t / sqrt(4 + t * t)
assert isclose(x["p"], 1 - (3 * u - u**3) / 2, rel_tol=1e-11)
print("Verified the scores, lists, pathway counts, copy example and colony tests.")
