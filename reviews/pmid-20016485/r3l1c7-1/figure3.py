"""Read the 96 vector bars of Craig Fig. 3A and compare four bookkeeping rules.
No input is fitted. The six printed classes and AA, AC, ... TT labels run left to right.
"""

from pathlib import Path
from collections import Counter
import sys, csv, hashlib, json, struct
import xlrd, fitz

ref, out = map(Path, sys.argv[1:3])
out.mkdir(exist_ok=True, parents=True)
pdf = ref / "craig.pdf"
book = ref / "craig2.xls"
doc = fitz.open(pdf)
page = doc[5]
assert "Figure 3." in page.get_text()
bars = sorted(
    [
        q["rect"]
        for q in page.get_drawings()
        if q["fill"]
        and 1.55 < q["rect"].width < 1.64
        and abs(q["rect"].y1 - 244.212) < 0.01
    ],
    key=lambda r: r.x0,
)
assert len(bars) == 96
h = sum(r.height for r in bars)
# Independent sparse decoder of UCSC 2bit. Account for N runs, ignore soft masking.
g = (ref / "hg19.2bit").open("rb")
endian = ">" if g.read(4) == b"\x1aA\x27C" else "<"


def u():
    return struct.unpack(endian + "I", g.read(4))[0]


g.seek(0)
assert u() == 0x1A412743 and u() == 0
n = u()
u()
lookup = {}
for i in range(n):
    name = g.read(g.read(1)[0]).decode()
    lookup[name] = u()


def data(c):
    g.seek(lookup[c])
    size = u()
    runs = u()
    starts = [u() for _ in range(runs)]
    end = [v + u() for v in starts]
    g.seek(8 * u() + 4, 1)
    return size, starts, end, g.tell()


from bisect import bisect_right

cache = {}


def tri(c, p):
    if c not in cache:
        cache[c] = data(c)
    length, starts, ends, base = cache[c]
    idx = p - 2
    assert 0 <= idx < length - 2
    j = bisect_right(starts, idx + 2)
    assert j == 0 or ends[j - 1] <= idx
    g.seek(base + idx // 4)
    z = g.read(2)
    return "".join(
        "TCAG"[(z[k // 4] >> (6 - 2 * (k % 4))) & 3]
        for k in range(idx % 4, idx % 4 + 3)
    )


def co(b):
    return b.translate(str.maketrans("ACGT", "TGCA"))


rules = ["reverse_complement", "complement_only", "reverse_only", "unchanged_flanks"]
counts = {label: Counter() for label in rules}
s = xlrd.open_workbook(book).sheet_by_index(0)
n = 0
for row in range(7, s.nrows):
    t, c, p, a, b = s.row_values(row, 0, 5)
    if t != "SNV":
        continue
    n += 1
    x = tri("chr" + (c if isinstance(c, str) else str(int(c))), int(p))
    assert x[1] == a
    flanks = x[0] + x[2]
    if a in "AG":
        a, b = co(a), co(b)
        orders = [co(flanks)[::-1], co(flanks), flanks[::-1], flanks]
    else:
        orders = [flanks] * 4
    for label, context in zip(rules, orders):
        counts[label][a + b + context] += 1
g.close()
keys = [
    t + i + j
    for t in ("CA", "CG", "CT", "TA", "TC", "TG")
    for i in "ACGT"
    for j in "ACGT"
]
rows = [
    dict(
        change=k[:2],
        flanks=k[2:],
        plot_pct=100 * bar.height / h,
        **{l: 100 * counts[l][k] / n for l in rules},
    )
    for k, bar in zip(keys, bars)
]
with (out / "figure3.csv").open("w", newline="", encoding="utf8") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
stats = {}
for label in ["plot_pct"] + rules:
    ct = sum(r[label] for r in rows if r["change"] == "CT")
    left = sum(r[label] for r in rows if r["change"] == "CT" and r["flanks"][0] in "CT")
    stats[label] = dict(
        CT=ct,
        preceding_Y_and_CT=left,
        half_sum_absolute_gap_pp=sum(abs(r[label] - r["plot_pct"]) for r in rows) / 2,
        CT_half_sum_absolute_gap_pp=sum(
            abs(r[label] - r["plot_pct"]) for r in rows if r["change"] == "CT"
        )
        / 2,
        top_two_CT_pct_within_CT=sorted(
            [(100 * r[label] / ct, r["flanks"]) for r in rows if r["change"] == "CT"],
            reverse=True,
        )[:2],
    )
stats.update(
    n=n,
    pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),
    worksheet_sha256=hashlib.sha256(book.read_bytes()).hexdigest(),
)
(out / "figure3.json").write_text(
    json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf8", newline="\n"
)
