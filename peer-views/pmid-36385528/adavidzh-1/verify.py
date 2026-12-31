"""Independent checks of the Galeano Nino et al. (2022) report headline.

Inputs (publisher files; hashes below):
  galeano/41586_2022_5435_MOESM3_ESM.xlsx  Supplementary Tables 1-11
  galeano/code/patient_samples/out/headneck_gex_16s_mix_dedup_updated.csv
Run: python3 -I -B verify.py galeano
"""
import collections
import hashlib
import re
import sys
from pathlib import Path

import openpyxl

base = Path(sys.argv[1])
book_path = base / "41586_2022_5435_MOESM3_ESM.xlsx"
csv_path = base / "code/patient_samples/out/headneck_gex_16s_mix_dedup_updated.csv"

EXPECTED = {
    "galeano/article.pdf": "18541d4299a151d128b01de0753cdf6a1d92bcac93729313e507685f8d66f169",
    "galeano/article.xml": "e2bf16d80fefb9c8622a3cfd5c34ea894df1af041e644ce5d68c4f77fd6ceadf",
    "galeano/41586_2022_5435_MOESM1_ESM.pdf": "0b07888e0fa3ec70e0c8936dced304715287ad85b29a7b72f2ef98376620f87b",
    "galeano/41586_2022_5435_MOESM2_ESM.pdf": "0509378d6e2a51bc0096ddcbf9f2c905a1b3f0b90636b7bb9e15ca51896a7211",
    "galeano/41586_2022_5435_MOESM3_ESM.xlsx": "6037ae8d0477002abdbf07eeadf7bcbf3a670621290c30b1a75fabe7ec66781a",
    "galeano/41586_2022_5435_MOESM4_ESM.mp4": "75d6febe8b01053dc5f931bbd9b445e36d3ec68b82a81a6c2ad7ac3461d64a91",
    "galeano/41586_2022_5435_MOESM5_ESM.mp4": "46870bdf3a40c59ca634e35fce4322faf9e9aa4b2f4ce97bd27be9a70df5a4fb",
    "galeano/41586_2022_5435_MOESM6_ESM.mp4": "7d2df33390d92b13f241b3ee51ef299429bcc30bbd85e6e1cf3e3968f8a75462",
}
for rel, expected in EXPECTED.items():
    digest = hashlib.sha256((base / rel.removeprefix("galeano/")).read_bytes()).hexdigest()
    assert digest == expected, (rel, digest)
normalized = hashlib.sha256(csv_path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
assert normalized == "affa13fb68367dc3452af746ee39405aa3c377368100592dfff87960ab9e499c", normalized
print("all input hashes match")


def bh(pvalues):
    """Benjamini-Hochberg adjusted p values with step-up monotonicity."""
    n = len(pvalues)
    order = sorted(range(n), key=lambda i: pvalues[i])
    adjusted = [0.0] * n
    running = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        running = min(running, pvalues[idx] * n / rank)
        adjusted[idx] = min(1.0, running)
    return adjusted


wb = openpyxl.load_workbook(book_path, read_only=True, data_only=True)
t4 = list(wb["Supplementary Table 4"].values)
starts = [i for i, row in enumerate(t4) if row[1] == "Target name"]
assert len(starts) == 10
blocks = []
for j, start in enumerate(starts):
    end = starts[j + 1] if j + 1 < len(starts) else len(t4)
    rows = [r for r in t4[start + 1 : end] if r[1] and isinstance(r[3], (int, float))]
    blocks.append((t4[start - 2][0], rows))
assert [len(rows) for _, rows in blocks] == [71] * 9 + [52]
assert sum(len(rows) for _, rows in blocks) == 691

expected_counts = [(16, 0), (35, 28), (35, 31), (38, 30), (26, 20),
                   (31, 20), (6, 1), (17, 5), (11, 1), (39, 38)]
max_gap = 0.0
for (title, rows), (raw_n, adj_n) in zip(blocks, expected_counts):
    p = [float(r[3]) for r in rows]
    stored = [float(r[4]) for r in rows]
    assert all(0 <= x <= 1 for x in p + stored)
    recomputed = bh(p)
    gap = max(abs(a - b) for a, b in zip(recomputed, stored))
    max_gap = max(max_gap, gap)
    assert gap < 1e-10, (title, gap)
    assert sum(x < 0.05 for x in p) == raw_n
    assert sum(x < 0.05 for x in recomputed) == adj_n
assert max_gap < 1e-10
print("Table 4: 10 blocks, 691 rows, all stored adjusted P reproduced; max gap %.2e" % max_gap)

oral_epi = {r[1]: r for r in blocks[0][1]}
assert round(float(oral_epi["Ki-67"][3]), 8) == 0.02470167
assert round(float(oral_epi["Ki-67"][4]), 8) == 0.17538184
assert round(float(oral_epi["p53"][3]), 8) == 0.04636983
assert round(float(oral_epi["p53"][4]), 8) == 0.20576611
assert round(float(oral_epi["SMA"][4]), 8) == 0.08161289
assert sum(float(r[3]) < 0.05 for r in blocks[0][1]) == 16
assert sum(float(r[4]) < 0.05 for r in blocks[0][1]) == 0
print(
    "Headline block: oral epithelium 16/71 raw P<0.05, 0/71 adjusted P<0.05; "
    "Ki-67 P %.8f q %.8f; p53 P %.8f q %.8f"
    % (oral_epi["Ki-67"][3], oral_epi["Ki-67"][4], oral_epi["p53"][3], oral_epi["p53"][4])
)

colorectal_epi = {r[1]: r for r in blocks[3][1]}
assert round(float(colorectal_epi["Ki-67"][4]), 8) == 3.036e-05
assert round(float(colorectal_epi["p53"][4]), 8) == 0.00031443
assert round(float(colorectal_epi["Phospho-p90 RSK  (T359/S363)"][4]), 8) == 0.00022918
assert sum(float(r[3]) < 0.05 for r in blocks[3][1]) == 38
assert sum(float(r[4]) < 0.05 for r in blocks[3][1]) == 30
print("Colorectal epithelium: 38/71 raw P<0.05, 30/71 adjusted P<0.05")

t10 = list(wb["Supplementary Table 10"].values)
headers = [
    (i, int(re.search(r"Total Single Cells=(\d+)", x).group(1)), x.split()[0])
    for i, x in enumerate(t10[4])
    if isinstance(x, str) and "Total Single Cells=" in x
]
assert [s for _, _, s in headers] == ["OSCC_11", "OSCC_12", "OSCC_13", "OSCC_14", "OSCC_15", "OSCC_16", "OSCC_17"]
assert sum(n for _, n, _ in headers) == 41723
counts = {s: collections.Counter() for _, _, s in headers}
totals = {s: 0 for _, _, s in headers}
for row in t10[6:205]:
    for col, _, sample in headers:
        genus, number = row[col], row[col + 1]
        if isinstance(genus, str) and isinstance(number, (int, float)):
            counts[sample][genus] += int(number)
            totals[sample] += int(number)
assert sum(totals.values()) == 18913
assert sum(counts[s]["Fusobacterium"] for _, _, s in headers) == 6409
assert sum(counts[s]["Treponema"] for _, _, s in headers) == 5879
assert counts["OSCC_11"]["Fusobacterium"] == 4134
assert abs(6409 / 18913 - 0.3388674456722889) < 1e-12
assert abs(5879 / 18913 - 0.31084439274573045) < 1e-12
assert abs(4134 / 6380 - 0.647962382445141) < 1e-12
assert abs((6409 - 4134) / (41723 - 6380) - 0.06436918201624084) < 1e-12
print(
    "Table 10: 41,723 cells; 18,913 genus-cell pairs; Fusobacterium 6,409 "
    "(33.89%) and Treponema 5,879 (31.08%); OSCC_11 4,134/6,380 (64.8%), "
    "other specimens 2,275/35,343 (6.44%)"
)
print("ALL INDEPENDENT CHECKS PASS")
