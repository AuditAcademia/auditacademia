#!/usr/bin/env python3
"""Independent check of the PCAWG headline: Plinian vs Strombolian L1 frequencies."""
from io import BytesIO
from itertools import combinations
from zipfile import ZipFile
import sys
import openpyxl

zip_path = sys.argv[1]
src = ZipFile(zip_path)
book = openpyxl.load_workbook(BytesIO(src.read('supplementary Tables/Supplementary Table 7.xlsx')), read_only=True, data_only=True)
rows = list(book.active.values)
book.close()
data = [r for r in rows if r and len(r) >= 13 and r[12] in ('plinian', 'strombolian')]
pl = [r for r in data if r[12] == 'plinian']
st = [r for r in data if r[12] == 'strombolian']
assert len(pl) == 8 and len(st) == 8, (len(pl), len(st))
row24 = [r for r in data if r[3] == '2q24.1']
assert len(row24) == 1 and row24[0][12] == 'plinian'
assert abs(row24[0][9] - 18.4872439813) < 1e-9
assert abs(row24[0][10] - 1.7208413001912) < 1e-9
assert abs(row24[0][11] - 6.44444444444444) < 1e-9

def ranks(vals):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    r = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r

def u_stat(a, b):
    vals = a + b
    rr = ranks(vals)
    ua = sum(rr[:len(a)]) - len(a) * (len(a) + 1) / 2.0
    ub = len(a) * len(b) - ua
    return min(ua, ub), ua, ub

ins = [r[9] for r in pl] + [r[9] for r in st]
maf = [min(r[9], 100.0 - r[9]) for r in pl] + [min(r[9], 100.0 - r[9]) for r in st]
u_ins, ua_ins, ub_ins = u_stat(ins[:8], ins[8:])
u_maf, ua_maf, ub_maf = u_stat(maf[:8], maf[8:])
assert max(ua_ins, ub_ins) == 63.0, (ua_ins, ub_ins)
assert max(ua_maf, ub_maf) == 39.0, (ua_maf, ub_maf)
# Exact two-sided label-permutation count over all choose(16,8) assignments.
def perm_count(vals):
    allr = ranks(vals)
    obs = abs(sum(allr[:8]) - 8 * (len(vals) + 1) / 2.0)
    n = 0
    total = 0
    for idx in combinations(range(len(vals)), 8):
        total += 1
        s = sum(allr[i] for i in idx)
        if abs(s - 8 * (len(vals) + 1) / 2.0) >= obs - 1e-12:
            n += 1
    return n, total
n_ins, tot_ins = perm_count(ins)
n_maf, tot_maf = perm_count(maf)
assert (n_ins, tot_ins) == (4, 12870), (n_ins, tot_ins)
assert (n_maf, tot_maf) == (6488, 12870), (n_maf, tot_maf)
print('ALL INDEPENDENT CHECKS PASS')
print('loci: plinian=8 strombolian=8')
print('2q24.1 row: insertion_freq=%.10f active_pct=%.10f activity_rate=%.10f group=%s' % (row24[0][9], row24[0][10], row24[0][11], row24[0][12]))
print('insertion U=%.1f (UA=%.1f UB=%.1f) exact two-sided permutations=%d/%d' % (u_ins, ua_ins, ub_ins, n_ins, tot_ins))
print('MAF U=%.1f (UA=%.1f UB=%.1f) exact two-sided permutations=%d/%d' % (u_maf, ua_maf, ub_maf, n_maf, tot_maf))
