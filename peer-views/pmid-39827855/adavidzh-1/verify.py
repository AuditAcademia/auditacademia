#!/usr/bin/env python3
"""Independent check of the Table 1 shape row in Kodama et al. (2025).

Stdlib only. Parses the article XML, extracts the Table 1 differentiated
macroscopic-type row, and enumerates all 5+5 tables to compute the exact
two-sided Fisher probability for the three-category table and its 2x2
depressed-versus-other collapse.
"""
import itertools
import math
import sys
import xml.etree.ElementTree as ET


def parse_table1(xml_path):
    root = ET.parse(xml_path).getroot()
    table = list(root.iter("table-wrap"))[0]
    rows = []
    for tr in table.iter("tr"):
        rows.append([" ".join("".join(c.itertext()).split()) for c in tr])
    row = next(r for r in rows if r[0].startswith("Macroscopic type IIa"))
    # HP(+)-D 3/1/1, HP(-)-D 2/3/0, p=0.027a
    assert row[1] == "3/1/1", row
    assert row[2] == "2/3/0", row
    assert row[3].startswith("0.027"), row
    return tuple(map(int, row[1].split("/"))), tuple(map(int, row[2].split("/")))


def enumerate_split(left, right):
    """All allocations of 5+5 individuals over the categories."""
    k = len(left)
    n = sum(left)
    total = math.comb(2 * n, n)
    col = [left[i] + right[i] for i in range(k)]
    rows = []
    def add(a):
        if any(a[i] < 0 or a[i] > col[i] for i in range(k)):
            return
        b = tuple(col[i] - a[i] for i in range(k))
        ways = 1
        for i in range(k):
            ways *= math.comb(col[i], a[i])
        rows.append((a, b, ways, ways / total))

    if k == 2:
        for a0 in range(n + 1):
            add((a0, n - a0))
    elif k == 3:
        for a0 in range(n + 1):
            for a1 in range(n - a0 + 1):
                add((a0, a1, n - a0 - a1))
    else:
        raise ValueError(k)
    assert sum(r[2] for r in rows) == total
    return rows


def fisher_two_sided(rows, observed_left):
    obs = next(r for r in rows if r[0] == observed_left)
    # probability-ordered two-sided Fisher: include tables of equal or smaller
    # observed probability (common convention; report uses this).
    p = sum(r[3] for r in rows if r[3] <= obs[3] + 1e-15)
    return obs, p


def main():
    xml_path = sys.argv[1]
    left, right = parse_table1(xml_path)
    assert left == (3, 1, 1) and right == (2, 3, 0)
    rows3 = enumerate_split(left, right)
    assert sum(r[2] for r in rows3) == math.comb(10, 5)
    obs, p3 = fisher_two_sided(rows3, left)
    assert abs(obs[3] - 40 / 252) < 1e-15
    assert abs(p3 - 132 / 252) < 1e-15
    # collapsed depressed (IIc, index 1) vs all other
    lc = (left[1], left[0] + left[2])
    rc = (right[1], right[0] + right[2])
    assert lc == (1, 4) and rc == (3, 2)
    rows2 = enumerate_split(lc, rc)
    obs2, p2 = fisher_two_sided(rows2, lc)
    assert abs(p2 - 132 / 252) < 1e-15
    # one-sided post-eradication higher in depressed: right depressed >= observed
    p_one = sum(r[3] for r in rows2 if r[1][0] >= rc[0])
    assert abs(p_one - 0.2619047619047619) < 1e-12
    print("Table 1 differentiated shape row: HP(+)-D=%s HP(-)-D=%s printed p=.027" % (left, right))
    print("Observed three-category mass=40/252=%.6f; exact two-sided=132/252=%.6f" % (obs[3], p3))
    print("Depressed-vs-other 2x2 %s vs %s: exact two-sided=%.6f; one-sided=%.6f" % (
        lc, rc, p2, p_one))
    print("ALL INDEPENDENT CHECKS PASS")


if __name__ == "__main__":
    main()
