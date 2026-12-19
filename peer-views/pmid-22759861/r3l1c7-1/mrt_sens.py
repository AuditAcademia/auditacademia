"""Sensitivity of the exact RB1/TP53 exclusion tail to one hypothetical extra TP53 mark (check 7.14).
Same uniform-margin null and DP as mrt_check.py (copied core, so it can run on modified matrices).
Usage: python mrt_sens.py fig3_matrix.tsv
"""
import sys, math
from functools import lru_cache
from collections import Counter

rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
genes = [r[0] for r in rows]
M0 = [[int(v) for v in r[1:]] for r in rows]
CL = [(c, f) for c in range(6) for f in (0, 1)]
IDX = {k: i for i, k in enumerate(CL)}


def placements(state, t, setflag=False):
    act = [i for i, (c, f) in enumerate(CL) if c >= 1 and state[i] > 0]

    def rec(j, left, ks):
        if j == len(act):
            if left == 0:
                yield ks
            return
        i = act[j]; rest = sum(state[a] for a in act[j + 1:])
        for k in range(max(0, left - rest), min(state[i], left) + 1):
            yield from rec(j + 1, left - k, ks + [(i, k)])

    for ks in rec(0, t, []):
        new = list(state); w = 1; ov = 0
        for i, k in ks:
            if not k:
                continue
            c, f = CL[i]; w *= math.comb(state[i], k); new[i] -= k
            new[IDX[(c - 1, 1 if setflag else f)]] += k
            ov += k if f == 1 else 0
        yield tuple(new), w, ov


def collapse(state):
    s = [0] * len(CL)
    for i, (c, f) in enumerate(CL):
        s[IDX[(c, 0)]] += state[i]
    return tuple(s)


@lru_cache(maxsize=None)
def complete(order, state):
    if not order:
        return 1 if all(state[i] == 0 for i, (c, f) in enumerate(CL) if c > 0) else 0
    if sum(state[i] * c for i, (c, f) in enumerate(CL)) != sum(order):
        return 0
    return sum(w * complete(order[1:], collapse(ns)) for ns, w, _ in placements(state, order[0]))


def tail(M):
    G = {g: sum(r) for g, r in zip(genes, M)}
    caps = Counter(sum(M[i][c] for i in range(12)) for c in range(len(M[0])))
    init = [0] * len(CL)
    for c, n in caps.items():
        if c:
            init[IDX[(c, 0)]] = n
    init = tuple(init)
    rest = tuple(sorted([G[g] for g in genes if g not in ('TP53', 'RB1')], reverse=True))
    dist = Counter()
    for s1, w1, _ in placements(init, G['TP53'], setflag=True):
        for s2, w2, ov in placements(s1, G['RB1']):
            dist[ov] += w1 * w2 * complete(rest, collapse(s2))
    tp, rb = genes.index('TP53'), genes.index('RB1')
    o = sum(M[tp][c] and M[rb][c] for c in range(len(M[0])))
    return o, sum(v for k, v in dist.items() if k <= o) / sum(dist.values())


tp = genes.index('TP53')
print('as displayed: overlap %d, tail %.6f' % tail(M0))
for label, col in (('RB1-only column 315 gains TP53', 314), ('LRRC7-only column 301 gains TP53', 300),
                   ('an empty column gains TP53', [c for c in range(316) if not any(M0[i][c] for i in range(12))][0])):
    M = [r[:] for r in M0]; M[tp][col] = 1
    print('%s: overlap %d, tail %.6f' % ((label,) + tail(M)))
