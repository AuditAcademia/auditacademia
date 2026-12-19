"""Independent exact calculations for the mutation relation test claims (r3l1c7-2 checks 1.5, 6.4, 6.11, 7.14).
Written without reading the report's pairs.py / sample.py.
Null model: every binary 12 x n matrix with the displayed gene totals and sample totals is equally likely
(samples labelled). Counting is exact (Python integers) by dynamic programming over rows grouped by
(remaining capacity, flag), where the flag marks rows that received a focal gene.
Also: a hypergeometric check with only the two gene totals fixed, and the archived sampler ported from
MutationRelation.pm.R (commit b44b6c7d, read as text, not executed) to test mark loss.
Usage: python mrt_check.py fig3_matrix.tsv
"""
import sys, math, random
from functools import lru_cache
from collections import Counter
from scipy import stats

rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
genes = [r[0] for r in rows]
M = [[int(v) for v in r[1:]] for r in rows]
G = {g: sum(r) for g, r in zip(genes, M)}
ncol = len(M[0])
colsize = [sum(M[i][c] for i in range(12)) for c in range(ncol)]
caps = Counter(s for s in colsize if s > 0)
print('gene totals', G, '| nonempty columns by size', dict(sorted(caps.items())))
CL = [(c, f) for c in range(5) for f in (0, 1)]
IDX = {k: i for i, k in enumerate(CL)}
init = [0] * 10
for c, n in caps.items():
    init[IDX[(c, 0)]] = n
init = tuple(init)


def placements(state, t, setflag=False):
    """yield (new_state, weight, overlap) for choosing t distinct rows with capacity >= 1."""
    act = [i for i, (c, f) in enumerate(CL) if c >= 1 and state[i] > 0]

    def rec(j, left, ks):
        if j == len(act):
            if left == 0:
                yield ks
            return
        i = act[j]
        rest = sum(state[a] for a in act[j + 1:])
        for k in range(max(0, left - rest), min(state[i], left) + 1):
            yield from rec(j + 1, left - k, ks + [(i, k)])

    for ks in rec(0, t, []):
        new = list(state); w = 1; ov = 0
        for i, k in ks:
            if k == 0:
                continue
            c, f = CL[i]
            w *= math.comb(state[i], k)
            new[i] -= k
            new[IDX[(c - 1, 1 if setflag else f)]] += k
            if f == 1:
                ov += k
        yield tuple(new), w, ov


def collapse(state):
    s = [0] * 10
    for i, (c, f) in enumerate(CL):
        s[IDX[(c, 0)]] += state[i]
    return tuple(s)


@lru_cache(maxsize=None)
def complete(order, state):
    """number of ways to place genes in `order` (tuple of totals) from state, consuming all capacity."""
    if not order:
        return 1 if all(state[i] == 0 for i, (c, f) in enumerate(CL) if c > 0) else 0
    t, rest = order[0], order[1:]
    if sum(state[i] * c for i, (c, f) in enumerate(CL)) != t + sum(rest):
        return 0
    return sum(w * complete(rest, collapse(ns)) for ns, w, _ in placements(state, t))


others = tuple(sorted((G[g] for g in genes), reverse=True))
TOTAL = complete(others, init)
print('number of labelled tables with these margins: %.6e' % TOTAL)


def overlap_dist(a, b):
    """exact distribution of |a & b| under the uniform-margin null.
    TP53 (if not in the pair) is placed first; gene a marks rows with a flag; gene b chooses k_c rows from each
    capacity class (weight C(h_c, k_c)); within a class the number of flagged rows hit is hypergeometric, and the
    completion count depends only on the collapsed capacities, so both factors multiply."""
    first = [] if 'TP53' in (a, b) else ['TP53']
    rest = [G[g] for g in genes if g not in (a, b) and g not in first]
    rest = tuple(sorted(rest, reverse=True))
    starts = [(init, 1)]
    for g in first:
        starts = [(collapse(s), w) for s, w, _ in placements(init, G[g])]
    dist = Counter()
    for s0, w0 in starts:
        for s1, w1, _ in placements(s0, G[a], setflag=True):
            # capacity classes ignoring flags
            col = collapse(s1)
            for s2c, w2, _ in placements(col, G[b]):
                # recover k_c (rows of capacity c chosen by b): new_c = col_c - k_c + k_{c+1}, from the top down
                k = {}; carry = 0
                for c in range(4, 0, -1):
                    k[c] = col[IDX[(c, 0)]] - (s2c[IDX[(c, 0)]] - carry)
                    carry = k[c]
                n_done = complete(rest, s2c)
                if not n_done:
                    continue
                poly = [1]
                for c in range(1, 5):
                    h = col[IDX[(c, 0)]]; f = s1[IDX[(c, 1)]]; kc = k[c]
                    if kc == 0:
                        continue
                    row = [math.comb(f, i) * math.comb(h - f, kc - i) for i in range(min(f, kc) + 1)]
                    poly = [sum(poly[i] * row[j - i] for i in range(len(poly)) if 0 <= j - i < len(row))
                            for j in range(len(poly) + len(row) - 1)]
                base = w0 * w1 * n_done
                for ov, m in enumerate(poly):
                    if m:
                        dist[ov] += base * m
    tot = sum(dist.values())
    assert tot == TOTAL, (a, b, tot, TOTAL)
    return {kk: v / tot for kk, v in sorted(dist.items())}


def obs_overlap(a, b):
    ia, ib = genes.index(a), genes.index(b)
    return sum(M[ia][c] and M[ib][c] for c in range(ncol))


d = overlap_dist('TP53', 'RB1')
o = obs_overlap('TP53', 'RB1')
tail = sum(p for k, p in d.items() if k <= o)
print('TP53 & RB1: observed overlap %d, expected %.4f, exact P(overlap <= %d) = %.6f' % (
    o, sum(k * p for k, p in d.items()), o, tail))
hg = stats.hypergeom(ncol, G['TP53'], G['RB1']).cdf(o)
hg302 = stats.hypergeom(sum(caps.values()), G['TP53'], G['RB1']).cdf(o)
print('  hypergeometric with only the two gene totals fixed: N=316 %.5f, N=302 nonempty columns %.5f' % (hg, hg302))
d2 = overlap_dist('EMR3', 'FAT3'); o2 = obs_overlap('EMR3', 'FAT3')
print('EMR3 & FAT3: observed overlap %d, exact P(overlap >= %d) = %.6f' % (o2, o2, sum(p for k, p in d2.items() if k >= o2)))

# exclusion tails for every pair; record the minimum
pairtail = {}
for i in range(12):
    for j in range(i + 1, 12):
        a, b = genes[i], genes[j]
        dd = overlap_dist(a, b); ob = obs_overlap(a, b)
        pairtail[(a, b)] = (sum(p for k, p in dd.items() if k <= ob), sum(p for k, p in dd.items() if k >= ob), ob)
ex = sorted(pairtail.items(), key=lambda kv: kv[1][0])
co = sorted(pairtail.items(), key=lambda kv: kv[1][1])
print('66 pairs. smallest exclusion tails:', [(k, round(v[0], 6)) for k, v in ex[:3]])
print('          smallest concurrence tails:', [(k, round(v[1], 6)) for k, v in co[:3]])
cut = pairtail[('RB1', 'TP53')][0] if ('RB1', 'TP53') in pairtail else pairtail[('TP53', 'RB1')][0]
# can a non-TP53 pair reach the cutoff at all? minimum possible exclusion tail = P(overlap = 0)
minp0 = min(overlap_dist(a, b).get(0, 0) for (a, b) in pairtail if 'TP53' not in (a, b))
print('minimum over non-TP53 pairs of P(overlap = 0): %.4f (cutoff %.6f)' % (minp0, cut))

# family-wise chance that some TP53 pair has exclusion tail <= cut
thr = {}
for g in genes:
    if g == 'TP53':
        continue
    dd = overlap_dist('TP53', g)
    acc = 0; best = -1
    for k, p in sorted(dd.items()):
        acc += p
        if acc <= cut * (1 + 1e-12):
            best = k
    thr[g] = best          # overlaps <= best are 'hits'
print('per-gene hit thresholds (overlap with TP53 at or below which tail <= cutoff):', thr)
rest_genes = [g for g in genes if g != 'TP53']


@lru_cache(maxsize=None)
def avoid(k, state):
    if k == len(rest_genes):
        return 1 if all(state[i] == 0 for i, (c, f) in enumerate(CL) if c > 0) else 0
    g = rest_genes[k]
    return sum(w * avoid(k + 1, ns) for ns, w, ov in placements(state, G[g]) if ov > thr[g])


A = sum(w * avoid(0, s1) for s1, w, _ in placements(init, G['TP53'], setflag=True))
print('exact P(some TP53 pair reaches exclusion tail <= %.6f) = %.6f' % (cut, 1 - A / TOTAL))

# archived sampler, ported line by line
def sample_v1(X, rng):
    pool = Counter()
    for gi, row in enumerate(X):
        pool[gi] += sum(row)
    freq = sorted([sum(X[g][c] for g in range(len(X))) for c in range(len(X[0]))], reverse=True)
    out = []
    for f in freq:
        pooli = [g for g, n in sorted(pool.items()) for _ in range(n)]
        xi = []; temp = None
        for _ in range(f):
            if len(pooli) > 1:
                temp = rng.choice(pooli)
            if len(pooli) == 1:
                temp = pooli[0]
            xi.append(temp)          # when pooli is empty, temp keeps the previous value (as in R)
            pooli = [g for g in pooli if g != temp]
        out.append(set(xi))
        for g in set(xi):            # R: pool[xi] = pool[xi] - 1 decrements a repeated name once
            pool[g] -= 1
        pool = Counter({g: n for g, n in pool.items() if n > 0})
    return out                       # binary rows (duplicates collapsed, as tt[tt>1] = 1); max(xi)==1 always


rng = random.Random(20120831)
tiny = [[1, 1, 1], [1, 0, 0], [0, 1, 0]]   # genes A,B,C x samples with totals 2,2,1: A=3, B=1, C=1
lost = sum(sum(len(s) for s in sample_v1(tiny, rng)) != 5 for _ in range(100000))
print('\nArchived sampler, tiny example (sample totals 2,2,1; A=3,B=1,C=1): lost marks in %d of 100000 draws (theory 1/10)' % lost, flush=True)
X = [[M[i][c] for c in range(ncol) if colsize[c] > 0] for i in range(12)]
tp, rb = genes.index('TP53'), genes.index('RB1')
nchg = 0; xor_hits = 0; N = 2000
for _ in range(N):
    S = sample_v1(X, rng)
    if sum(len(s) for s in S) != sum(G.values()):
        nchg += 1
    xor = sum((tp in s) != (rb in s) for s in S)
    xor_hits += xor >= 297
print('Figure 3 panel: %d of %d archived-sampler draws changed the totals; P(xor >= 297) estimate %.4f (Python RNG)' % (
    nchg, N, xor_hits / N))
