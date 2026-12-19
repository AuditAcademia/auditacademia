"""Independent translation of the S4 coding substitutions on their named Ensembl 52 transcripts.
usage: python codon_check.py <src dir: pub4.xls, ens52.gtf.gz, hg18.2bit>
"""
import sys, os, gzip, collections
import xlrd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from genome_twobit import TwoBit

D = sys.argv[1]
CODE = {}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, a in enumerate(bases):
    for j, b in enumerate(bases):
        for k, c in enumerate(bases):
            CODE[a + b + c] = aas[16 * i + 4 * j + k]
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}

s4 = xlrd.open_workbook(os.path.join(D, 'pub4.xls')).sheet_by_index(0)
rows = [s4.row_values(r) for r in range(1, s4.nrows)]
want = {v[7] for v in rows if v[8] != ''}
cds = collections.defaultdict(list)
with gzip.open(os.path.join(D, 'ens52.gtf.gz'), 'rt') as f:
    for line in f:
        t = line.split('\t')
        if len(t) < 9 or t[2] != 'CDS':
            continue
        tx = t[8].split('transcript_id "')[1].split('"')[0]
        if tx in want:
            cds[tx].append((t[0], int(t[3]), int(t[4]), t[6], int(t[7])))
tb = TwoBit(os.path.join(D, 'hg18.2bit'))
cache = {}
def base(c, p):
    if c not in cache:
        cache.clear(); cache[c] = tb.seq('chr' + c)
    return 'ACGTN'[cache[c][p - 1]]

res = collections.Counter(); bad = []
for i, v in enumerate(sorted(rows, key=lambda v: str(v[0]))):
    if v[8] == '':
        res['no_aa_pos(' + v[5] + ')'] += 1
        continue
    c = str(int(v[0])) if isinstance(v[0], float) else v[0]
    p, ref, alt, tx = int(v[1]), v[2], v[3], v[7]
    segs = cds[tx]; st = segs[0][3]
    segs = sorted(segs, key=lambda s: s[1], reverse=(st == '-'))
    pos = []
    for _, a, b, _, _ in segs:
        pos += list(range(a, b + 1)) if st == '+' else list(range(b, a - 1, -1))
    k = pos.index(p) - segs[0][4]          # offset from first complete codon
    cod_i = k // 3
    trip = pos[segs[0][4] + 3 * cod_i: segs[0][4] + 3 * cod_i + 3]
    seq = ''.join(base(c, z) for z in trip)
    r, a_ = ref, alt
    if st == '-':
        seq = ''.join(COMP[x] for x in seq); r, a_ = COMP[ref], COMP[alt]
    q = k % 3
    assert seq[q] == r, (v, seq, q)
    mut = seq[:q] + a_ + seq[q + 1:]
    A, B = CODE[seq], CODE[mut]
    eff = 'Silent' if A == B else ('Nonsense' if B == '*' else 'Missense')
    res[eff] += 1
    if cod_i + 1 != int(v[8]) or A != v[9] or (v[10] and B != v[10]):
        bad.append((v[6], tx, cod_i + 1, int(v[8]), A, v[9], B, v[10]))
    if v[5] == 'Splice':
        res['splice_with_' + eff] += 1
print('S4 rows', len(rows), dict(res))
print('position/residue mismatches', len(bad), bad[:10])
