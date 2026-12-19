"""Independent rebuild of Pleasance et al. 2010 (PMID 20016485) counts from S1-S6
and Ensembl 52. Written before reading the report's scripts.

usage: python tables_check.py <dir with pub1.xls..pub6.xls and ens52.gtf.gz>
"""
import sys, os, gzip, bisect, collections, math
import xlrd
from scipy.stats import binomtest, fisher_exact

D = sys.argv[1]
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def sheet(i):
    return xlrd.open_workbook(os.path.join(D, f'pub{i}.xls')).sheet_by_index(0)


def chrom(v):
    if isinstance(v, float):
        return str(int(v))
    return str(v).replace('chr', '')


# ---------------- S1 ----------------
s1 = sheet(1)
hdr = s1.row_values(0)
rows = []
for r in range(1, s1.nrows):
    v = s1.row_values(r)
    rows.append(dict(row=r + 1, chr=chrom(v[0]), pos=int(v[1]), ref=v[2], alt=v[3], zyg=v[4],
                     eff=v[5], val=str(v[6]), vz=str(v[7]), vc=str(v[8])))
print('S1 rows', len(rows))


def orient(ref, alt):
    if ref in 'CT':
        return ref + '>' + alt
    return COMP[ref] + '>' + COMP[alt]


cls = collections.Counter(orient(x['ref'], x['alt']) for x in rows)
print('oriented classes', dict(cls))
ct = [x for x in rows if orient(x['ref'], x['alt']) == 'C>T']
print('C>T (incl G>A)', len(ct))

# adjacency
bychr = collections.defaultdict(list)
for x in rows:
    bychr[x['chr']].append(x)
pairs, runs = [], collections.Counter()
inpair = set()
for c, L in bychr.items():
    L.sort(key=lambda x: x['pos'])
    i = 0
    while i < len(L):
        j = i
        while j + 1 < len(L) and L[j + 1]['pos'] == L[j]['pos'] + 1:
            j += 1
        n = j - i + 1
        runs[n] += 1
        if n == 2:
            pairs.append((L[i], L[j]))
        if n >= 2:
            for k in range(i, j + 1):
                inpair.add(id(L[k]))
        i = j + 1
print('run lengths', dict(runs), 'isolated', runs[1], 'pairs', len(pairs))
cctt = []
for a, b in pairs:
    o = (a['ref'] + b['ref'], a['alt'] + b['alt'])
    if o in (('CC', 'TT'), ('GG', 'AA')):
        cctt.append((a, b))
print('CC>TT/GG>AA pairs', len(cctt))

# exact binomial (two-sided, scipy 'minlike' definition)
for k, n, p0 in [(36, 360, 0.044), (26, 360, 0.044), (26, 363, 0.044), (26, 360, 0.04925), (26, 363, 0.04925)]:
    print(f'binom {k}/{n} p0={p0}: {k/n:.4%} p={binomtest(k, n, p0).pvalue:.6g}')
print('10.0% at one decimal requires k in', [k for k in range(361) if round(1000 * k / 360) == 100])

# ---------------- Ensembl 52 protein-coding gene spans ----------------
span = {}
with gzip.open(os.path.join(D, 'ens52.gtf.gz'), 'rt') as f:
    for line in f:
        if line.startswith('#'):
            continue
        t = line.rstrip('\n').split('\t')
        if len(t) < 9 or t[2] != 'exon' or t[1] != 'protein_coding':
            continue
        gid = t[8].split('gene_id "')[1].split('"')[0]
        key = (t[0], gid, t[6])
        s, e = int(t[3]), int(t[4])
        if key in span:
            a, b = span[key]
            span[key] = (min(a, s), max(b, e))
        else:
            span[key] = (s, e)
contigs = collections.Counter(k[0] for k in span)
main = [str(i) for i in range(1, 23)] + ['X']
print('protein_coding gene spans: all contigs', len(span), '; 1-22,X', sum(contigs[c] for c in main),
      '; +Y', sum(contigs[c] for c in main + ['Y']))
G = collections.defaultdict(list)
for (c, g, st), (s, e) in span.items():
    G[c].append((s, e, st))
idx = {}
for c in G:
    G[c].sort()
    idx[c] = ([s for s, e, st in G[c]], max(e - s for s, e, st in G[c]))


def strands_at(c, p):
    if c not in G:
        return set()
    starts, ml = idx[c]
    hi = bisect.bisect_right(starts, p)
    lo = bisect.bisect_left(starts, p - ml)
    return {st for s, e, st in G[c][lo:hi] if s <= p <= e}


def tclass(x):
    ss = strands_at(x['chr'], x['pos'])
    if not ss:
        return 'out'
    if len(ss) == 2:
        return 'both'
    st = ss.pop()
    pyr_plus = x['ref'] in 'CT'  # mutated pyrimidine lies on + strand
    # + strand gene: + strand is the coding (non-transcribed) strand
    if (st == '+') == pyr_plus:
        return 'UT'
    return 'T'


tc = collections.Counter(tclass(x) for x in ct)
inside = tc['T'] + tc['UT'] + tc['both']
print('C>T strand classes', dict(tc), 'inside', inside, f'({inside/len(ct):.2%})')
allin = sum(1 for x in rows if strands_at(x['chr'], x['pos']))
print('all substitutions inside spans', allin, f'({allin/len(rows):.2%})')
print('10004/23438', f'{10004/len(ct):.2%}', '10004/33345', f'{10004/33345:.2%}', '13164/33345', f'{13164/33345:.2%}')
print('Table1 coding+UTR+intronic', 292 + 205 + 9543, '; +ncRNA+miRNA', 292 + 205 + 113 + 1 + 9543)
eff = collections.Counter(x['eff'] for x in rows)
print('S1 Effect labels', dict(eff))
# CC>TT strand
pc = collections.Counter()
for a, b in cctt:
    pc[tclass(a) + '/' + tclass(b)] += 1
print('CC>TT pair strand classes (first/second base)', dict(pc))

# ---------------- validation ----------------
vs = collections.Counter(x['val'] for x in rows)
print('S1 Validation_status', dict(vs))
cos = [x for x in rows if x['val'].upper() == 'COSMIC']
new = [x for x in rows if x['val'] not in ('N/A', '') and x['val'].upper() != 'COSMIC']
nv = collections.Counter(x['val'] for x in new)
print('previously known (COSMIC) rows', len(cos), '; newly assessed statuses', dict(nv))
conf = [x for x in new if x['val'].lower().startswith('somatic')]
unc = [x for x in new if 'unconf' in x['val'].lower() or 'not' in x['val'].lower() or 'wild' in x['val'].lower()]
print('confirmed', len(conf), 'unconfirmed-like', len(unc))
for label, sub in (('C>T', lambda x: orient(x['ref'], x['alt']) == 'C>T'), ('other', lambda x: orient(x['ref'], x['alt']) != 'C>T')):
    print(' ', label, 'confirmed', sum(1 for x in conf if sub(x)), 'unconfirmed', sum(1 for x in unc if sub(x)))
a = sum(1 for x in unc if orient(x['ref'], x['alt']) == 'C>T'); b = sum(1 for x in conf if orient(x['ref'], x['alt']) == 'C>T')
c = sum(1 for x in unc if orient(x['ref'], x['alt']) != 'C>T'); d = sum(1 for x in conf if orient(x['ref'], x['alt']) != 'C>T')
print('Fisher two-sided (unconf/conf by class)', fisher_exact([[a, b], [c, d]])[1])
adjcos = sum(1 for p in pairs if p[0]['val'].upper() == 'COSMIC' and p[1]['val'].upper() == 'COSMIC')
print('COSMIC adjacent pairs', adjcos)

# S4 join
s4 = sheet(4)
s4r = [s4.row_values(r) for r in range(1, s4.nrows)]
key1 = {(x['chr'], x['pos'], x['ref'], x['alt']): x for x in rows}
miss, conflicts = 0, []
for i, v in enumerate(s4r):
    k = (chrom(v[0]), int(v[1]), v[2], v[3])
    x = key1.get(k)
    if x is None:
        miss += 1
        continue
    if str(v[12]).strip().lower() != x['val'].strip().lower():
        conflicts.append((i + 2, x['row'], k, v[6], v[12], x['val'], v[14]))
print('S4 rows', len(s4r), 'unmatched to S1', miss, 'status conflicts', len(conflicts))
for cf in conflicts:
    print('   ', cf)
e4 = collections.Counter(v[5] for v in s4r)
print('S4 Effect labels', dict(e4))

# ---------------- S2 indels ----------------
s2 = sheet(2)
s2r = [s2.row_values(r) for r in range(1, s2.nrows)]
print('S2 rows', len(s2r), dict(collections.Counter(v[3] for v in s2r)))
v2 = collections.Counter(str(v[7]) for v in s2r)
print('S2 Validation_status', dict(v2))
som = [v for v in s2r if str(v[7]).lower() == 'somatic']
print('S2 somatic by Effect', dict(collections.Counter(v[9] for v in som)))
cod = [(i + 2, v[10], v[7], v[6]) for i, v in enumerate(s2r) if 'oding' in str(v[9]) or str(v[9]).lower() in ('frameshift', 'inframe')]
print('S2 coding-effect rows', cod, dict(collections.Counter(v[9] for v in s2r)))

# ---------------- S3 rearrangements ----------------
s3 = sheet(3)
s3r = [s3.row_values(r) for r in range(1, s3.nrows)]
print('S3 rows', len(s3r), dict(collections.Counter(v[1] for v in s3r)))
bp = collections.Counter([v[14] for v in s3r] + [v[15] for v in s3r])
print('S3 breakpoint labels', dict(bp))

# ---------------- S5/S6 1q timing ----------------
s5 = sheet(5); s6 = sheet(6)
seg = [(chrom(v[0]), int(v[1]), int(v[2]), v[4]) for v in (s5.row_values(r) for r in range(1, s5.nrows))]
loh = [(chrom(v[0]), int(v[1]), int(v[2])) for v in (s6.row_values(r) for r in range(1, s6.nrows))]
frac = [s for s in seg if float(s[3]) != int(float(s[3]))]
print('S5 segments', len(seg), 'fractional', len(frac), 'bases', sum(e - s + 1 for c, s, e, cn in frac),
      'of', sum(e - s + 1 for c, s, e, cn in seg))
lo, hi = 144101324, 247165315
print('1q window check: S5 start', [s for s in seg if s[0] == '1' and s[1] == lo], 'S6', [l for l in loh if l[0] == '1' and l[2] == hi])
for label, keep in (('all', lambda x: True), ('isolated', lambda x: id(x) not in inpair)):
    z = collections.defaultdict(collections.Counter)
    for x in rows:
        if x['chr'] == '1' and lo <= x['pos'] <= hi and keep(x):
            z[x['zyg']][orient(x['ref'], x['alt'])] += 1
    for k in z:
        print(f'  1q {label} {k}: total {sum(z[k].values())} C>T {z[k]["C>T"]} C>A {z[k]["C>A"]}')
    if label == 'isolated':
        hom, het = z['hom'], z['het']
        t = fisher_exact([[hom['C>T'], sum(hom.values()) - hom['C>T']], [het['C>T'], sum(het.values()) - het['C>T']]])
        print('  Fisher C>T share hom vs het', t[1])
