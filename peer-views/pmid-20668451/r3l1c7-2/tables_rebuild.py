"""Independent checks of the remaining workbook claims in reviews/pmid-20668451/r3l1c7-1 (S1, S2, S3, S4a, S4c, S5, S6,
S7a, S9, S10b) plus the rate-sensitivity and trace q-values. Written without reading audit.py/verify.py.
Usage: python tables_rebuild.py s.xls
"""
import sys, math, re
from collections import Counter, defaultdict
import xlrd
from scipy import stats, optimize

B = xlrd.open_workbook(sys.argv[1])


def sheet(name):
    return B.sheet_by_name(name)


def num(x):
    return float(x) if isinstance(x, float) else None


# --- S5
s5 = sheet('S5-qscore')
S5 = []
for r in range(2, s5.nrows):
    v = s5.row_values(r)
    if v[2]:
        S5.append(dict(row=r + 1, sym=str(v[1]), grp=v[2], D=v[3], F=v[5], G=v[6], M=v[12], Q=v[16], S=v[18]))
key5 = {(x['sym'], x['grp']): x for x in S5}
pos = [x for x in S5 if x['F'] > 0]


def bh(ps, m=None):
    m = m or len(ps)
    order = sorted(range(len(ps)), key=lambda i: ps[i]); q = [0.0] * len(ps); run = 1.0
    for rank in range(len(ps), 0, -1):
        i = order[rank - 1]; run = min(run, ps[i] * m / rank); q[i] = min(run, 1.0)
    return q


# --- S3 -> S5 counts
s3 = sheet('S3-mutations')
S3 = [s3.row_values(r) for r in range(2, s3.nrows) if s3.cell_value(r, 1)]
print('S3 calls: %d; protein-altering: %d' % (len(S3), sum(v[3] == 'protein-altering' for v in S3)))


def groups_of(sub):
    out = [sub, 'Total']
    m = re.match(r'^(.*) \(.*\)$', sub)
    if m:
        out.append(m.group(1))
    return out


ev = Counter(); tum = defaultdict(set)
for v in S3:
    if v[3] != 'protein-altering':
        continue
    for g in groups_of(v[15]):
        ev[(str(v[1]), g)] += 1; tum[(str(v[1]), g)].add(v[14])
okF = sum(ev.get((x['sym'], x['grp']), 0) == x['F'] for x in S5)
okG = sum(len(tum.get((x['sym'], x['grp']), ())) == x['G'] for x in S5)
missing = [k for k in ev if k not in key5]
print('S5 F matches S3 event tally in %d of %d rows; G matches tumour tally in %d; S3 (gene, group) keys absent from S5: %d'
      % (okF, len(S5), okG, len(missing)))

# --- S1 vs S3 per-sample counts
s1 = sheet('S1-Samples')
S1 = {s1.cell_value(r, 0): (r + 1, s1.cell_value(r, 1), s1.cell_value(r, 4), s1.cell_value(r, 7), s1.cell_value(r, 8))
      for r in range(2, s1.nrows) if s1.cell_value(r, 0) != ''}
cnt = Counter(v[14] for v in S3)
diff = [(S1[k][0], k, S1[k][1], S1[k][2], cnt.get(k, 0)) for k in S1 if isinstance(S1[k][2], float) and S1[k][2] != cnt.get(k, 0)]
print('S1 subtype counts:', dict(Counter(v[1] for v in S1.values())))
cntpa = Counter(v[14] for v in S3 if v[3] == 'protein-altering')
for lab, c in (('all calls', cnt), ('protein-altering calls', cntpa)):
    d = [(S1[k][0], k, S1[k][1], S1[k][2], c.get(k, 0)) for k in S1 if isinstance(S1[k][2], float) and S1[k][2] != c.get(k, 0)]
    print('S1 # somatic mutations vs S3 %s: %d differ; first: %s' % (lab, len(d), d[:4]))
# S5 mut_freq (J) versus G/D
s5v = {r + 1: s5.row_values(r) for r in range(2, s5.nrows)}
fq = [(x['row'], x['sym'], x['grp'], s5v[x['row']][9], round(x['G'] / x['D'], 5)) for x in S5
      if isinstance(s5v[x['row']][9], float) and abs(s5v[x['row']][9] - x['G'] / x['D']) > 0.00051]
print('S5 mut_freq differs from G/D in %d rows: %s' % (len(fq), fq))
# GEO GSE20393 source IDs vs S1
import gzip
src = []
with gzip.open(sys.argv[2], 'rt', encoding='utf8', errors='replace') as f:
    for line in f:
        if line.startswith('!series_matrix_table_begin'):
            break
        if line.startswith('!Sample_characteristics_ch1') and 'sourceID' in line:
            src = [s.strip().strip('"').split(':', 1)[1].strip() for s in line.rstrip('\n').split('\t')[1:]]
uniq = set(src); s1ids = {str(int(k)) if isinstance(k, float) else str(k): v for k, v in S1.items()}
match = [u for u in uniq if u in s1ids]
print('GEO entries %d, unique source IDs %d, matching S1 IDs %d, matched with S1 array flag %d' % (
    len(src), len(uniq), len(match), sum(s1ids[u][3] not in ('', None) for u in match)))
mb = Counter(s1ids[u][1] for u in match)
print('  matches by subtype:', dict(mb))
adeno = [u for u in match if s1ids[u][1] == 'Lung Cancer (Adenocarcinoma)']
print('S1 CGH-array flags by subtype:', dict(Counter(v[1] for v in S1.values() if v[3] not in ('', None))))

# --- S7a pathways
s2 = sheet('S2-genes'); hdr2 = s2.row_values(1)
member = defaultdict(set)
for r in range(2, s2.nrows):
    v = s2.row_values(r)
    for j in range(3, len(hdr2)):
        if v[j] not in ('', None):
            member[hdr2[j].strip().upper().replace(' ', '_')].add(str(v[1]))
s10 = sheet('S10b - bkgd alteration freq')
den10 = {s10.cell_value(r, 0): s10.cell_value(r, 1) for r in range(2, s10.nrows) if s10.cell_value(r, 0)}
s7 = sheet('S7a - mutatiosn and copy# chang')
rows7 = [(r + 1, s7.row_values(r)) for r in range(2, s7.nrows) if s7.cell_value(r, 0)]
testable = evmatch = tummatch = denmatch = over1 = 0; nokey = set()
for rr, v in rows7:
    gs, grp, D, E, freq = v[0].strip().upper().replace(' ', '_'), v[1], v[3], v[4], v[8]
    denmatch += den10.get(grp) == D
    if isinstance(freq, float) and freq > 1:
        over1 += 1
    if gs not in member:
        nokey.add(gs); continue
    testable += 1
    e = sum(ev.get((g, grp), 0) for g in member[gs])
    t = set().union(*[tum.get((g, grp), set()) for g in member[gs]])
    evmatch += e == E; tummatch += len(t) == E
print('S7a rows %d; denominators equal S10b # samples: %d; mut_freq > 1: %d; genesets without S2 column: %s'
      % (len(rows7), denmatch, over1, sorted(nokey)))
print('  testable rows %d; numerator = event count %d; numerator = affected tumours %d' % (testable, evmatch, tummatch))
for rr, v in rows7:
    if v[0].strip().upper() == 'GPCR' and rr in (93, 94):
        print('  row %d GPCR %s: numerator %s / denominator %s = %s' % (rr, v[1], v[4], v[3], v[8]))
g_all = set().union(*[tum.get((g, 'Lung Cancer (Adenocarcinoma)'), set()) for g in member['GPCR']])
g_tot = set().union(*[tum.get((g, 'Total'), set()) for g in member['GPCR']])
print('  GPCR affected tumours: lung adeno %d of %d; all tumours %d of %d' % (
    len(g_all), sum(v[1] == 'Lung Cancer (Adenocarcinoma)' for v in S1.values()), len(g_tot), len(S1)))
ge = [v for v in S3 if v[3] == 'protein-altering' and str(v[1]) in member['GPCR'] and
      (str(int(v[14])) if isinstance(v[14], float) else str(v[14])) in adeno]
print('  GPCR events in the %d GEO-matched lung adenocarcinomas: %d events in %d tumours' % (len(adeno), len(ge), len({v[14] for v in ge})))

# --- S4a predictions
s4 = sheet('S4a - functional effect')
A = [s4.row_values(r) for r in range(2, s4.nrows) if s4.cell_value(r, 1)]
yes = lambda x: x in (1.0, 'Y', 'y', '1')
votes_ok = sum(sum(yes(v[j]) for j in (11, 12, 13, 14, 15)) == v[16] for v in A)
var = defaultdict(list)
for v in A:
    var[(str(v[1]), v[3], v[4])].append(v[16] >= 3)
consistent = all(len(set(x)) == 1 for x in var.values())
npass = sum(x[0] for x in var.values())
print('S4a annotations %d; stated vote total = sum of five calls in %d; distinct variants %d; duplicates agree: %s; pass >=3 votes %d (%.2f%%)'
      % (len(A), votes_ok, len(var), consistent, npass, 100 * npass / len(var)))
flag77 = {x['sym'] for x in S5 if x['S'] == 'Y'}
in77 = [v for k, v in var.items() if k[0] in flag77]; out77 = [v for k, v in var.items() if k[0] not in flag77]
print('  among the 77: %d of %d variants pass; elsewhere %d of %d' % (sum(v[0] for v in in77), len(in77),
                                                                     sum(v[0] for v in out77), len(out77)))
s4c = sheet('S4c -function, copy#')
C = [s4c.row_values(r) for r in range(2, s4c.nrows) if s4c.cell_value(r, 1)]
print('S4c genes %d; column K (majority calls) total %d' % (len(C), sum(v[10] for v in C)))
okmul = 0; bad = []
for v in C:
    g = str(v[1]); npw = max(1, len([p for p in str(v[17]).split(',') if p.strip()]))
    nmaj = sum(x[0] for k, x in var.items() if k[0] == g)
    if nmaj * npw == v[10]:
        okmul += 1
    else:
        bad.append((g, v[10], nmaj, npw))
print('  K = (distinct majority variants) x (number of pathways, min 1) in %d of %d genes; exceptions %s' % (okmul, len(C), bad[:5]))

# --- S9 vs S5
s9 = sheet('S9- lung genes')
S9 = [s9.row_values(r) for r in range(2, s9.nrows) if s9.cell_value(r, 1)]
agree = sum((str(v[1]), v[2]) in key5 and key5[(str(v[1]), v[2])]['F'] == v[3] and abs(key5[(str(v[1]), v[2])]['Q'] - v[4]) < 0.006
            for v in S9)
nontsp = [v for v in S9 if v[7] == 'N']
print('S9 rows %d; count and score agree with S5 in %d; non-TSP rows %d; non-TSP lung adeno with score >= 1: %d' % (
    len(S9), agree, len(nontsp), sum(v[4] >= 1 and v[2] == 'Lung Cancer (Adenocarcinoma)' for v in nontsp)))
qall = bh([x['M'] for x in S5]); qmap = {(x['sym'], x['grp']): q for q, x in zip(qall, S5)}
print('  of those, pass the all-row BH in lung adeno: %d' % sum(v[4] >= 1 and v[2] == 'Lung Cancer (Adenocarcinoma)'
                                                             and qmap[(str(v[1]), v[2])] <= 0.10 for v in nontsp))

# --- trace q-values
qpos = bh([x['M'] for x in pos]); qposmap = {(x['sym'], x['grp']): q for q, x in zip(qpos, pos)}
for g in ('AGTRL1', 'SPOP', 'GRM8', 'BAI3', 'LPHN3'):
    bp = min((q for k, q in qposmap.items() if k[0] == g), default=None)
    ba = min(q for k, q in qmap.items() if k[0] == g)
    print('%s best q: positive-row BH %.5f, all-row BH %.5f' % (g, bp, ba))
sp = [x for x in S5 if x['row'] == 15890][0]
print('S5 row 15890: %s %s F=%d of D=%d (%.2f%%), all-row q %.5f' % (sp['sym'], sp['grp'], sp['F'], sp['D'], 100 * sp['G'] / sp['D'],
                                                                     qmap[(sp['sym'], sp['grp'])]))


# --- rate sensitivity
def lam(k, p):
    f = lambda L: stats.poisson.sf(k - 1, L) - p
    hi = 1.0
    while f(hi) < 0:
        hi *= 2
    return optimize.brentq(f, 1e-15, hi, xtol=1e-15, rtol=1e-14)


ps0 = [x['M'] for x in S5]
for g in ('MUC16', 'GRM8', 'BAI3', 'LPHN3', 'SPOP'):
    idx = [i for i, x in enumerate(S5) if x['sym'] == g and x['F'] > 0]
    L = {i: lam(int(S5[i]['F']), S5[i]['M']) for i in idx}
    out = []
    for c in (1.0, 1.25, 1.5, 2.0):
        ps = ps0[:]
        for i in idx:
            ps[i] = stats.poisson.sf(int(S5[i]['F']) - 1, c * L[i])
        q = bh(ps)
        out.append('x%.2f %.4g' % (c, min(q[i] for i in idx)))
    print('rate sensitivity %s best q: %s' % (g, ', '.join(out)))

# --- S6 follow-up (AGTRL1)
s6b = sheet('S6b - prevelance mutations')
B6 = [s6b.row_values(r) for r in range(2, s6b.nrows) if s6b.cell_value(r, 1)]
ag = [v for v in B6 if str(v[1]) == 'AGTRL1']
print('S6b AGTRL1 mutations %d in %d samples; S6b sample ids overlapping S1: %d' % (
    len(ag), len({v[13] for v in ag}), len({v[13] for v in B6} & set(S1))))
sq = key5[('AGTRL1', 'Lung Cancer (Carcinoma Squamous Cell)')]
print('S5 AGTRL1 squamous: events %d in %d of %d' % (sq['F'], sq['G'], sq['D']))
