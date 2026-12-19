"""Genome-dependent independent checks for Pleasance et al. 2010.
Own .2bit decoder (no Biopython). Written before reading the report's scripts.

usage: python genome_check.py <src dir: pub1.xls, ens52.gtf.gz, hg18.2bit, hg19.2bit, craig2.xls>
"""
import sys, os, gzip, struct, collections
import numpy as np
import xlrd
from scipy.stats import binomtest

D = sys.argv[1]
COMPI = np.array([3, 2, 1, 0, 4], dtype=np.int8)  # A C G T N -> T G C A N
B = 'ACGTN'


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from genome_twobit import TwoBit


def chrom(v):
    return str(int(v)) if isinstance(v, float) else str(v).replace('chr', '')


s1 = xlrd.open_workbook(os.path.join(D, 'pub1.xls')).sheet_by_index(0)
rows = [s1.row_values(r) for r in range(1, s1.nrows)]
muts = collections.defaultdict(list)
for v in rows:
    muts[chrom(v[0])].append((int(v[1]), v[2], v[3]))
posset = {(c, p) for c in muts for p, _, _ in muts[c]}

# gene coverage from Ensembl 52 protein_coding exons -> first..last exon span per gene
span = {}
with gzip.open(os.path.join(D, 'ens52.gtf.gz'), 'rt') as f:
    for line in f:
        t = line.split('\t')
        if len(t) < 9 or t[2] != 'exon' or t[1] != 'protein_coding':
            continue
        gid = t[8].split('gene_id "')[1].split('"')[0]
        k = (t[0], gid, t[6]); s, e = int(t[3]), int(t[4])
        span[k] = (min(span[k][0], s), max(span[k][1], e)) if k in span else (s, e)

hg18 = TwoBit(os.path.join(D, 'hg18.2bit'))
refmatch = 0; tot_ct = 0; pyr5 = 0
exp_inside = 0.0; obs_inside = 0
cpg_bg = None
dbl = collections.Counter()
for c in sorted(muts, key=lambda x: (len(x), x)):
    name = 'chr' + c
    if name not in hg18.idx:
        print('missing', name); continue
    s = hg18.seq(name)
    n = s.size
    # reference match
    for p, r, a in muts[c]:
        refmatch += B[s[p - 1]] == r
    # coverage mask (1-based inclusive spans)
    cov = np.zeros(n + 1, np.int32)
    for (cc, g, st), (a, b) in span.items():
        if cc == c:
            cov[a - 1] += 1; cov[min(b, n)] -= 1
    inside = np.cumsum(cov[:n]) > 0
    # oriented trinucleotide context code for every C/G centre (16 contexts) or -1
    left = np.empty(n, np.int8); left[0] = 4; left[1:] = s[:-1]
    right = np.empty(n, np.int8); right[-1] = 4; right[:-1] = s[1:]
    isC = s == 1; isG = s == 2
    f5 = np.where(isC, left, np.where(isG, COMPI[right], 4))
    f3 = np.where(isC, right, np.where(isG, COMPI[left], 4))
    ok = (isC | isG) & (f5 < 4) & (f3 < 4)
    code = np.where(ok, f5.astype(np.int16) * 4 + f3, -1)
    allc = np.bincount(code[ok], minlength=16)
    inc = np.bincount(code[ok & inside], minlength=16)
    obs = np.zeros(16)
    for p, r, a in muts[c]:
        if (r, a) in (('C', 'T'), ('G', 'A')):
            tot_ct += 1
            k = code[p - 1]
            if k >= 0:
                obs[k] += 1
                pyr5 += f5[p - 1] in (1, 3)
            obs_inside += bool(inside[p - 1])
    with np.errstate(invalid='ignore', divide='ignore'):
        exp_inside += float(np.nansum(obs * np.where(allc > 0, inc / allc, 0)))
    # doublets CC>TT / GG>AA on this chromosome
    ps = {p: (r, a) for p, r, a in muts[c]}
    for p, (r, a) in ps.items():
        if p + 1 in ps and p - 1 not in ps and p + 2 not in ps:
            r2, a2 = ps[p + 1]
            if (r + r2, a + a2) == ('CC', 'TT'):
                dbl['n'] += 1
                dbl['cpg'] += s[p + 1] == 2           # base after 2nd C is G
                dbl['pyr'] += s[p - 2] in (1, 3)      # base before 1st C is C/T
            elif (r + r2, a + a2) == ('GG', 'AA'):
                dbl['n'] += 1
                dbl['cpg'] += s[p - 2] == 1           # base before = C -> CpG on other strand
                dbl['pyr'] += s[p + 1] in (0, 2)      # base after A/G -> pyrimidine on other strand
    if c == '2':
        m = ok
        cpg = int(((f3 == 2) & m).sum()); allC = int(m.sum())
        pyr = int((((f5 == 1) | (f5 == 3)) & m).sum())
        # CC targets: oriented C whose 5' neighbour is C; fraction followed by G
        cc = m & (f5 == 1)
        ccg = int((cc & (f3 == 2)).sum())
        cpg_bg = (cpg, allC, pyr, ccg, int(cc.sum()))
    del s, cov, inside, left, right, f5, f3, code

print('S1 reference bases matching hg18:', refmatch, 'of', len(rows))
print('C>T total', tot_ct, 'with preceding pyrimidine', pyr5, f'{pyr5/tot_ct:.2%}')
print('observed inside spans', obs_inside, 'expected (chrom x oriented trinucleotide)', round(exp_inside, 2),
      'deficit', f'{1-obs_inside/exp_inside:.2%}')
cpg, allC, pyr, ccg, ncc = cpg_bg
print(f'chr2 oriented C sites {allC}: CpG {cpg} ({cpg/allC:.3%}), preceding pyrimidine {pyr} ({pyr/allC:.2%}); '
      f'CC targets {ncc}, CCG {ccg} ({ccg/ncc:.3%})')
print('isolated CC>TT/GG>AA doublets', dict(dbl))
k, nn = dbl['cpg'], dbl['n']
for p0 in (0.044, round(cpg / allC, 5), round(ccg / ncc, 5)):
    print(f'  binom {k}/{nn} at {p0}: p={binomtest(k, nn, p0).pvalue:.5g}; {k}/360: p={binomtest(k, 360, p0).pvalue:.5g}')

# ---------------- Craig 2016 Supplementary Table 1 against hg18 and hg19 ----------------
cs = xlrd.open_workbook(os.path.join(D, 'craig2.xls')).sheet_by_index(0)
snv = [cs.row_values(r) for r in range(7, cs.nrows) if cs.cell_value(r, 0) == 'SNV']
print('Craig SNVs', len(snv))
hg19 = TwoBit(os.path.join(D, 'hg19.2bit'))
by = collections.defaultdict(list)
for v in snv:
    by[chrom(v[1])].append((int(v[2]), v[3], v[4]))
res = {}
for label, tb in (('hg18', hg18), ('hg19', hg19)):
    match = beyond = ct = pyr = 0
    for c, L in by.items():
        s = tb.seq('chr' + c)
        for p, r, a in L:
            if p > s.size:
                beyond += 1; continue
            if B[s[p - 1]] != r:
                continue
            match += 1
            if (r, a) == ('C', 'T'):
                ct += 1; pyr += p >= 2 and s[p - 2] in (1, 3)
            elif (r, a) == ('G', 'A'):
                ct += 1; pyr += p < s.size and s[p] in (0, 2)
        del s
    res[label] = (match, beyond, ct, pyr)
    print(f'Craig on {label}: ref match {match}/{len(snv)}, beyond chromosome end {beyond}, '
          f'C>T {ct}, preceding pyrimidine {pyr} ({pyr/max(ct,1):.2%} of C>T, {pyr/len(snv):.2%} of all SNVs)')
print('Pleasance S1 same rule: of all', f'{pyr5/len(rows):.2%}')
