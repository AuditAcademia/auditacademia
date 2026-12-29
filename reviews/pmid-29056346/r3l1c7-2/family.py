"""Publication-only audit. Run with Python 3.10+ and PyMuPDF 1.25.1.

python family.py PMC5720395.1.pdf mmc1.pdf out
Append --inspect for a local PDF crop of each of the 112 green labels.
This does not fit dNdScv or recover the authors' unavailable p-values.
"""
from collections import Counter, defaultdict
from decimal import Decimal as D
from pathlib import Path
from math import ceil, floor
import csv, hashlib, sys
import fitz

main, supplement, out = map(Path, sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
assert hashlib.sha256(main.read_bytes()).hexdigest() == "4052d59c16f3709404e79dbaf92d262149ceaf147082cc087432734d16a4c75c"
assert hashlib.sha256(supplement.read_bytes()).hexdigest() == "4c392ee8fcae1cffbe73cca8fbb2c66bf25584f8d5cb18d0820f49b2a44a9026"
article, sup = fitz.open(main), fitz.open(supplement)

def write(name, keys, rows):
    with (out / (name + '.tsv')).open('w', encoding='utf-8', newline='') as handle:
        w = csv.writer(handle, delimiter='\t', lineterminator='\n')
        w.writerow(keys.split())
        w.writerows(rows)

# S2, regroup words by y-coordinate. Preserve printed precision and row order.
records, where = {}, {}
for i in [2, 3, 4]:
    lines = defaultdict(list)
    for word in sup[i].get_text('words'):
        lines[round(word[1], 1)].append(word)
    rr = 0
    for y in sorted(lines):
        row = [w[4] for w in sorted(lines[y])]
        if row[0] == 'gene':
            columns = row
            assert len(row) == 34 and row[-2:] == ['PANCANCER', 'Combined']
        elif row[1:2] in (['TRUE'], ['FALSE']):
            rr += 1
            g = row[0]
            assert g not in records and len(row) == len(columns)
            records[g] = dict(zip(columns[1:], row[1:]))
            where[g] = (i + 1, rr)
tests = columns[3:-1]
genes = set(records)
s3 = set(sup[5].get_text().strip().splitlines()[1:])
block = article[19].get_text().split("49 genes heavily-affected by artifacts are: ")[1].split("UBBP4.")[0]
excluded = set(block.replace(',', ' ').split()) - {'and'} | {'UBBP4'}
assert (len(genes), len(tests), len(s3), len(excluded)) == (221, 30, 369, 49)
def q(g, test='Combined'):
    return D(records[g][test])
threshold = D('.05')
calls = {k: {g for g in genes if q(g, k) < threshold} for k in tests + ['Combined']}
combined = calls['Combined']
local = set.union(*(calls[k] for k in tests))
tissue = set.union(*(calls[k] for k in tests[:-1]))
assert (len(combined), len(local), len(calls['PANCANCER']), len(tissue)) == (179, 193, 122, 172)
assert combined - local == {'RREB1'} and len(local - combined) == 15
assert excluded & combined == {'KRT5'}
print('Combined, Census, after literal post-hoc exclusions, joint tissue/pooled union:',
      len(combined), sum(records[g]['CGCv73']=='TRUE' for g in combined),
      len(combined - excluded), len(local))
print('Excluded but still listed as significant:', sorted(combined & excluded))
print('Local-only:', sorted(local - combined), 'Combined-only:', sorted(combined - local))
write('combined179', 'gene Combined CGCv73 listed_on_e6 page row_on_page',
      ((g, q(g), records[g]['CGCv73'], int(g in excluded), *where[g])
       for g in sorted(combined, key=lambda g:(q(g), g))))
write('family_difference', 'gene Combined best_column best_q in_Combined in_local',
      ((g, q(g), min(tests, key=lambda t:q(g, t)), min(q(g,t) for t in tests),
        int(g in combined), int(g in local)) for g in sorted(local ^ combined)))

# Figure 2A is outlined vector art. Keep the filled disk only, not its border.
# The legends are larger. Read the panels in the printed order, left to right.
tissues = ('ACC BLCA BRCA CESC LGG COREAD UCEC ESCA GBM HNSC KICH KIRP KIRC LIHC LUAD LUSC '
           'SKCM MESO LAML OV PAAD PCPG PRAD SARC STAD TGCT THYM THCA UCS').split()
disks = defaultdict(list)
for obj in article[4].get_drawings():
    r = obj['rect']
    if len(obj['items']) == 4 and abs(r.width-1.59)<.01 and abs(r.height-1.59)<.01:
        y = (r.y0 + r.y1)/2
        x = round((r.x0+r.x1)/2, 1)
        color = round(obj['fill'][0], 3)  # red component of four distinct fill colors
        assert color in {.993, 1., .988, .631}
        disks[(int(y > 270), x)].append((y, color))
assert len(disks) == 29 and set(tissues) == set(tests[:-1])
panels, greens = [], []
for t, key in zip(tissues, sorted(disks)):
    obs = Counter(color for y, color in disks[key])
    n = len(disks[key]) - obs[.631]
    assert n == len(calls[t]), t
    panels.append([t, n, len(calls[t]), obs[.631]])
    greens.extend((t, key[1], y) for y,color in sorted(disks[key]) if color == .631)
write('panel_counts', 'tissue fig2a_ordinary s2_local fig2a_green', panels)
print('Ordinary and restricted dots:', sum(r[1] for r in panels), len(greens))

# Manual transcription, panel by panel, from top to bottom in each panel.
rhttext="""DAXX ATM NF1 ASXL1 BAP1 RUNX1 SPEN ERBB2 BRCA1 TBL1XR1 CASP8 RHOA SMAD4 NFE2L2 KMT2D KMT2C BAP1 PTEN ARID2 SETD2 PTPN11 NRAS MAX RB1 CDKN2C ATM MLH1 PIK3R1
MAP2K4 ACVR1B ATM CASP8 NRAS KMT2D SMARCA4 ERBB2 CREBBP PTCH1 PTEN RB1 BRAF PAX5 MSH6 BCOR NOTCH2 ARID1A CYLD FGFR3 SMAD4 RHOA NF2 KMT2C ARID1A SMARCB1 DNMT3A TP53
KRAS FGFR3 ATM ARID1A IL6ST HNF1A PTEN CDKN2A KRAS NRAS SETBP1 ATM BRAF PIK3CA ARID2 CTNNB1 SMAD4 NFE2L2 CDKN2A U2AF1 MAX NF1 KMT2C FBXW7 RB1 FUBP1 MAP2K1 KRAS
PTCH1 ASXL1 CALR RAD21 SRSF2 ARID1A KRAS PBRM1 RET ATRX VHL KMT2C ATM PIK3CA CTNNB1 BRAF IL6ST RNF43 HRAS CDH1 ACVR1B MLH1 CYLD HRAS TP53 KRAS AKT1 RB1"""

names = rhttext.split()
assert len(greens) == len(names) == 112
assert set(names) <= s3 and combined <= s3
assert all(g not in calls[t] for (t,x,y),g in zip(greens,names))
assert (len(set(names)), len(set(names)-combined), len(set(names)-genes)) == (65,21,14)
print('Distinct green labels, beyond Combined, absent from S2:',
      len(set(names)), len(set(names)-combined), len(set(names)-genes))
print('Green labels with CGCv73 FALSE:', sorted({g for g in names if g in genes and records[g]['CGCv73']=='FALSE'}))
write('green_dots', 'panel gene ordinary_q Combined in_179 CGCv73 x_pt y_pt',
      ((t, g, records.get(g,{}).get(t,'NA'), records.get(g,{}).get('Combined','NA'),
        int(g in combined), records.get(g,{}).get('CGCv73','NA'), x, round(y,3))
       for (t,x,y),g in zip(greens,names)))
if '--inspect' in sys.argv:
    for j, ((t,x,y),g) in enumerate(zip(greens,names), start=1):
        article[4].get_pixmap(matrix=fitz.Matrix(12,12),
            clip=fitz.Rect(x-1.2,y-1.85,x+19,y+1.36)).save(out / f'{j:03}_{t}_{g}.png')

# Diagnostic assuming the same 30-column raw p matrix, ordinary BH within each,
# and Combined = minimum joint BH q across the row. No inversion of q-values.
# For a given gene let k be the last global rank with q <= Combined. Its winning
# raw p cannot exceed k * Combined / (30*n). Each local raw p is at least
# local_rank * local_q / n. Count only strictly smaller visible local values.
# Half-unit display allowances at four tissue decimals and eight pooled decimals.
def err(t):
    return D('.00005') if t in tests[:-1] else D('.000000005')
def evidence(g):
    candidates = []
    for t in tests:
        lo = max(0, q(g,t)-err(t))
        rank = 1 + sum(q(h,t)+err(t)<lo for h in genes)
        candidates.append((30*rank*lo/(q(g)+err('Combined')),t,rank))
    ratio, t, rank = min(candidates)
    return ceil(ratio), t, rank
def unique_upper(g,t):
    # Conditional on no omitted local q at or below this display bin.
    hi = q(g,t)+err(t)
    r = 1 + sum(q(h,t)-err(t)<=hi for h in genes if h!=g)
    assert r == 1 + sum(q(h,t)+err(t)<q(g,t)-err(t) for h in genes)
    return 30*r*hi
assert evidence('EPS8') == (429,'BLCA',37)
assert evidence('FAM104A') == (458,'BRCA',24)
assert q('EPS8')+err('Combined') < q('RREB1')-err('Combined')
upper = unique_upper('RREB1','PAAD') / (evidence('EPS8')[0]+1)
assert upper < q('RREB1')-err('Combined')
print('Conditional PAAD completeness upper bound on RREB1 Combined:', upper,
      'printed:', q('RREB1'))
joint_rank_cap = floor(unique_upper('OR11H1','PANCANCER')/(q('OR11H1')-err('Combined')))
assert joint_rank_cap == 459
print('FAM104A minimum final passing rank:', evidence('FAM104A')[0],
      'OR11H1 pooled maximum rank if its local prefix is complete:', joint_rank_cap)
