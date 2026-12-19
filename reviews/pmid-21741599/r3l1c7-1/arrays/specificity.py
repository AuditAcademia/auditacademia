"""Descriptive sensitivity, without tissue reference profiles. No cell fractions inferred."""
from itertools import permutations
from statistics import mean,median,correlation
import csv,sys,hashlib,math
from pathlib import Path
src,out=map(Path,sys.argv[1:3])
def read(f):
    print(hashlib.sha256(f.read_bytes()).hexdigest(),f.name)
    with f.open(encoding='utf8') as h:return list(csv.DictReader(h))
s=read(out/'array_signals.csv')[4:]
raw=read(out/'chip_audit.csv')[4:]
r=read(out/'mgi_candidates.csv')
ids=[row['label'] for row in r if row['label']]
ps=read(out/'mgi_probes.csv')
import gzip
with (src/'matrix.gz').open('rb') as f:
    print(hashlib.sha256(f.read()).hexdigest(),'matrix.gz')
with gzip.open(src/'matrix.gz','rt') as f:
    X={row[0]:list(map(float,row[5:])) for row in csv.reader(f,delimiter='\t') if len(row)==17 and row[0].endswith('_at')}
assert len(s)==12 and len(ids)==6
for key in ('sample',):assert [x[key]for x in raw]==[x[key]for x in s]
def rank(v):
    return [1+sum(y<x for y in v)+(v.count(x)-1)/2 for x in v]
def rho(a,b):return correlation(rank(a),rank(b))
def scores(genes):
    return [mean(float(row[g]) for g in genes.split())for row in s]
def relation(x,y):
    # Center ranks within each model. No pooling of group-level differences.
    a,b=rank(x[:6])+rank(x[6:]),rank(y[:6])+rank(y[6:])
    return [round(k,5) for k in (rho(x,y),rho(x[:6],y[:6]),rho(x[6:],y[6:]),correlation(a,b))]
all_scores={'myeloid9':scores('Cd68 Csf1r Aif1 Lyz2 Itgam Mrc1 Cd163 Tyrobp C1qa'),
            'myeloid2':scores('Cd68 Csf1r'),'epidermal2':scores('Krt6a Krt16'),
            'pigment4':scores('Dct Tyr Mitf Pmel'),'technical':scores('BioB')}
rows=[]
for panel,z in all_scores.items():
    print(panel,'mean contrast',round(mean(z[:6])-mean(z[6:]),4),'of 36 cross-group pairs',sum(x>y for x in z[:6] for y in z[6:]))
    for gene in ids:
        probes=[X[p['probe']]for p in ps if p['gene']==gene]
        v=[median(u)for u in zip(*probes)]
        contrast=2**(mean(v[:6])-mean(v[6:]))
        rel=relation(z,v)
        if panel=='myeloid9':print(gene,'median-probe fold',round(contrast,4),'Spearman all, iMet, ras, within',rel)
        rows.append([panel,gene,round(contrast,6)]+rel)
with (out/'tissue_scores.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['proxy','gene','fold_median_across_probes','all_rho','iMet_rho','ras_rho','within_ranks_correlation'])
    w.writerows(rows)
# Read Figure 1B in the printed order, using approximate relative bar heights.
# Ratios to the axis scale cancel in Pearson r on log values.
bars=[31,124,149,88,177,91]
a=list(map(math.log2,bars));b=scores('Hgf')[:6]
v=correlation(a,b[::-1])
print('HGF natural, reversed, reversed without smallest pair, order count among 720',
      correlation(a,b),v,correlation(a[1:],b[::-1][1:]),sum(correlation(a,y)>=v-1e-12 for y in permutations(b)))
print('iHRAS raw residuals and processed values for 1416516_at')
col='1416516_at_pm_minus_mm'
print([float(row[col]) for row in raw[6:]], X['1416516_at'][6:])
for i in range(12):
    ix=[j for j in range(12) if j!=i and j//6==i//6]
    diffs=[v[i]-median(v[j] for j in ix) for v in X.values()]
    print(s[i]['sample'],'sets more than 4 log units below or above same-model peer median',sum(x<-4 for x in diffs),sum(x>4 for x in diffs))
