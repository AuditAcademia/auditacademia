"""Regroup MC3 from prepare.py as a sensitivity analysis. Different cases and calls."""
from pathlib import Path
import sys
p,d=map(Path,sys.argv[1:])
ids="ACC BLCA BRCA CESC COREAD ESCA GBM HNSC KICH KIRC KIRP LAML LGG LIHC LUAD LUSC MESO OV PAAD PCPG PRAD SARC SKCM STAD TGCT THCA THYM UCEC UCS".split()
fs={key:open(d/(key+'.tsv'),'wb') for key in ids+['PANCANCER']}
m={}
for key in ids:
 for name in (['COAD','READ'] if key=='COREAD' else [key]):
  with (p/('TCGA-'+name+'.tsv')).open('rb') as f:
   next(f)
   for l in f:m[l[:12]]=key
with (p/'PANCAN.tsv').open('rb') as f:
 head=next(f)
 for o in fs.values():o.write(head)
 for l in f:
  g=m.get(l[:12])
  if not g: continue
  fs[g].write(l);fs['PANCANCER'].write(l)
for o in fs.values():o.close()
print(len(m),len(ids))
