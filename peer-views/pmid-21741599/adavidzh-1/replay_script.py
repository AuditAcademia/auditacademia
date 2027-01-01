"""Check the supplied journal files and independently verify selected calculations.

Run with Python 3.10+, xlrd, PyMuPDF, numpy and ffmpeg/ffprobe on PATH.
See README.md for expected input names. No network requests or writes.
"""
from pathlib import Path
from math import comb
import csv, gzip, hashlib, json, subprocess, sys, tarfile, re
from fractions import Fraction
import fitz
import xlrd
import numpy as np

here=Path(__file__).resolve().parent
root,arrays=map(Path,sys.argv[1:3])
names=['article.pdf','mmc1.pdf','mmc2.xls','mmc3.xls','mmc4.xls','mmc5.mp4','mmc6.mp4']
if len(sys.argv)>3:names=sys.argv[3:]
assert len(names)==7
paths=[root/x for x in names]
info=json.loads((here/'review.json').read_text('utf8'))
for m,p in zip(info['materials'][:7],paths):
    digest=hashlib.sha256(p.read_bytes()).hexdigest()
    assert digest==m['sha256'],m['id']
    print(m['id'],digest)
def exact(a,n,b,m):
    count=lambda i:comb(n,i)*comb(m,a+b-i)
    weights=[count(i) for i in range(max(0,a+b-m),min(n,a+b)+1)]
    return Fraction(sum(w for w in weights if w<=count(a)),sum(weights))
for t in [(6,8,2,30),(3,4,0,4),(2,5,0,5),(8,9,0,8)]:
    print('Fisher probability ordering',t,exact(*t),float(exact(*t)))
print('Quartile split, three hypothetical tests',3*.0258)
print('NKI minimum switches under aligned group labels',abs(174-115))
sheet=xlrd.open_workbook(paths[2]).sheet_by_index(0)
with (here/'arrays/s2_ids.csv').open() as f:
    assert [(int(r['row']),int(r['entrez']))for r in csv.DictReader(f)]==[(i,int(sheet.cell_value(i-1,0)))for i in range(78,373)]
print('Table S2',sheet.name,'A78:A372 verified')
with fitz.open(paths[0]) as doc:
    image=fitz.Pixmap(doc,doc[2].get_images()[0][0])
    r,g,b=np.frombuffer(image.samples,dtype='u1').reshape(image.height,image.width,3).astype(int).transpose(2,0,1)
    blue=(b-r>45)&(b-g>10)
    heights=[int((blue[:227,i:i+32].sum(1)>=18).sum()) for i in [628,673,719,764,808,854]]
    assert heights==[31,124,149,88,177,91]
    print('Figure 1B HGF blue rows',heights)
for num,video in enumerate(paths[-2:],1):
    streams=json.loads(subprocess.check_output(['ffprobe','-v','error','-show_streams','-of','json',video]))['streams']
    v,=streams
    assert v['codec_type']=='video'
    hashes=subprocess.check_output(['ffmpeg','-loglevel','error','-i',video,'-vf','format=gray,crop=672:464:0:0','-f','framehash','-hash','sha256','-'],text=True)
    digests=[s.split(',')[-1].strip() for s in hashes.splitlines() if s and not s.startswith('#')]
    print('Movie',num,v['width'],v['height'],v['avg_frame_rate'],v['duration'],len(digests),'distinct upper frames',len(set(digests)))
    assert len(digests)==61
with tarfile.open(arrays/'raw.tar') as arc:
    for i in range(720426,720442):
        with gzip.open(arc.extractfile(f'GSM{i}.CEL.gz')) as f:h=f.read(3500)
        assert b'Mouse430A_2' in h
        date=b'07/07/04' if i<=720435 else b'03/18/05'
        assert date in h
print('All 16 platform and date checks passed')
with gzip.open(arrays/'matrix.gz','rt')as f:
    data={r[0]:list(map(float,r[5:])) for r in csv.reader(f,delimiter='\t') if len(r)==17 and r[0].endswith('_at')}
bio=[x for p,x in data.items()if p.startswith('AFFX-')and 'biob'in p.lower()]
assert len(bio)==6 and all(min(x[:6])>max(x[6:]) for x in bio)
print('BioB complete separations',len(bio))
def table(file):
    with (here/'arrays'/file).open(encoding='utf8')as f:return list(csv.DictReader(f))
ps=table('mgi_probes.csv')
for row in table('mgi_candidates.csv'):
    if not row['label']:continue
    probes=[data[p['probe']]for p in ps if p['gene']==row['label']]
    def best(drop):
        return max(2**(np.mean([x[i] for i in range(6) if i not in drop])-np.mean([x[i] for i in range(6,12) if i not in drop])) for x in probes)
    solo=[best([i]) for i in range(12)]
    both=[best([i,j]) for i in range(6)for j in range(6,12)]
    stored=[float(p['fold']) for p in table('mgi_balanced.csv') if p['gene']==row['label']]
    assert np.allclose(both,stored,rtol=0,atol=1e-8)
    keys=['geometric']+[f'{g}{i+1}'for g in ['cMet','ras']for i in range(6)]
    assert np.allclose([best([])]+solo,[float(row[k]) for k in keys],rtol=0,atol=1e-8)
    print(row['label'],'single, paired below two',sum(v<2 for v in solo),sum(v<2 for v in both))
