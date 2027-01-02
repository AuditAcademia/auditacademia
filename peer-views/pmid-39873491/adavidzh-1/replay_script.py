"""Reconcile the public figures, source tables and numerical claims. Offline, no study code runs."""
import csv, hashlib, io, json, math, subprocess, sys, tempfile, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
from shutil import copyfile
import numpy as np
import openpyxl
from scipy import stats
here=Path(__file__).resolve().parent
src=Path(sys.argv[1]).resolve()
materials=json.loads((here/'review.json').read_text(encoding='utf8'))['materials']
def verify(key,fn):
    h=hashlib.sha256()
    with (src/fn).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    assert h.hexdigest()==next(t['sha256'] for t in materials if t['id']==key),fn
for key,fn in [('pdf','article.pdf'),('supp-1','supp.pdf'),('archive','study.zip')]:verify(key,fn)
def run(name,arg):
    out=subprocess.check_output([sys.executable,'-I','-X','utf8',here/name,arg],encoding='utf8')
    print(out.strip())
with zipfile.ZipFile(src/'study.zip') as z, tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    copyfile(src/'article.pdf',t/'PMC11834443.1.pdf')
    copyfile(src/'supp.pdf',t/'msystems.01131-24-s0001.pdf')
    def file(name):
        k,=[k for k in z.namelist() if k.endswith('/'+name)]
        return z.read(k)
    f4=t/'Figure 4B-J.xlsx'
    f4.write_bytes(file(f4.name))
    raw=[n for n in z.namelist() if n.lower().endswith('.mzxml')]
    print('Study archive, mzXML files',len(raw),'project files',sum(n.lower().endswith(('.mzrolldb','.mzroll','.emdb')) for n in z.namelist()))
    assert len(raw)==29
    run('she_figure4.py',t)
    run('she_s11.py',t)
    book=openpyxl.load_workbook(f4,read_only=True,data_only=True)
    tab=book['Supplementary Table 1']
    rows=list(tab.values)
    book.close()
    ps=[]
    for k in [16,25,34,53,13,36]:
        v=np.array(rows[k-1][2:20],float).reshape(2,3,3)
        for col in range(3):
            a,b=v[:,col]
            diff=a.mean()-b.mean()
            half=stats.t.ppf(.975,4)*math.sqrt((a.var(ddof=1)+b.var(ddof=1))/3)
            ps.append(float(stats.ttest_ind(a,b).pvalue))
            if k==16:print('Row 16,',col,'WT minus mutant and nominal pooled 95% interval',np.round([diff,diff-half,diff+half],5))
    order=np.argsort(ps)
    holm=np.minimum(1,np.maximum.accumulate(np.array(ps)[order]*np.arange(18,0,-1)))
    print('18 pooled tests below .05, before and after Holm',sum(p<.05 for p in ps),sum(holm<.05))
    print('PEP Holm by condition',np.round(holm[np.argsort(order)][:3],7))
    # The reaction-level optimized changes lie in columns H and R. Closest to zero limits each series.
    R=.008314462618
    def eta(x):return math.tanh(x/(2*R*298.15))
    for f,panel in [('Figure 5A-B.csv',(2.97,.27)),('Figure 5D-E.csv',(2.78,1.03))]:
        records=list(csv.reader(io.StringIO(file(f).decode('utf-8-sig'))))
        assert records[0][7]==records[0][17]=='optimized_dg_prime'
        observed=[]
        for c in [7,17]:
            vals={r[c-6]:float(r[c].split()[0]) for r in records[1:] if len(r)>c and r[c].strip()}
            assert len(vals)==10 and max(vals.values())<0
            observed.append(-max(vals.values()))
            print(f,c,'binding within 1e-6',sorted(k for k,y in vals.items() if abs(y-max(vals.values()))<1e-6))
        for label,xx in [('plot',panel),('source',observed)]:
            a,b=map(eta,xx)
            print(label,'MDF magnitudes, normalized fractions and their ratio',np.round([*xx,a,b,a/b],7))
    for fn in sorted(n for n in z.namelist() if '/code/Bsubtilis_' in n and n.endswith('.tsv')):
        values=list(csv.reader(io.StringIO(z.read(fn).decode('utf8')),delimiter='\t'))
        rec,=[r for r in values if r[:2]==['concentration','ATP']]
        lo,hi=map(float,rec[2:4])
        print(Path(fn).name,'ATP half-range over midpoint',round((hi-lo)/(hi+lo),5))
    print('The figure takes a ratio of rounded differences of rounded percentages:',(77-23)/(53-47))
    print('Normalized ratio times an unknown total-flow ratio. Same printed fractions with different totals:')
    for relative in [.5,1,2]:print(relative,round(.54/.06*relative,3))
for name,rid in [('PMC11980595','B34'),('PMC12663938','r19'),('PMC13040304','ref-22')]:
    verify(name.lower(),name+'.xml')
    root=ET.parse(src/(name+'.xml'))
    ref=root.find('.//ref[@id="'+rid+'"]')
    assert ref is not None and '01131-24' in ''.join(ref.itertext())
    paragraphs=[b for b in root.findall('.//p') if any(x.get('rid')==rid for x in b.findall('.//xref'))]
    assert paragraphs
    print('Citation inspected',name,rid,'paragraphs',len(paragraphs))
