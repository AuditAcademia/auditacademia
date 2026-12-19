"""Replay eight numerical checks in a temporary folder and compare all published outputs."""
import argparse
from pathlib import Path
import sys
import tempfile
import subprocess
import hashlib
import json

ROOT=Path(__file__).resolve().parent
def run(script,*args,save=None):
    cmd=[sys.executable,'-I','-B','-X','utf8',str(ROOT/script),*map(str,args)]
    print('Running',script,flush=True)
    output=subprocess.run(cmd,check=True,stdout=subprocess.PIPE).stdout
    if save:
        save.write_bytes(output)

def normalized(f):
    return f.read_text(encoding='utf-8-sig').replace('\r\n','\n').strip()

def verify(src,tmp):
    # For portability compare structured values with small numerical tolerances only
    # for software-dependent floating point statistics, and CSV/TXT after newline normalization.
    inputs=json.loads((ROOT/'review.json').read_text(encoding='utf8'))['materials']
    supply={'paper':src/'pan-cancer.pdf','ucsc':src/'cytoBand.txt.gz',
            'input':src/'input.seg','isar':src/'isar.seg','absolute':src/'absolute.tsv'}
    for m in inputs:
        if m['status']!='obtained':
            continue
        f=supply.get(m['id'])
        if f is None:
            candidates=list(src.glob('*'+m['url'].split('/')[-1]))
            if len(candidates)!=1:
                raise ValueError('Need exactly one copy of '+m['url'].split('/')[-1])
            f=candidates[0]
        digest=hashlib.sha256()
        with f.open('rb') as stream:
            for chunk in iter(lambda:stream.read(1024*1024),b''):
                digest.update(chunk)
        if digest.hexdigest()!=m['sha256']:
            raise ValueError('Input version differs: '+f.name)
    for sub in ('math','downstream','gdc_parallel','tables','figures','overlap'):
        (tmp/sub).mkdir()
    run('math/check_equations.py',save=tmp/'math/equation_checks.txt')
    run('math/check_margins.py',supply['paper'],tmp/'math/margin_checks.csv')
    run('figures/audit_figures.py',src,'--output',tmp/'figures/results')
    run('tables/audit_tables.py','--input-dir',src,'--output-dir',tmp/'tables/table_results','--details')
    run('overlap/intervals.py',src,supply['ucsc'],tmp/'overlap/outputs')
    run('downstream/vegan_names.py',src,tmp/'downstream/vegan.csv')
    run('downstream/compare_release.py',src,tmp/'downstream/release.json')
    run('gdc_parallel/check_later_isar.py',supply['input'],supply['isar'],supply['absolute'],
        save=tmp/'gdc_parallel/later_isar_summary.json')
    def same(a,b):
        if isinstance(a,dict) and isinstance(b,dict):
            return a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
        if isinstance(a,list) and isinstance(b,list):
            return len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
        if isinstance(a,float) and isinstance(b,float):
            return abs(a-b)<1e-12
        return a==b
    verified=0
    for f in sorted(ROOT.glob('**/*')):
        if f.suffix not in ('.json','.txt','.csv') or f.parent==ROOT:
            continue
        a=normalized(f)
        b=normalized(tmp/f.relative_to(ROOT))
        if a!=b and not (f.suffix=='.json' and same(json.loads(a),json.loads(b))):
            raise ValueError('Output differs: '+str(f.relative_to(ROOT)))
        verified+=1
    print('Reproduced',verified,'outputs.')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('source',type=Path)
    args=cli.parse_args()
    with tempfile.TemporaryDirectory(prefix='zack-check-') as folder:
        verify(args.source.resolve(),Path(folder))
