"""Count BAM records with standard flags. Never emit a read name or a sequence."""
import sys, struct, gzip, hashlib, json, collections, csv
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import requests

def scan(path):
    read4 = struct.Struct('<i').unpack
    flags = struct.Struct('<BBxxHHI').unpack_from
    def number():return read4(g.read(4))[0]
    counts=collections.Counter()
    with gzip.open(path,'rb') as g:
        assert g.read(4)==b'BAM\1'
        g.read(number())
        for _ in range(number()):g.read(number()+4)
        while buf:=g.read(4):
            n=read4(buf)[0];assert 32<=n<1000000
            b=g.read(n);assert len(b)==n
            name,mq,cig,fl,size=flags(b,8)
            counts[(fl,mq,size)]+=1
    d=collections.Counter()
    for (fl,q,s),k in counts.items():
        d['records']+=k
        if fl & 0x900: d['secondary_or_supplementary']+=k;continue
        d['primary']+=k
        if fl&4:d['unmapped']+=k
        if fl&1024:d['duplicate']+=k
        if fl&512:d['qcfail']+=k
        if s==51:d['length51']+=k
        if fl&128:d['second']+=k
        if fl&64:
            d['first']+=k
            if fl&1 and not fl&12:
                d['first_both_mapped']+=k
                if not fl&1024:
                    d['first_both_mapped_no_dup']+=k
                    if fl&2:d['first_proper_no_dup']+=k
                    if q>0:d['first_both_mapped_no_dup_mapqpositive']+=k
    return d

def run(item):
    name,expected=item
    gsm=name.split('_')[0]
    path=Path('bam')/name
    result=path.with_suffix('.json')
    if result.exists():return json.loads(result.read_bytes())
    url='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM506nnn/'+gsm+'/suppl/'+name
    for j in range(3):
        if path.exists() and path.stat().st_size==expected:break
        off=path.stat().st_size if path.exists() else 0
        try:
            with requests.get(url,timeout=60,headers={'Range':'bytes='+str(off)+'-'} if off else {},stream=True) as r:
                r.raise_for_status()
                if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes '+str(off)+'-')
                with path.open('ab' if r.status_code==206 else 'wb') as h:
                    for block in r.iter_content(512*1024):h.write(block)
        except requests.RequestException as ex:print(gsm,str(ex)[:50],flush=True)
    assert path.stat().st_size==expected,name
    sha=hashlib.sha256()
    with path.open('rb')as f:
        for block in iter(lambda:f.read(2**20),b''):sha.update(block)
    d={"library":gsm,"title":name.split(".paired")[0].split('_',1)[1],"bytes":expected,"sha256":sha.hexdigest(),**scan(path)}
    result.write_text(json.dumps(d));print(gsm,d.get('first'),d.get('duplicate'),flush=True)
    return d

if __name__=='__main__':
    jobs=[(r[1],int(r[3]))for r in csv.reader(open(sys.argv[1]),delimiter='\t')if r[0]=='File']
    assert len(jobs)==14
    Path('bam').mkdir(exist_ok=True)
    with ProcessPoolExecutor(3)as pool:rows=list(pool.map(run,jobs[-2:]+jobs[:-2]))
    with open('libraries.csv','w',newline='')as out:
        w=csv.DictWriter(out,fieldnames=list(dict.fromkeys([k for r in rows for k in r]+['unmapped','qcfail','secondary_or_supplementary'])),restval=0)
        w.writeheader();w.writerows(sorted(rows,key=lambda r:r["library"]))
