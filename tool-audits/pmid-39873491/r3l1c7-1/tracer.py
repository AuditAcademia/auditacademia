"""Recount the '57 bit-exact' matches using archived exports and published strings."""
import csv, io, struct, zipfile
from pathlib import Path
import sys, json
base=Path(__file__).resolve().parent
with zipfile.ZipFile(sys.argv[1]) as z:
    f,=[s for s in z.namelist() if s.endswith('/Supplementary Figure 4.csv') and not '__MACOSX' in s]
    table=csv.reader(io.StringIO(z.read(f).decode('utf-8-sig')))
    pub={}
    current=None
    for row in table:
        if len(row)<2:continue
        key=row[0].strip()
        if '0xwp1' in row[1] or 'pyruvate standard' in row[1]:
            current={'5-Dehydroquinate':'3/5-Dehydroquinate'}.get(key,key)
            if current in pub or '0xwp1' not in row[1]:current=None
            if current:pub[current]={}
        elif current and (key.startswith('C13-label-') or key=='C12 PARENT'):
            pub[current][key]=row[1:7]
def single(x):return struct.pack('!f',x)
out=[]
with (base/'tracer.tsv').open(encoding='utf8') as stream:
    reader=csv.reader(stream, delimiter='\t')
    next(reader)
    for build,name,label,i,w10,w5 in reader:
        raw=pub[name][label][int(i)-1]
        assert float(raw)>0
        out.append((build,name,label,int(i),raw,json.loads(w10),json.loads(w5)))
assert len(out)==len({x[:4] for x in out})==1118
for build in ['regular','ultimate']:
    for rule,func in [('relative <1e-5',lambda x,y:abs(x-y)<1e-5*y),('same float32',lambda x,y:single(x)==single(y)),('same printed value',lambda x,y:x==y)]:
        items=[r for r in out if r[0]==build]
        tests=[[func(x,float(r[4])) for x in r[5:]] for r in items]
        rows={r[1:3] for r in items}
        print(build,rule,len(items),'positive entries',len(rows),'rows, matches at 10, 5, either, rows with any match',sum(a for a,b in tests),sum(b for a,b in tests),sum(map(any,tests)),len({r[1:3] for r,t in zip(items,tests) if any(t)}))
        if rule.startswith('relative'):
            print('near matches failing float32', [r for r,t in zip(items,tests) if any(t) and all(single(float(r[4]))!=single(x) for x in r[5:])][:2])
