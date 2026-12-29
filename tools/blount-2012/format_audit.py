"""Read-only metadata audit. Run with the author ZIP and optional historical
source text in this directory. No published program is executed.
"""
from collections import Counter
from hashlib import sha256
from html import unescape
from pathlib import Path
from sys import argv
from zipfile import ZipFile
import re

root = Path(__file__).resolve().parent
archive = Path(argv[1]) if len(argv)>1 else Path('source')/'NIHMS402795-supplement-3.zip'
assert sha256(archive.read_bytes()).hexdigest() == '9856a6f62c37ae8507711e421b55bd62f5d28cbf5be2a4cfa393b7baaf7e4778'
with ZipFile(archive) as z:
    def files(kind):
        items = [i for i in z.infolist() if i.filename.startswith('supplement/'+kind+'/')
                 and not i.is_dir() and not i.filename.endswith('.DS_Store')]
        assert len(items) == 29
        print(kind, 'archive metadata only',Counter(i.date_time[:3] for i in items))
        return [i.filename for i in items]
    reports, records = files('html'), files('gd')
    summary = 'supplement/summary.html'
    print('summary archive metadata', z.getinfo(summary).date_time)
    rows = re.findall(r'<tr[^>]*>(.*?)</tr>', z.read(summary).decode('latin1'), re.S|re.I)
    titles = [re.search('<title>(.*?)</title>',z.read(f).decode('latin1')).group(1) for f in reports]
    labels = [Path(f).stem for f in records]
    counts = Counter()
    freq = Counter()
    n_by_id = {}
    for f in records:
        n_by_id[Path(f).stem] = 0
        for ln in z.read(f).splitlines():
            if not ln or ln.startswith(b'#'):
                continue
            key = ln.split()[0].decode('ascii')
            counts[key] += 1
            if b'frequency=' in ln:
                freq[key] += 1
            if key not in ('RA','JC','MC','UN'):
                n_by_id[Path(f).stem] += 1

assert len(rows)==923 and all(rows[n:n+3]==rows[:3] for n in range(0,len(rows),13))
headers = [[(a,unescape(b).replace('\xa0','_')) for a,b in
            re.findall(r'<th style="background-color:([^"]+)">(.*?)</th>',r)] for r in rows[:3]]
assert [len(v) for v in headers]==[29]*3
group, names, times = [[b for a,b in v] for v in headers]
assert len(set(names)) == 29 and set(names)==set(labels)
def expected_color(g,n):
    if g=='clade_3':
        return 'orange' if n in ('ZDB483','ZDB30') else 'red'
    return {'UC':'gray','clade_1':'green','clade_2':'blue'}.get(g,'black')
colors=[expected_color(g,n) for g,n in zip(group,names)]
assert all([a for a,b in v]==colors for v in headers)
print('repeated headers',len(rows)//13,'blocks of three identical headers and ten data rows')
print('orange',[n for c,n in zip(colors,names) if c=='orange'])
print('reported titles only',set(titles)-set(n+'|'+t for n,t in zip(names,times)))
print('expected titles only',set(n+'|'+t for n,t in zip(names,times))-set(titles))
body=[re.findall(r'<td([^>]*)>(.*?)</td>',r) for n,r in enumerate(rows) if n%13>=3]
assert len(body)==710 and all(len(r)==35 and r[0][1]==r[-1][1] for r in body)
styles=Counter(c for r in body for c in r[5:-1])
print('membership cell styles',styles)
for i,n in enumerate(names):
    assert sum('bgcolor="Blue"' in r[5+i][0] for r in body)==n_by_id[n]
print('matching per-name counts',len(names),'marked events',sum(n_by_id.values()))
print('UN records',counts['UN'],'frequency fields by record type',freq)
for tag, seq in [('bare IDs',names), ('report titles',titles), ('composite labels (conditional)',[
        '|'.join(v) for v in zip(group,names,times)])]:
    c=Counter(v[:10] for v in seq)
    print(tag, 'unique ten-character keys',len(c), 'group sizes',sorted(k for k in c.values() if k>1))
print('decimal times',Counter(x for x in times if '.' in x))

if (root/'tree_utils.6bcf466.txt').is_file():
    for key, digest in {
        'tree_utils.6bcf466':'07f7859da74358dd967e3c15cc1e22b0e4ae5fb0631496517336377759bec9fa',
        'genomediff.6ebd237':'da788dc99d250e8edf4af57efd8e279b241ef20bd1ed64c98496c48d1aaad7c0',
        'Output.pm.6ebd237':'0f29d313d9ec958b757dd50d1030a372cc1be52b8ee01fa305c054dc54dc1b8e',
        'GenomeDiff.pm.6ebd237':'b1c8c312a1149dd7a244a0a15c7897b41ca76ce7e4f0270053b96550f4a265e0',
    }.items():
        assert sha256((root/(key+'.txt')).read_bytes()).hexdigest()==digest
    print('four candidate historical sources match checksums')
