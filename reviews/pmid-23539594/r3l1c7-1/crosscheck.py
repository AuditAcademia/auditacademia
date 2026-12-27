"""Independent recount from the raw XML in the public spreadsheets.
Use Python 3.10+ with no third-party libraries. No patient data exported.
python -I crosscheck.py vogelstein13
"""
import re
import sys
from io import BytesIO
from pathlib import Path
from collections import defaultdict, Counter
from zipfile import ZipFile
import xml.etree.ElementTree as ET

root = Path(sys.argv[1])

def worksheet(z, i):
    # Only conventional shared strings and numerical cells in this release.
    sst = [''.join(cell.itertext()) for cell in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    raw = z.read('xl/worksheets/sheet%d.xml' % i)
    pattern = re.compile(rb'<c r="([A-Z]+)[0-9]+"([^>]*)><v>([^<]+)</v>')
    for obj in re.finditer(rb'<row r="(\d+)"[^>]*>(.*?)</row>',raw,re.S):
        yield int(obj[1]), {col.decode():sst[int(v)] if b't="s"' in tags else v.decode()
                            for col,tags,v in pattern.findall(obj[2])}

with ZipFile(root/'1235122TablesS1-4.xlsx') as book:
    x = dict(worksheet(book,3))[8]
    a = dict(worksheet(book,1))[103]
    expected = [float(x[c]) for c in 'DEGFH']
    n,mu,sd = int(x['C']),float(x['D']),float(x['E'])
    public = [r for k,r in worksheet(book,5) if 4<=k<=381]
    excluded = {r['A'] for r in public if r['G']=='22810696'}
    subtotal = sum(2<=sum(int(r[t]) for t in 'CDEF' if r.get(t,'').isdigit())<=8 for r in public)
    print('Independent S1E subtotal in 2 to 8',subtotal)
    assert subtotal==313 and len(excluded)==190
with ZipFile(next(root.glob('*11252_MOESM70_ESM.zip'))) as z:
    book = ZipFile(BytesIO(z.read(next(k for k in z.namelist() if k.endswith('Table 2.xlsx')))))
reader = worksheet(book,1)
h = next(reader)[1]
assert [h[c] for c in ['P','I','Y','AF','AI']]==[
    'Tumor_Sample_Barcode','Variant_Classification','Validation_Status','Sequencer','ChromChange']
nonsilent = 'Missense_Mutation Nonsense_Mutation Nonstop_Mutation Frame_Shift_Del Frame_Shift_Ins In_Frame_Del In_Frame_Ins Splice_Site'.split()
# Independent key drops the redundant portion, build and annotation columns,
# using just participant, position interval, reference and alternate.
valid = defaultdict(list)
all_changes = defaultdict(set)
broad = defaultdict(set)
selected = Counter()
meta = Counter()
db = Counter()
covered = set()
import statistics
keep = Counter()
keepok = Counter()

keepuniq = defaultdict(set)
keepokuniq = defaultdict(set)

flagged = Counter()
metadata = Counter()
unflag=Counter()

lines = 0
for num,r in reader:
    if not r:
        continue
    sid = r['P'][:12]
    key = tuple(r[k] for k in 'EFGKM')
    lines += 1
    all_changes[sid].add(key)
    if r['I']!='Silent':
        broad[sid].add(key)
    if r['I'] in nonsilent:
        selected[sid] += 1
        meta[(r['Y'],r['Z'])]+=1
        # Does excluding known rs identifiers close the gap?
        if not r.get('N','').lower().startswith('rs'):
            keep[sid]+=1

            keepuniq[sid].add(key)

            if r['Y']=='Valid':
                keepok[sid]+=1
                keepokuniq[sid].add(key)
            unflag[(sid in excluded,r['Y'],r['Z'])]+=1
            metadata[r.get('N')]+=1
        else:
            flagged[(sid in excluded,r['Y'],r['Z'])]+=1
        if sid not in excluded:
            db[(bool(r.get('N','').lower().startswith('rs')),r['Y'])]+=1
        if r['Y']=='Valid':
            valid[sid,key].append((r['P'],r.get('AF')))
    covered.add((sid,r['P'][:20],r['D']))
assert len(covered)==len(all_changes)==224
pairs = [k[0] for k,g in valid.items() if len(set(x[1] for x in g))>1]
print('Sheet rows, validation, coding-like rows by database label in remainder',lines,sorted(meta.items()),sorted(db.items()))
print('Distinct, extra rows, cross-machine pairs, counts per affected participant',
      len(valid),sum(len(g)-1 for g in valid.values()),len(pairs),sorted(Counter(pairs).values()))
print('Remainder',sum(t for s,t in selected.items() if s not in excluded))
largest = sorted(map(len,broad.values()))[-n:]
all_top = sorted(map(len,all_changes.values()))[-n:]
cap = sum(largest)
print('Max in main sheet vs requested',cap,n*mu)
print('Listed, retained, most common remaining labels',flagged,unflag,metadata.most_common(6))
for tag,grp in [('S1E',excluded),('remainder',set(selected)-excluded)]:
    for name,c in [('all minus rs IDs',keep),('Valid minus rs IDs',keepok),('all unique minus rs IDs',{s:len(v) for s,v in keepuniq.items()}),('valid unique minus rs IDs',{s:len(v) for s,v in keepokuniq.items()})]:
        values = [c.get(s,0) for s in grp]
        if tag=='remainder':
            if name=='all minus rs IDs':
                reconstructed = [statistics.mean(values), statistics.stdev(values), *statistics.quantiles(values,n=4,method='inclusive')]
                assert all(abs(a-b)<1e-9 for a,b in zip(reconstructed,expected))
            if name=='Valid minus rs IDs':
                assert statistics.mean(values)==float(a['C'])
            if name=='all unique minus rs IDs':
                assert sum(values)==48499 and statistics.median(values)==777
        print(tag,name,len(values),sum(values),sum(x*x for x in values),statistics.mean(values),statistics.stdev(values),statistics.quantiles(values,n=4,method='inclusive'))
print('extras XML',[(max(i for i,r in worksheet(book,k)),sum(1 for i,r in worksheet(book,k) if r),len(list(worksheet(book,k))))for k in [2,3,4]])
extra = sum(int(re.search(rb'<dimension ref="[A-Z]+1:[A-Z]+(\d+)"',book.read('xl/worksheets/sheet%d.xml'%k))[1])-1 for k in [2,3,4])
print('Extra rows',extra)
all_top[-1] += extra
cap2 = sum(x*x for x in all_top)
need = n*mu**2+(n-1)*sd**2
print('Max second moment vs requested (sums)',cap2,need)
assert lines==90059 and len(valid)==54398 and len(pairs)==5914
assert cap+extra==50281 and n*mu-cap-extra==4000 and cap2<need
