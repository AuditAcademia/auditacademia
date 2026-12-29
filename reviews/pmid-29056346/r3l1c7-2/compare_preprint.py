"""Compare the two bioRxiv Excel tables to Cell Document S1 from local copies.
Run python compare_preprint.py 132324-1.xlsx 132324-2.xlsx mmc1.pdf
Requires openpyxl and PyMuPDF.
"""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import sys
import fitz
import openpyxl

files = list(map(Path,sys.argv[1:]))
assert len(files)==3
for p,h in zip(files,[
    'ee79a0304de095fddb70cd9097d518eeda02cd16c788416bb1cc6a8e5bc44476',
    'dd3d00f08e13457a1af54ee6cee06c7cc24307bafadcf0b46d54e0891de91dae',
    '4c392ee8fcae1cffbe73cca8fbb2c66bf25584f8d5cb18d0820f49b2a44a9026']):
    assert sha256(p.read_bytes()).hexdigest()==h

s1,s2=(list(openpyxl.load_workbook(p,read_only=True).active.values) for p in files[:2])
pdf=fitz.open(files[2])
w=pdf[1].get_text('words')
for col,lo,hi in [(4,420,450),(5,470,500)]:
    numbers=[int(s) for x,y,_,_,s,*_ in w if lo<x<hi and 95<y<382 and s.isnumeric()]
    assert numbers==[x[col] for x in s1[3:32]]
    print('S1',len(numbers),sum(numbers))
p2={}
for page in list(pdf)[2:5]:
    words=page.get_text('words')
    for v in words:
        if 81<v[0]<100 and v[4] in ('TRUE','FALSE'):
            row=[q[4] for q in sorted(words) if abs(q[1]-v[1])<1.6]
            assert len(row)==34 and row[0] not in p2
            p2[row[0]]=row
assert list(p2)==[x[0] for x in s2[1:]] and len(p2)==221
cells=0
for x in s2[1:]:
    y=p2[x[0]]
    assert [str(v).upper() for v in x[1:3]]==y[1:3]
    for precise,printed in zip(x[3:],y[3:]):
        half_unit=Decimal('0.5')*Decimal(10)**Decimal(printed).as_tuple().exponent
        assert abs(Decimal(str(precise))-Decimal(printed))<=half_unit
        assert (precise<.05)==(float(printed)<.05)
        cells+=1
print('Genes, flags and adjusted values matched',len(p2),len(p2)*2,cells)
passing=[x for x in s2[1:] if x[-1]<.05]
print('Combined and CGCv73',len(passing),sum(x[1] for x in passing))
print('Cutoff neighbors',sorted((x[-1],x[0]) for x in s2[1:])[178:180])
print('Combined only',[(x[0],min(x[3:-1]),x[-1]) for x in passing if min(x[3:-1])>=.05])
