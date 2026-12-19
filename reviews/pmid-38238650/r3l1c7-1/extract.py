"""Extract published binary annotations only. Standard library, offline.

Usage: python -I extract.py table1.html table2.html supp.docx output.csv
Use the publisher's standalone HTML tables and the original DOCX.
This reads neither ages nor individual genetic variants into the output.
"""
import csv, hashlib, io, sys, zipfile
from html.parser import HTMLParser
from pathlib import Path
from xml.etree import ElementTree as ET


def read(filename):
    data=Path(filename).read_bytes()
    print(Path(filename).name, hashlib.sha256(data).hexdigest())
    return data


class Table(HTMLParser):
    def __init__(self, data):
        super().__init__()
        self.rows={}
        self.cell=None
        self.in_body=False
        self.feed(data.decode('utf-8'))
        assert set(self.rows)==set(range(1,30))

    def handle_starttag(self, tag, attrs):
        if tag=='tbody':
            self.in_body=True
        if not self.in_body:
            return
        if tag=='tr':
            self.row=[]
        if tag=='td':
            self.cell=[]

    def handle_data(self, text):
        if self.cell is not None:
            self.cell.append(text)

    def handle_endtag(self, tag):
        if tag=='tbody':
            self.in_body=False
        if not self.in_body:
            return
        if tag=='td':
            self.row.append(''.join(self.cell).strip())
            self.cell=None
        if tag=='tr':
            i=int(self.row[0])
            assert i not in self.rows
            self.rows[i]=self.row


def txt(c):
    return ''.join(n.text or '' for n in c.findall('.//{*}t')).strip()


def fill(c):
    return c.find('{*}tcPr/{*}shd').get('{http://schemas.openxmlformats.org/wordprocessingml/2006/main}fill')


a,b=(Table(read(n)).rows for n in sys.argv[1:3])
supp=read(sys.argv[3])
if hashlib.sha256(supp).hexdigest()!='98ad656b1c974b123df3f3bff49397a08fb4943e9100bafd28b940140316958a':
    raise ValueError('Check supplement version and shading key before proceeding.')
with zipfile.ZipFile(io.BytesIO(supp)) as z:
    tables=ET.fromstring(z.read('word/document.xml')).findall('.//{*}tbl')
tab=lambda i:[r.findall('{*}tc') for r in tables[i-1].findall('{*}tr')]
assert [txt(c) for c in tab(6)[1]][1:4]==['10','4','6']
print('Supplemental Table 6: 10 stool positives, 4 WGS+, 6 WGS-')
good={txt(r[0]) for r in tab(3)[1:] if txt(r[-1])=='Yes'}
assert len(good)==16
records={i:[] for i in a}
normals=0
for row in tab(2)[1:]:
    assert len(row)==16
    if txt(row[0]):
        i=int(txt(row[0]))  # vertically merged ID applies until the next ID
    tag=txt(row[15])
    if txt(row[1])=='N':
        assert tag=='N'
        normals+=1
        continue
    apc={'E2EFDA':1,'F9A5A3':0}[fill(row[14])]
    assert apc==any(txt(row[j]) in good for j in (4,7,10))
    wgs={'EAF1DD':1,'F9A5A3':0,'auto':None}[fill(row[15])]
    assert (tag in {'T1','T2','T3','T4'})==(wgs is not None)
    records[i].append((tag,apc,wgs))
assert normals==6
print('All 145 growth annotations agree with the list of compatible variants in Supplemental Table 3.')
with open(sys.argv[4],'w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['study_id','T1_APC_count','T1_growths','stool','SBS88','ID18','T2_WGS_n','S2_APC_count','S2_growths','S2_WGS_growths'])
    for i in sorted(a):
        x,y=a[i],b[i]
        assert float(x[6])==float(y[1]) and (x[7]=='Y')==bool(y[4]) and (x[8]=='Y')==bool(y[2])==bool(y[3])
        stool={'Yes':1,'No':0,'':''}[y[4]]
        if y[2]:
            s,n=y[2].split('/')
            h,k=y[3].split('/')
            assert n==k
        else:
            s=h=n=''
        v=records[i]
        entries=sorted((t,u,z) for t,u,z in v if z is not None)
        assert len(entries)==int(n or '0')
        assert len({t for t,u,z in entries})==len(entries)
        pairs=' '.join(f'{t}:{u}{z}' for t,u,z in entries)
        w.writerow([i,x[4],x[5],stool,s,h,n,sum(r[1] for r in v),len(v),pairs])
