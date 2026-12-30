"""Locate the eight citation passages in archived JATS full text, offline.
python citations.py DIRECTORY
See README for input names. Only short context is printed locally.
"""
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
for pmc in '12892446 12812273 12998298 13132759 13391349 13255140 13457019 13618579'.split():
    name='PMC'+pmc+'.1.xml'
    root=ET.parse(Path(sys.argv[1])/name)
    identifiers={ref.get('id') for ref in root.findall('.//ref')
                 if any(q in ''.join(ref.itertext()) for q in
                        ['87594-4','39849033','Correlation analysis between epicardial adipose tissue'])}
    assert len(identifiers)==1
    contexts=[]
    for p in root.findall('.//body//p'):
        for ref in p.findall('.//xref'):
            if ref.get('rid') in identifiers:
                txt=' '.join(''.join(p.itertext()).split())
                label=''.join(ref.itertext())
                pos=txt.find(label)
                contexts.append((label,txt[max(0,pos-160):pos+195]))
    assert contexts,name
    print(name,contexts)
