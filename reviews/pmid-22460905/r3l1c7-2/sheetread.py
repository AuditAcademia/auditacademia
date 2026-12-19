"""Read cached data only from the published XLSX files using Python's standard library."""
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import re,hashlib,math,sys
from pathlib import Path
def digest(path):
    with open(path,'rb') as f:
        h=hashlib.sha256()
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
        print(Path(path).name,h.hexdigest())
        return h.hexdigest()
def table(path,sheet):
    with ZipFile(path) as z:
        wb=ET.fromstring(z.read('xl/workbook.xml'))
        s=next(v for v in wb.findall('.//{*}sheet') if v.get('name')==sheet)
        rid=next(v for k,v in s.attrib.items() if k.endswith('}id'))
        rel=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target=next(t.get('Target') for t in rel if t.get('Id')==rid)
        ss=[''.join(si.itertext()) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open(target[1:] if target.startswith('/') else 'xl/'+target) as src:
            for _,r in ET.iterparse(src):
                if not r.tag.endswith('}row'):continue
                row={}
                for c in r:
                    addr=re.match('[A-Z]+',c.get('r'))[0]
                    value=c.findtext('{*}v')
                    if value is None:continue
                    row[addr]=ss[int(value)] if c.get('t')=='s' else value
                yield int(r.get('r')),row
                r.clear()
