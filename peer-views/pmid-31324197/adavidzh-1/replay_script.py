"""Check the citation list against local JATS XML with Python 3.10+."""
import csv,sys
from pathlib import Path
from xml.etree import ElementTree as ET

def mentions(file):
    root=ET.parse(file)
    refs={r.get('id') for r in root.iter('ref') if any(t in ET.tostring(r,encoding='unicode').lower()
          for t in ['s13046-019-1310-0','31324197','il-6 and il-8 secreted by tumour cells'])}
    return [(x.get('rid'),''.join(x.itertext()).strip()) for x in root.findall('.//body//xref')
            if set(x.get('rid','').split())&refs]
if __name__=='__main__':
    here=Path(__file__).resolve().parent
    def read(n):
        with (here/n).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
    screen=read('screen.tsv')
    assert len(screen)==len({r['id'] for r in screen})==162
    assert sum(int(r['europe']) for r in screen)==160
    assert sum(int(r['pubmed']) for r in screen)==136
    print('linked passages by article',sum(int(r['body_link']) for r in screen))
    selected=read('trace.tsv')
    assert len({r['pmid'] for r in selected})==len(selected)==8
    for r in selected:
        assert any(s['id']==r['pmid'] and s['pmcid']==r['pmcid'] and s['body_link']=='1' for s in screen)
        if len(sys.argv)>1:
            file=Path(sys.argv[1])/(r['pmcid'][3:]+'.xml')
            assert any(t.text==r['pmid'] for t in ET.parse(file).findall('.//article-id'))
            found=mentions(file)
            assert any(ref==r['tag'] for ref,_ in found)
            print(r['pmid'],r['author'],found)
