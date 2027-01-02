"""Check the frozen citation list. Optionally give a folder of JATS XML files.
Python 3.10+. No network requests. Re-read the surrounding prose to judge meaning.
"""
import csv
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

base=Path(__file__).resolve().parent
def read(stem):
    with (base/(stem+'.tsv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

screen=read('screen')
trace=read('trace')
assert len({(r['source'],r['id']) for r in screen}) == len(screen) == 62
assert sum(bool(r['pmcid']) for r in screen) == 42
assert sum(int(r['pubmed_citedin']) for r in screen) == 41
assert sum(r['status'] in ['traced','linked passage'] for r in screen) == 35
chosen={r['id']:r['pmcid'] for r in screen if r['status']=='traced'}
assert len(chosen)==len(trace)==8 and set(chosen)=={r['pmid'] for r in trace}
print('62 records, 42 PMC IDs, 41 linked by PubMed, 35 passages located at article level, 8 traced')
if len(sys.argv)==1:
    print('List only. For source verification give a folder containing the eight JATS files.')
    sys.exit(0)
for r in trace:
    code=chosen[r['pmid']]
    assert code in r['full_text']
    tree=ET.parse(Path(sys.argv[1])/(code[3:]+'.xml'))
    assert any(i.text==r['pmid'] for i in tree.findall(".//article-id[@pub-id-type='pmid']"))
    ids=set()
    for ref in tree.iter('ref'):
        s=ET.tostring(ref,encoding='unicode').lower()
        if '77245199' in s or '21933978' in s or ('loughran' in s and 'keeling' in s and 'seeding' in s):
            ids.add(ref.get('id'))
    hits=[x for x in tree.findall('.//body//xref') if ids.intersection(x.get('rid','').split())
          and ''.join(x.itertext()).strip(' [].()')==r['reference']]
    assert ids and hits, (r['author'],ids,'Verify the reference and body links by hand')
    print(code,r['author'],'ref',r['reference'],'linked in body',len(hits),'time(s)')
