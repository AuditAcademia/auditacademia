"""Check local inputs and rerun the numerical review. No network or original study code."""
from pathlib import Path
import hashlib,json,sys,subprocess
from lxml import etree
import fitz, re
root=Path(__file__).resolve().parent
src=Path(sys.argv[1]).resolve()
m=json.loads((root/'review.json').read_text(encoding='utf8'))
for it in m['materials']:
    if it['id'] in ('pubmed','crossref','cites','oa'):continue
    f=src/it['name']
    assert hashlib.sha256(f.read_bytes()).hexdigest()==it['sha256'],f
print('Verified inputs excluding mutable citation services')
for name in ['cells.py','tables.py','replicates.py','archive.py']:
    v=subprocess.check_output([sys.executable,'-I','-X','utf8',str(root/name),str(src)],encoding='utf8')
    print(v.strip())
for k,ref in [('PMC4718724','bib5'),('PMC5918244','pgen.1007348.ref008'),('PMC7299349','bib8')]:
    doc=etree.parse(str(src/(k+'.xml')))
    item,=doc.xpath('//ref[@id=$key]',key=ref)
    assert any(x in ''.join(item.itertext()) for x in ['nature11514','22992527'])
    hits=doc.xpath('//body//p[.//xref[@rid=$key]]',key=ref)
    print('Citing paragraphs using this individual reference ID',k,ref,len(hits))
for k in ['final.pdf','PMC3461117.1.pdf','NIHMS402795-supplement-2.pdf','older.pdf']:
    pdf=fitz.open(src/k)
    print('Numeric text tokens by page. Includes labels, page and reference numbers. No raster OCR.',k,[sum(any(ch.isdigit()for ch in w[4]) for w in p.get_text('words'))for p in pdf])
main=' '.join(' '.join(p.get_text().split())for p in fitz.open(src/'final.pdf'))
assert 'Each trajectory is the average of six replicates' in main
assert re.search('0, 0, 2, 3 and 3 clones',main)
print('Verified final caption and five-count text')
