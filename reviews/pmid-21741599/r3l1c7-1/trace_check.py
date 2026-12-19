"""Read two publicly available XML articles. Report reference locations, no remote code.
Run with Python 3.10+, requests, beautifulsoup4 and lxml. Writes a local XML cache."""
from pathlib import Path
from bs4 import BeautifulSoup
import requests,re,hashlib
for pmc in ('PMC5602878','PMC7066063'):
    f=Path(pmc+'.xml')
    if not f.exists():
        for url in [f'https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml',
                    f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML']:
            res=requests.get(url,timeout=60)
            if res.ok and b'<article' in res.content:
                f.write_bytes(res.content)
                break
    doc=BeautifulSoup(f.read_bytes(),'xml')
    print(pmc,hashlib.sha256(f.read_bytes()).hexdigest())
    targets={}
    for ref in doc.find_all('ref'):
        text=ref.get_text(' ',strip=True)
        for name,pattern in [('Scott',r'21741599|2011\.05\.025|pro.?invasion metastasis drivers'),('Reithmeier',r'28915803|12885-017-3616-7')]:
            if re.search(pattern,text,re.I):targets[ref['id']]=name
    print('Bibliography entries',targets)
    assert len(targets)==1
    found=False
    for p in doc.body.find_all('p'):
        keys=[x.get('rid') for x in p.find_all('xref',{'ref-type':'bibr'})]
        wording='reduced tumor- and metastasis-free survival in malignant melanoma' in p.get_text(' ',strip=True).lower()
        nearby=[targets[x] for x in keys if x in targets]
        if wording or nearby:
            print('Section',p.find_parent('sec').title.get_text(strip=True),'wording present',wording,'cited in paragraph',nearby)
            if wording:
                print('All paragraph reference IDs',keys)
                found=True
    assert found
