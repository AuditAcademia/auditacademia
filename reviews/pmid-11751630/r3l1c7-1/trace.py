"""Audit the six selected links to Jackson 2001 using saved public records.
Inputs in a directory chosen by the reader. See README.md. No network calls.
"""
from pathlib import Path
import csv,json,sys,re
from bs4 import BeautifulSoup
from xml.etree import ElementTree as ET
s=Path(sys.argv[1])
ids=set(json.loads((s/'l11751630.json').read_bytes())['linksets'][0]['linksetdbs'][0]['links'])
assert '11751630' not in ids
print('Citing identifiers returned by PubMed',len(ids))
rows=[['pmid','pmcid','source','reference_key','location','use','effect_on_claim']]
def clean(x):
    return ' '.join(x.split())
manual=[
 ('23285300','3527621','Lin 2012','Introduction and Fig. 2','Model history, ref. 16 in a group of citations','Their separate observations support an alveolar origin in their setting. They did not follow Jackson lesions.'),
 ('24367082','3890787','Mainardi 2014','Introduction ref. 2 and Fig. 5','Original mouse model','Their separate model distinguishes inflammatory effects in airways from lesions in air sacs.'),
 ('28228261','5405440','Cicchini 2017','Introduction and Discussion','Early role for Kras and discussion of cell identity','Keep their observations separate from the timing and ancestry inferred in 2001.'),
 ('29195074','5720393','Kortlever 2017','Results, comparison with Myc','Model source and sequence of early changes','Their own comparison remains. Timing across mice does not track one lesion.'),
 ('30712876','6691977','Jin 2019','Results, paragraph introducing Fig. 1A','Cites Jackson for combined Kras and p53 model','Jackson documents the Kras component. The additional p53 change needs a separate source. Microbial comparison has its own data.'),
 ('32747478','7397855','Ferone 2020','Review paragraph citing Jackson and Johnson','Lung adenocarcinoma within 14 weeks','Jackson reports overt cancer at week 16 with no week 14 observation. Earlier onset remains possible.')]
for pmid,pmc,author,where,use,impact in manual:
    assert pmid in ids
    if pmc=='3890787':
        b=BeautifulSoup((s/(pmc+'.html')).read_bytes(),'html.parser')
        assert b.select_one('meta[name=citation_pmid]')['content']==pmid
        key='r2'
        assert 'Analysis of lung tumor initiation' in b.select_one('#'+key).get_text()
        assert b.select_one('article p a[href="#r2"]')
    else:
        tree=ET.parse(s/(pmc+'.xml'))
        assert tree.findtext('.//article-id[@pub-id-type="pmid"]')==pmid
        refs=[r.get('id') for r in tree.findall('.//ref')
              if re.search('11751630|10[.]1101/gad[.]943001|analysis of lung tumor initiation',
                           clean(''.join(r.itertext())),re.I)]
        key,=refs
        pars=[clean(''.join(para.itertext())) for para in tree.findall('.//body//p')
              if any(key in a.get('rid','').split() for a in para.findall('.//xref'))]
        assert pars
        if pmid=='32747478':assert any('within 14 wk' in para for para in pars)
        if pmid=='30712876':assert any('p53' in para and 'Kras' in para for para in pars)
    rows.append([pmid,'PMC'+pmc,author,key,where,use,impact])
with open('follow-up.tsv','w',encoding='utf-8',newline='') as f:
    csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
print(len(rows)-1,'direct links checked. Interpretations are manual.')
