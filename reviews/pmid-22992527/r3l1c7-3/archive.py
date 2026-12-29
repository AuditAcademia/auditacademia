"""Compare published tables only. No sequence data, variant calling or study code."""
from pathlib import Path
from statistics import median
from math import log2
import csv, re, sys, zipfile
from lxml import etree, html
import fitz
import openpyxl
from scipy.stats import binomtest

src = Path(sys.argv[1])
pdf = fitz.open(src / 'NIHMS402795-supplement-2.pdf')
def page(n):
    return ' '.join(pdf[n-1].get_text().split())

def date(t):
    return int(t.replace(',', ''))

# One stored population at each date. Do not treat the three tests as populations.
triples = re.findall(r'([\d,]+) A ([+–]) B ([+–]) C ([+–])', page(8))
hits = {date(t): (x+y+z).count('+') for t,x,y,z in triples}
assert list(hits.values()) == [0,0,0,1,0,3,3,3,3]
print('T3 positives out of three by date', hits)
ids = dict(re.findall(r'((?:ZDB|REL|CZB)\w+)\*? (\([^ ]+\)|N/A|UC|C\d|Cit\+|\?)',page(6)))
ids.pop('REL606')
with zipfile.ZipFile(src/'NIHMS402795-supplement-3.zip') as f:
    rows = html.fromstring(f.read('supplement/summary.html')).xpath('//tr')
names = [c.text_content().strip() for c in rows[1][5:34]]
assert len(set(names)) == 29 and set(names) == set(ids)
def marked(row):
    return {key for key,c in zip(names,row[5:34]) if c.get('bgcolor')}
def pos(row):
    return row[0].text_content().strip().replace(',','')
def label(row):
    return row[1].text_content().strip().replace('→','->')
event = rows[137]
assert '2,933' in label(event) and 'citT' in event[4].text_content()
positive = {k for k in ids if ids[k]=='Cit+'}
assert marked(event)==positive
t4 = re.findall(r'((?:ZDB|CZB|REL)\d+) ([+-]) (Yes|No)',page(9))
assert len(t4)==len({i for i,_,_ in t4})==60
flip = sorted(i for i,sign,_ in t4 if i in ids and (sign=='+')!=(i in positive))
assert flip==['ZDB83','ZDB87']
omit = set(flip+['CZB152','ZDB172'])
for drop in (set(),omit):
    print('Excluded IDs',sorted(drop))
    for k,records in [('T1/T2',[(i,i in positive,i in marked(event))for i in ids]),
                      ('T4',[(i,s=='+',q=='Yes')for i,s,q in t4])]:
        for group in (True,False):
            results=[call for i,p,call in records if i not in drop and p==group]
            assert all(v==group for v in results)
            print(k,'positive label' if group else 'other label','detections',sum(results),'of',len(results))
counts = re.findall(r'((?:ZDB|CZB|REL)\d+) (\d+) (\d+) (\d+) ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) \d× (?:\(\d×\) )?\d+',page(16))
assert {x[0]for x in counts}==positive and len(counts)==9
print('T9 reported junction counts and relative coverage',[(x[0],x[3],x[7]) for x in counts])
i,l,r,v,_,c,d,_ = counts[0]
print(i, 'ratios from rounded inputs',round(2*int(v)/(int(l)+int(r)),4),round(float(c)/float(d),4))
older = ' '.join(' '.join(p.get_text().split()) for p in fitz.open(src/'older.pdf'))
assert '0.5% of the population at generation 31,500, then 15% and 19%' in older and '1.1% at generation 33,000' in older
print('2008 phenotype estimates at 31500, 32000, 32500, 33000: ~0.5%, 15%, 19%, ~1.1%')

# Read printed summaries from the two later papers. Do not equate an archive ID to an aliquot.
with zipfile.ZipFile(src/'elife-09696-fig1-data2.docx') as f:
    doc=etree.fromstring(f.read('word/document.xml'))
table = [[''.join(c.itertext()).strip() for c in tr if c.tag.endswith('}tc')]
         for tr in doc.xpath('//*[local-name()="tr"]')]
assert 'gltA1' in table[0][3] and len(table)==13
samples = openpyxl.load_workbook(src/'NIHMS908078-supplement-Supplementary_Table_1.xlsx',read_only=True,data_only=True)
records=[(int(t*1000),key,n,str(flag).strip()) for n,(key,p,t,_,_,flag,*_) in enumerate(samples['TS1'].values,1)
         if 'm3' in str(p).strip().split(';')]
samples.close()
later = {g:(key,n,flag) for g,key,n,flag in records}
assert len(records)==len(later)==122
with (src/'m3_annotated_timecourse.txt').open(encoding='utf-8-sig',newline='') as f:
    data=[[s.strip()for s in a]for a in csv.reader(f)]
cols={int(t[3:]):k for k,t in enumerate(data[0]) if t.startswith('AC:')}
assert all(data[0][k+1]=='DP:'+str(g) for g,k in cols.items())
assert {g for g in cols if g<1000000}==set(later)==set(range(0,60501,500))
# Compare the existing structural record by the published location and inclusive span.
e = data[528]
parts=e[2].split('_')
assert e[0]==pos(event)==parts[1] and parts[0]=='junction' and abs(int(parts[1])-int(parts[3]))+1==2933
assert e[12]=='FAIL' and e[3]=='sv' and data[1][2]=='Depth'
def ac(g):
    return float(e[cols[g]])
print('Good line 529 (FAIL), positive AC before 32000',[(g,ac(g))for g in sorted(cols)if g<32000 and ac(g)>0])
print('AC at T3 dates',[(g,ac(g))for g in hits])
later_ac=[ac(g) for g in range(32000,60001,500)]
print('Positive AC from 32000 to 60000',sum(v>0 for v in later_ac),'of',len(later_ac),'range',min(later_ac),max(later_ac))
# Arithmetic check of one sufficient exclusion in the public source. We have no rejection log.
depths=[float(e[k+1])for k in cols.values()]
peak=max(float(e[k])/float(e[k+1]) for k in cols.values())
assert min(depths)>=5 and peak<.9
clones=[k for g,k in cols.items() if g>1000000 and float(e[k+1])>20]
def relative(k):
    return float(e[k+1])/float(data[1][k+1])
u=cols[1040000]
fraction=float(e[u])/float(e[u+1])
change=log2(relative(u)/relative(clones[0]))
assert u in clones and .4<fraction<.8 and change>.4
print('One exclusion rule fits. Clone fraction, log2 relative depth change, max fraction',*[round(q,5)for q in (fraction,change,peak)])

# Choose all Table 2 single substitutions with the exact same set of marked isolates
# as Quandt's C3 marker. Selection uses no later frequencies.
tag=rows[176]
assert 'gltA' in tag[3].text_content() and marked(tag)-positive=={'ZDB483','ZDB30'} and positive<=marked(tag)
legend=''.join(doc.itertext()).replace(',','')
assert 'gltA1 (position '+pos(tag)+'; mutation '+label(tag).replace('->','→') in legend
markers=[w for w in rows if marked(w)==marked(tag) and re.fullmatch('[ACGT]->[ACGT]',label(w))]
compared=[]
for w in markers:
    (n,line),=[(n,a)for n,a in enumerate(data,1)if a[0]==pos(w) and a[2]==label(w)]
    assert line[12]=='PASS'
    compared.append((n,line))
assert len(compared)==9 and data[650] in [v for _,v in compared] and data[650][0]==pos(tag)
print('Good source lines for nine linked markers', [n for n,_ in compared])
print('Quandt date, ID, Good ID, TS1 row, match, Quandt gltA1, Good AC/DP, percent, exact 95% read interval, median of eligible marker percentages, n')
for row in table[1:]:
    g,old_id=date(row[0]),row[1]
    new_id,n,flag=later[g]
    assert not flag
    k=cols[g]
    x,y=[int(float(v))for v in data[650][k:k+2]]
    ci=binomtest(x,y).proportion_ci()
    vals=[100*float(w[k])/float(w[k+1]) for _,w in compared if float(w[k+1])>=5]
    print(g,old_id,new_id,n,old_id==new_id,row[3],f'{x}/{y}',f'{100*x/y:.1f}',f'[{100*ci.low:.1f}, {100*ci.high:.1f}]',round(median(vals),1),len(vals))
    if 30000<=g<=33000:
        assert len(vals)==9 and old_id==new_id
for g in range(30000,33000,500):
    k=cols[g]
    vals=[100*float(w[k])/float(w[k+1]) for _,w in compared if float(w[k+1])>=5]
    assert len(vals)==9
    print(g,'linked markers, min/median/max percent',*[round(q,1)for q in (min(vals),median(vals),max(vals))])
p=etree.parse(str(src/'PMC5918244.xml'))
paragraph,=[v for v in p.xpath('//body//p') if '32,500 generations' in ''.join(v.itertext())]
assert paragraph.xpath('.//xref[@rid="pgen.1007348.ref010"]')
assert 'Fine-tuning citrate synthase' in ''.join(p.xpath('//ref[@id="pgen.1007348.ref010"]')[0].itertext())
print('Leon 2018 rarity statement cites Quandt 2015 via ref. 10')
