"""Check 29 x 3 non-green Figure 2A bins against the full-precision workbook.
Usage: python colors.py PMC5720395.1.pdf 132324-2.xlsx
Requires PyMuPDF 1.25.1 and openpyxl.
"""
from collections import Counter, defaultdict
from pathlib import Path
import hashlib, sys
import fitz, openpyxl
main, book = map(Path,sys.argv[1:])
assert hashlib.sha256(main.read_bytes()).hexdigest() == "4052d59c16f3709404e79dbaf92d262149ceaf147082cc087432734d16a4c75c"
assert hashlib.sha256(book.read_bytes()).hexdigest() == 'dd3d00f08e13457a1af54ee6cee06c7cc24307bafadcf0b46d54e0891de91dae'
article = fitz.open(main)
rows = list(openpyxl.load_workbook(book,read_only=True).active.values)
tissues = ('ACC BLCA BRCA CESC LGG COREAD UCEC ESCA GBM HNSC KICH KIRP KIRC LIHC LUAD LUSC '
           'SKCM MESO LAML OV PAAD PCPG PRAD SARC STAD TGCT THYM THCA UCS').split()
panels = defaultdict(Counter)
for obj in article[4].get_drawings():
    r = obj['rect']
    if len(obj['items'])==4 and abs(r.width-1.59)<.01 and abs(r.height-1.59)<.01:
        panels[(r.y0>270,round((r.x0+r.x1)/2,1))][round(obj['fill'][0],3)]+=1
assert len(panels)==29 and set(tissues)==set(rows[0][3:-2])
totals = Counter()
for tissue,key in zip(tissues,sorted(panels)):
    j = rows[0].index(tissue)
    q = [r[j] for r in rows[1:]]
    for color,lo,hi in [(.993,0,.001),(1.,.001,.01),(.988,.01,.05)]:
        count = sum(lo<=x<hi for x in q)
        assert count==panels[key][color], (tissue,color)
        totals[hi]+=count
    for r in rows[1:]:
        if round(r[j],4)==.001:
            print('Rounded to .001:',tissue,r[0],r[j])
print('All 87 tissue-by-color counts match.', sorted(totals.items()))
