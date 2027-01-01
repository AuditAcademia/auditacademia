"""Read figures and compare the cited literature, using only local documents.
The public articles and supplements are listed in README.md with hashes in review.json.
The binary matrix records displayed marks. An empty cell need not be an assayed negative.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

from bs4 import BeautifulSoup
import fitz
import numpy as np
from scipy.stats import binom

p = Path(sys.argv[1])


def pdf(name):
    return fitz.open(p / (name+'.pdf'))


def page_text(name):
    with pdf(name) as book:
        return ' '.join(' '.join(pg.get_text().split()) for pg in book)


def plain(x):
    return ' '.join(''.join(x.itertext()).split())


article = ET.parse(p/'article.xml')
source = ET.parse(p/'beeren-p.xml')
body = plain(article.find('.//body'))
upstream = plain(source.find('.//body'))
assert 'as many as 20' in body and 'as many as 20' in upstream
assert '62 nonsynonymous' in upstream and '3,003 pairwise' in upstream
print('1. Reference 24 and its reference 7. Separate events, genes, candidates and model settings.')
science = page_text('sj-journal')
assert '574 733 1307 177 188 365 751 921 1672' in science
assert 'average of 14 and 20' in science
assert '24 tumors evaluated changed over time' in page_text('sj-methods')
s2, s3, s4, s5, s6 = [page_text('sj-s'+str(i)) for i in range(2,7)]
roster = re.findall(r'\b((?:Co|Mx|Hx)\d+)\b (.+?) (Discovery|Validation)\b',s2)
assert len(roster) == 37
all_crc = {name.replace('Hx005','Hx5') for name,desc,which in roster}
first = {name for name,desc,which in roster if which == 'Discovery'}
assert len(first)==11 and all('Liver metastasis' in desc and ' IV ' in desc for name,desc,which in roster if name in first)
print('S2 colorectal labels and discovery sources',len(all_crc),
      Counter('line' if 'Cell line' in desc else 'xenograft' for name,desc,which in roster if name in first))
s3rows = [(m[1],int(m[2]),int(m[3])) for m in re.finditer(r'\b(\w+) (\d+) (\d+) \d+ \(',s3)]
assert len(s3rows) == 22 and {i for i,a,b in s3rows[:11]}==first
s4 = s4.replace('HCC 38 ','HCC38 ').replace('Hs 578T ','Hs578T ')
records = re.findall(r'(CCDS\d+\.\d+)\s+(\S+)\s+(Breast|Colorectal)\s+(\S+)',s4)
names = {a:s for a,s,kind,label in records}
assert len(names)==len(set((a,s) for a,s,kind,label in records))
assert len(records)==1672
crc = [(s,label) for a,s,kind,label in records if kind=='Colorectal']
assert len(crc)==751
cand = [{names[g] for g in set(re.findall(r'CCDS\d+\.\d+',txt))} for txt in (s6,s5)]
print('S4 entries by tissue',Counter(t for a,s,t,c in records))
for (kind,rows,can),coding in zip([('Colorectal',s3rows[:11],cand[0]),('Breast',s3rows[11:],cand[1])],
                                   [[482,35,3,18,17],[600,39,3,48,2]]):
    print(kind,'S3 in table order. S3 entries / CAN count / S4 distinct symbols / CAN symbols in S4')
    diffs = []
    for i,(c,num,expected) in enumerate(rows):
        event = [s for a,s,t,label in records if t==kind and c==label]
        assert len(event)==num
        found = len(set(event) & can)
        print(i+1,num,expected,len(set(event)),found)
        if found != expected:
            diffs.append((i+1,expected,found))
    print('S3 CAN differences (position, table, recount)',diffs)
    for j,what in [(1,'records'),(2,'candidate genes')]:
        y = [r[j] for r in rows]
        print(kind,what,'n, total, mean, min, max',len(y),sum(y),round(sum(y)/len(y),6),min(y),max(y))
    print('Table 1 coding classes only',sum(coding),round(sum(coding)/11,6))
print('Discovery and validation percentages refer to different screens.')
print('62 x 11 =',62*11,'versus',sum(row[1] for row in s3rows[:11]),'including splice and UTR.')
print('S3 colorectal mean CAN / .64 =',round(sum(row[2] for row in s3rows[:11])/11/.64,5))
print('2006 final article p.271 extrapolated mean candidates, colorectal then breast',14,20)
print('2007 Eq 1 relative time at 14 instead of 20 if other quantities fixed',14/20)
case_by_gene = defaultdict(set)
for s,label in crc:
    case_by_gene[s].add(label)
print('S2 roster minus colorectal labels in S4',sorted(all_crc-{c for s,c in crc}))
assert {c for s,c in crc} <= all_crc
d = {s for s,cs in case_by_gene.items() if cs & first}
v = {s for s,cs in case_by_gene.items() if cs-first}
multi = {s for s,cs in case_by_gene.items() if len(cs)>1}
print('Discovery, validation, seen in multiple labels, recurrent only in discovery',
      len(d),len(v),len(multi),len(multi-v))
assert v <= multi <= d and (len(d),len(v),len(multi))==(519,105,119)
print('S6 and S5 genes and overlap',len(cand[0]),len(cand[1]),len(cand[0]&cand[1]))
print('S4 hits of S6 genes, events then unique colorectal label-gene pairs',
      sum(s in cand[0] for s,c in crc),len({(s,c) for s,c in crc if s in cand[0]}))


# Compare accession-linked symbols in S4 with the TOTAL counts in the archived tables.
# Avoid the frequency field, which was changed in a later release.
for tissue,table in [('Breast',s5),('Colorectal',s6)]:
    rows = list(re.finditer(r'(\S+)\s+(CCDS\d+\.\d+) (.+?) (\d+)% ((?:\d+ ){9}\d+)(?!\d)',table))
    counts = Counter(g for a,g,t,c in records if t==tissue)
    diff = [(names[m[2]],int(m[5].split()[0]),counts[names[m[2]]]) for m in rows
            if int(m[5].split()[0])!=counts[names[m[2]]]]
    print('Archive table, n, total and exceptions (symbol, printed, S4)',tissue,len(rows),
          sum(int(m[5].split()[0]) for m in rows),diff)
    assert (len(rows),diff) == ((122,[]) if tissue=='Breast' else (69,[('ERCC6',5,2)]))
print('ERCC6 accession by cancer',Counter((a,t) for a,s,t,c in records if s=='ERCC6'))

print('\n2. Read the grid directly from the fills on journal PDF page 3 of reference 24.')
with pdf('beeren-p') as book:
    shapes = book[2].get_drawings()
grid = np.full((35,78),-1)
count = 0
for shape in shapes:
    rec,color = shape['rect'],shape['fill']
    if color is None or len(shape['items'])!=1 or rec.x0>400:
        continue
    top,bot = [round((y-53.82)/4.162) for y in (rec.y0,rec.y1)]
    col = round((rec.x0-71.615)/3.933)
    assert 0<=top<bot<=35 and 0<=col<78 and (grid[top:bot,col]==-1).all()
    grid[top:bot,col] = int(color[0]<.5)
    count += 1
assert grid.min()==0 and grid.sum()==228
print('Runs, total cells, marks',count,grid.size,grid.sum())
rowsums,colsums = grid.sum(1),grid.sum(0)
print('Row totals in display order',rowsums.tolist())
print('Column totals',colsums.tolist())
print('Per row mean, median, min, max, at 20',round(rowsums.mean(),6),np.median(rowsums),
      rowsums.min(),rowsums.max(),(rowsums==20).sum())
print('Single, <=3, identical column pairs, maximum shared between rows',
      (colsums==1).sum(),(colsums<=3).sum(),
      sum(comb(n,2) for n in Counter(map(tuple,grid.T)).values()),
      np.triu(grid@grid.T,1).max())
# The discovery and validation sets differed in what was examined.
# Binary presence only. No attempt to fill in unknown measurements.
both = cand[0] | cand[1]
pairs = {(s,c) for s,c in crc if s in both}
cases = sorted({c for s,c in pairs})
genes = sorted({s for s,c in pairs})
full = np.array([[(s,c) in pairs for s in genes] for c in cases],int)
print('Union match, S4 by S5 or S6 symbol. Rows, columns, hits',*full.shape,full.sum())
assert full.shape==(36,79) and full.sum()==246

def arrange(x,case_labels,gene_labels):
    i = sorted(range(len(case_labels)),key=lambda k:(x[k,:].sum(),case_labels[k]),reverse=True)
    j = sorted(range(len(gene_labels)),key=lambda k:(x[:,k].sum(),gene_labels[k]))
    return x[np.ix_(i,j)]

matches = []
flexible = []
def repeats(x):
    return sorted(Counter(map(tuple,x.T)).values())
for i,c in enumerate(cases):
    for j,s in enumerate(genes):
        if full[i,:].sum()+full[:,j].sum()-full[i,j] != full.sum()-grid.sum():
            continue
        x = np.delete(np.delete(full,i,0),j,1)
        if sorted(x.sum(1))!=sorted(rowsums) or sorted(x.sum(0))!=sorted(colsums):
            continue
        y = arrange(x,cases[:i]+cases[i+1:],genes[:j]+genes[j+1:])
        miss = int((y!=grid).sum())
        if repeats(x)==repeats(grid):
            flexible.append((c,s))
        print('Equal margins after one row and column omitted',c,s,'mismatched cells',miss)
        if not miss:
            matches.append((c,s))
# Only four pairs meet the margins. The CUBN omission fails the
# invariant on repeated column multiplicities. The other three omit
# exactly the same binary vector after dropping Co79.
assert flexible==[('Co79',s) for s in ('EVL','KIAA0934','P2RY14')]
print('Candidates with same repeated column counts', flexible)
print('Exact matches with specified tie rule',len(matches),'of',full.size)
assert matches == [('Co79','EVL'),('Co79','KIAA0934')]
restored = np.delete(full,cases.index('Co79'),0)
assert all(np.array_equal(restored[:,genes.index(s)],restored[:,genes.index('EVL')]) for c,s in flexible)
print('Candidate columns equal after Co79 is removed',
      [s for s,g in zip(genes,restored.T) if np.array_equal(g,restored[:,genes.index('EVL')])])


# 910 and L.6 are the scores as extracted from this PDF, not corrections.
with pdf('sj-journal') as issue:
    t3 = ' '.join(issue[4].get_text().split()).split('Table 3. ')[1]
literal = re.findall(r'(\S+) (?:[0-9]+\.[0-9]|910|L\.6)\b',t3)
assert len(literal)==191 and 'KIAA0934' in page_text('sjoblom06')
print('Table 3 absent from S5/S6',sorted(set(literal)-both))
print('S5/S6 absent from Table 3',sorted(both-set(literal)))
print('Which change touches a colorectal S4 hit?',sorted(set(genes)-set(literal)))
assert set(genes)-set(literal)=={'KIAA0934'}
assert set(literal)&set(case_by_gene)==set(genes)-{'KIAA0934'}
# A spelling-based explanation for the 78 columns. It does not identify why a row differs.
t3pairs = [(s,c) for s,c in crc if s in literal and c!='Co79']
tr = sorted({c for s,c in t3pairs})
tg = sorted({s for s,c in t3pairs})
t3mat = np.array([[(s,c) in t3pairs for s in tg] for c in tr],int)
print('Mismatch from literal journal names with that one row out',int((arrange(t3mat,tr,tg)!=grid).sum()))
assert np.array_equal(arrange(t3mat,tr,tg),grid)
print('\n3. Reference 24 Figure S1, using the axis baseline and the 1000 tick.')
with pdf('beeren-sg001') as book:
    boxes = [shape['rect'] for shape in book[0].get_drawings() if shape['fill']]
height = np.array([x.height*1000/(332.05-74.70) for x in boxes])
bars = np.rint(height).astype(int)
edges = np.arange(-14,34)*.002
assert len(boxes)==len(edges)-1
assert all(abs(x.x0-71.178-i*6.4563)<.04 for i,x in enumerate(boxes))
print('Maximum distance to integer count',round(abs(height-bars).max(),6))
print('S1 bins',bars.tolist())
print('Totals, S1, 78 choose two, 79 choose two',bars.sum(),comb(78,2),comb(79,2))
assert bars.sum()==comb(79,2)
print('Correlation matrix rank before regularization',np.linalg.matrix_rank(np.corrcoef(grid.T)))

def fit(x):
    # Schaefer and Strimmer (2005), Table 1 and Appendix A.
    # Let z be standardized with sample SD. For i != j the estimated variance
    # of r_ij is n / (n-1)^2 times sample variance of z_i * z_j.
    n,k = x.shape
    z = (x-x.mean(0))/x.std(0,ddof=1)
    cross = z.T@z
    square = (z*z).T@(z*z)
    up = np.triu_indices(k,1)
    intensity = np.clip((n*square[up].sum()/(cross[up]**2).sum()-1)/(n-1),0,1)
    precision = np.linalg.inv((1-intensity)*cross/(n-1)+intensity*np.eye(k))
    diag = precision.diagonal()
    pc = (-precision/np.sqrt(np.outer(diag,diag)))[up]
    binned = np.histogram(pc,edges)[0]
    # Include missing mass outside visible bounds.
    return (int((binned!=bars).sum()),int(abs(binned-bars).sum()),int(len(pc)-binned.sum()),
            round(float(intensity),10),round(float(pc.min()),8),round(float(pc.max()),8))

print('Results in order: wrong bins, sum absolute differences, outside axis, shrinkage, min, max')
print('Published 78 columns',fit(grid))
print('Restore S4 union of 79 without Co79',fit(restored))
assert fit(grid)[:3]==(34,296,0) and fit(restored)[:3]==(34,214,0)
for size in (1,2,3):
    good = []
    total = 0
    for subset in combinations(range(35),size):
        extra = np.zeros(35)
        extra[list(subset)] = 1
        stats = fit(np.column_stack((grid,extra)))
        total += 1
        if stats[:3]==(0,0,0):
            pos = [i+1 for i,v in enumerate(grid.T) if np.array_equal(v,extra)]
            good.append([tuple(35-i for i in subset),stats,pos])
    print('Extra column with',size,'mark(s). Tried',total,'exact matches',len(good),good)
    if size==1:
        assert len(good)==1 and good[0][0]==(34,)


# Try every additional symbol in the same release, holding the reconstructed
# case list and ordering fixed. Values here mean "listed in S4".
order = [tr[i] for i in sorted(range(len(tr)),key=lambda k:(t3mat[k,:].sum(),tr[k]),reverse=True)]
other = sorted(set(case_by_gene)-set(tg))
candidates = []
skipped = 0
for name in other:
    extra = np.array([int(c in case_by_gene[name]) for c in order])
    if extra.min()==extra.max():
        skipped += 1
        continue
    if fit(np.column_stack((grid,extra)))[:3]==(0,0,0):
        candidates.append(tuple(35-i for i in np.where(extra)[0].tolist()))
print('Other S4 symbols tried, constant skipped, matching patterns',
      len(other)-skipped,skipped,Counter(candidates))
# Different estimand. These are marginal exact comparisons of displayed
# marks, with no adjustment for the other genes. Absence of a mark is not
# evidence for a measured negative. Do not infer biological independence.
from scipy.stats import fisher_exact
g = grid.T@grid
tests = []
for i,j in combinations(range(78),2):
    w = g[i,j]
    x,y = g[i,i]-w,g[j,j]-w
    z = 35-w-x-y
    tests.append((float(fisher_exact([[w,x],[y,z]]).pvalue),i+1,j+1,*map(int,[w,x,y,z])))
tests.sort()
print('Two-sided marginal Fisher minimum, columns and table', tests[0])
print('Unadjusted <.05, Bonferroni <.05, BH discoveries at .05',
      sum(t[0]<.05 for t in tests),sum(t[0]<.05/len(tests) for t in tests),
      max([0]+[r for r,t in enumerate(tests,1) if t[0]<=r*.05/len(tests)]))

print('\n4. Cancer Gene Census near 9 April 2009. Printed rows versus distinct IDs.')
def census(which):
    page = BeautifulSoup((p/('census-'+which+'.html')).read_bytes(),'html.parser')
    table = max(page.select('table'),key=lambda t:len(t.select('tr')))
    rows = [[x.get_text(' ',strip=True) for x in tr.find_all(['td','th'])][1::2]
            for tr in table.select('tr')[1:]]
    print(which,len(rows),'nonunique IDs',[(s,g) for s,desc,g,*_ in rows
          if sum(t[2]==g for t in rows)>1])
    return rows

u,v,w = [census(k) for k in ('symbols','somatic','germline')]
for i in (0,2):
    universe,somatic,germline = [{row[i] for row in table} for table in (u,v,w)]
    print('By',('symbol' if i==0 else 'ID'),'all, somatic, germline, shared, % shared of somatic',
          len(universe),len(somatic),len(germline),len(somatic&germline),
          round(100*len(somatic&germline)/len(somatic),5))
print('Tissue fields in all-symbol table, somatic, germline, both',
      sum(bool(r[3]) for r in u),sum(bool(r[4]) for r in u),sum(bool(r[3] and r[4]) for r in u))
for x in (350,len(v),len({r[2] for r in v})):
    print(x,'of 22000, percent',round(100*x/22000,5),'rounded',round(100*x/22000,1))


# The 2004 S1 file is a different edition. The text layer is rotated.
# Classify a row as having a listed somatic tumour when the corresponding
# tissue field contains an entry other than a dash. Read all mutation types.
with pdf('41568_2004_BFnrc1299_MOESM1_ESM') as book:
    allwords = [[(round(x,1),round(y,1),s) for x,y,_,_,s,*_ in a.get_text('words')] for a in book]

def roster04():
    for words in allwords:
        tags = [(x,c) for x,y,c in words if 562<y<565 and c in ('Rec','Rec?','Dom','Dom,')]
        for num,(x,c) in enumerate(tags):
            lo = tags[num+1][0]+1 if num+1<len(tags) else max(30,x-24)
            def label(base):
                return ' '.join(w for r,k,w in words if abs(r-x)<2.1 and abs(k-base)<1.15)
            mut = ' '.join(w for line,k,w in words if lo<line<x+1 and 602<k<643)
            yield label(47.5),label(237.3),c,mut

c04 = list(roster04())
som04 = [(i,w,m) for i,b,w,m in c04 if b not in ('–','')]
print('2004 rows and rows with somatic tumour listed',len(c04),len(som04))
assert len(c04)==291 and len(som04)==257
assert all(m for i,w,m in som04)
print('2004 by action code and includes T',Counter((w,'T' in m) for i,w,m in som04))
print('Mixed code',[(i,w,m) for i,w,m in som04 if w=='Dom,'])
for group in (som04,[r for r in som04 if 'T' not in r[2]]):
    ticks = sum(w=='Dom' for i,w,m in group)
    print('2004 strictly dominant, denominator and %',ticks,len(group),round(100*ticks/len(group),4))

print('\n5. Main paper p. 723. Tick labels, pair coverage, sample size illustration.')
with pdf('article') as book:
    pg = book[4]
    yt = [i[4] for i in pg.get_text('words') if i[0]<95 and 535<i[1]<681 and i[4][0].isdigit()]
    pos = sorted({round(t['rect'].y0,3) for t in pg.get_drawings() if
                  82<t['rect'].x0<89 and t['rect'].width<5 and t['rect'].height==0})
print('Figure 3 labels bottom up',yt)
print('Tick spacing in points',np.round(np.diff(pos),3).tolist())
assert yt[4]=='100,0000' and len(pos)==9 and abs(np.diff(pos)-15).max()<.11
print('Implied at geometric midpoint, from adjacent labels',
      (int(yt[3].replace(',',''))*int(yt[5].replace(',','')))**.5)
print('Two genomes at 20x on a 3 billion base scale',2*20*3*10**9)
print('Round numbers from the project description, not its actual allocation',20000//50)
print('Illustration only. Independent cases, one-sided binomial tail, 22000 tests, family alpha .05.')
for n in (100,400,500):
    for background in (.001,.005,.01,.02,.03):
        count = next(i for i in range(n+1) if binom.sf(i-1,n,background)<=.05/22000)
        print('n, null rate, rejection count, power at total rate .05',
              n,background,count,round(float(binom.sf(count-1,n,.05)),6))
print('Secondary cancer risk in Choi et al. 2018, modified ITT, separate from any genetic mechanism.')
print('Crude proportions, difference, ratio',*(round(x,6) for x in
      (14/194,27/202,14/194-27/202,(14/194)/(27/202))))
