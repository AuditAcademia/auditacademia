"""Recount published records and test the limits of the proposed interpretation.
Usage: python -I audit.py vogelstein13
Only local catalogue and summary files are read. No patient identifiers emitted.
"""
from collections import Counter, defaultdict
from io import BytesIO
from math import ceil, sqrt, fsum
from pathlib import Path
from statistics import median, stdev, mean, quantiles
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import sys

import openpyxl as xl
import xlrd
from scipy.stats import ttest_ind


root = Path(sys.argv[1])
book = xl.load_workbook(root/'1235122TablesS1-4.xlsx', data_only=True)


def data(which, start, end):
    return list(book['Table S'+which].values)[start-1:end]


s1a = data('1A',3,142)
s1e = data('1E',4,381)
g125 = {r[0]:r[5] for r in data('2A',3,127)}
g138 = g125 | {r[0]:r[3] for r in data('2B',3,15)}
assert len(g125)==125 and len(g138)==138
assert len({r[0] for r in s1e})==378
crc190 = {r[0]:r[2:4] for r in s1e if r[6]==22810696}
assert len(crc190)==190 and all(type(r[2])==type(r[3])==int for r in s1e)


def ratio(n,d):
    return (n,d,round(100*n/d,4))


def burden(rows):
    counts = [sum(c for c in r[2:6] if type(c)==int) for r in rows]
    return (len(rows),sum(2<=c<=8 for c in counts),sum(3<=c<=6 for c in counts),
            sum(v==0 for v in counts),sum(v>8 for v in counts))


print('Figure 5. Rows / in 2-8 / in 3-6 / zero / above 8')
print('Full table',burden(s1e))
for name in sorted({r[1] for r in s1e}):
    group = [r for r in s1e if r[1]==name]
    print(name,burden(group))
complete = [r for r in s1e if all(type(v)==int for v in r[2:6])]
partial = [r for r in s1e if r not in complete]
assert len(partial)==190 and set(r[0] for r in partial)==set(crc190)
print('All four counts present',burden(complete))
print('Incomplete',burden(partial))
print('Only two common sequence fields',sum(2<=r[2]+r[3]<=8 for r in s1e))
print('Above last bin',sorted(v for row in s1e if
      (v:=sum(c for c in row[2:6] if type(c)==int))>8))
# Partial identification. Assume only that unavailable fields can add
# a nonnegative count, without limiting that count or imputing a value.
low = burden(complete)[1]
high = low+sum(r[2]+r[3]<=8 for r in partial)
print('In 2-8, missing fields unrestricted, bound only',low,high,'of',len(s1e))
assert burden(s1e)[1]==313 and low==146

print('\nS1A. Case contributions with numerical averages, not necessarily unique people.')
prefix = []
for last in range(3,143):
    group = [r for r in s1a[:last-2] if type(r[2]) in (int,float)]
    n = sum(r[1] for r in group)
    m = fsum(r[1]*r[2] for r in group)
    if n==3284 and round(m)==294881:
        prefix.append(last)
    if last in (135,142):
        print('Through Excel row',last,'numeric rows',len(group),'cases',n,
              'implied events',round(m,6))
assert prefix==[135]
print('Final seven rows, no cancer incidence estimated here')
for n,r in enumerate(s1a[133:],136):
    print(n,r[1],r[2],round(r[1]*r[2],5))
print('S2A under the printed score override')
move = {r[0] for r in data('2A',3,127) if r[3]>.20 and r[4]>.05 and r[5]=='Oncogene'}
print('Published and after score override',Counter(g125.values()),
      Counter('TSG' if g in move else k for g,k in g125.items()))
print('Affected labels',sorted(move))
assert len(move)==7

print('\nColorectal source table. All 90,059 data rows in the first sheet.')
with ZipFile(next(root.glob('*11252_MOESM70_ESM.zip'))) as archive:
    name, = [s for s in archive.namelist() if s.endswith('Table 2.xlsx')]
    study = xl.load_workbook(BytesIO(archive.read(name)),read_only=True,data_only=True)
sheet = study.worksheets[0]
reader = sheet.iter_rows(max_col=35, values_only=True)
header = next(reader)
assert [header[i] for i in (8,15,24,25,31,34)]==[
    'Variant_Classification','Tumor_Sample_Barcode','Validation_Status',
    'Mutation_Status','Sequencer','ChromChange']
coding = {'Missense_Mutation','Nonsense_Mutation','Splice_Site','Frame_Shift_Del',
          'Frame_Shift_Ins','In_Frame_Del','In_Frame_Ins','Nonstop_Mutation'}
records = []
for line,r in enumerate(reader,2):
    if r[15] is None:
        assert not any(r)
        continue
    pid = r[15][:12]
    # Match the case, tissue portion/analyte, assembly, chromosome, coordinates,
    # reference and reported second tumour allele. Require agreement on the
    # ChromChange annotation too. Do not attempt to infer zygosity.
    assert r[10]!=r[12] and r[11] in {r[10],r[12]}
    key = (pid,r[15][:20],r[3],r[4],r[5],r[6],r[10],r[12],r[34])
    records.append((key,r[0],r[8],r[24],r[25],r[15],r[31],r[2],r[13],line,r[11]))
assert len(records)==90059
people = set(r[0][0] for r in records)
print('Participants, portion/analyte prefixes, complete tumour barcodes',
      len(people),len(set(r[0][1] for r in records)),len(set(r[5] for r in records)))
assert len(people)==224 and set(crc190)<=people
events = [r for r in records if r[2] in coding]
ok = [r for r in events if r[3]=='Valid']
som = [r for r in ok if r[4]=='Somatic']
print('Validation by mutation status',Counter((r[3],r[4]) for r in events))
assert (len(events),len(ok),len(som))==(68176,60313,60199)
grouped = defaultdict(list)
for row in ok:
    grouped[row[0]].append(row)
repeat = [g for g in grouped.values() if len(g)>1]
assert all(len(s)==2 and s[0][4]==s[1][4]=='Somatic' for s in repeat)
cross = [s for s in repeat if s[0][6]!=s[1][6]]
assert all(a[5]!=b[5] and a[7]!=b[7] and {a[6],b[6]}=={'SOLID','Illumina HiSeq'}
           for a,b in cross)
print('Repeated groups, cross-platform pairs, within-platform pairs',
      len(repeat),len(cross),len(repeat)-len(cross))
print('Cross-platform counts by anonymous participant, largest first',
      sorted(Counter(a[0][0] for a,b in cross).values(),reverse=True))
print('Within-platform Excel rows',[(a[9],b[9]) for a,b in repeat if a[6]==b[6]])
print('Example cross-platform Excel row numbers',min((a[9],b[9]) for a,b in cross))
print('Discordant gene and consequence labels among repeated changes',
      sum(a[1]!=b[1] for a,b in repeat),sum(a[2]!=b[2] for a,b in repeat))
print('Unique keys among Valid rows and among Valid/Somatic rows',
      len(grouped),len({r[0] for r in som}))
print('Distinct if also retaining each gene and each class',
      len({(r[0],r[1]) for r in ok}),len({(r[0],r[1],r[2]) for r in ok}))
assert (len(repeat),len(cross),len(grouped))==(5915,5914,54398)

print('\nS1C row 8. No presumption that its 34 cases are the S1E complement.')
r = data('1C',8,8)[0]
assert (r[2],r[3],r[9])==(34,1596.5,22810696)
n,mu,sd = r[2:5]
want = n*mu
ss = n*mu**2+(n-1)*sd**2
print('Sum, reported SD, required sum of squares if sample SD',want,sd,ss)
assert abs(ss-336948809)<1e-4
print('If population SD, required sum of squares',round(n*(mu**2+sd**2),3))


def upper(rows,label):
    ungrouped = Counter(r[0][0] for r in rows)
    grouped_counts = Counter(k[0] for k in {r[0] for r in rows})
    for kind,c in [('rows',ungrouped),('one per sample and change',grouped_counts)]:
        top = sorted(c.values(),reverse=True)[:n]
        total = sum(top)
        sq = sum(x*x for x in top)
        print(label,kind,'total, largest 34, largest one, sum squares of largest 34',
              sum(c.values()),total,max(top),sq)
    return total,sq,max(top)


upper(ok,'Valid, selected classes')
upper(som,'Valid and Somatic, selected classes')
upper(events,'All statuses, selected classes')
print('Expanded rule including start-site calls')
expanded = [r for r in records if r[2] in coding or r[2].startswith('Translation')]
upper(expanded,'Expanded')
print('Start-site counts by status',Counter((r[2],r[3]) for r in expanded if r[2] not in coding))
broad = [r for r in records if r[2]!='Silent']
N,Q,L = upper(broad,'All statuses, every class except Silent')
W,V,B = upper(records,'Even Silent and noncoding')
print('Broad maximum minus requested total',N-want)
# Additional sheets are separately curated lists. Give every data row
# an extra independent count, even if unrelated or already present.
spare = [w.max_row-1 for w in study.worksheets[1:]]
a = sum(spare)
print('Other worksheets after one header each',spare,'their sum',a)
assert spare==[162,13,8]
print('Upper total after all extra rows, remaining gap',N+a,want-N-a)
# For a fixed extra count, concentrating every added item in the largest
# entry is the most generous possible upper bound for the new sum of squares.
print('Upper sum of squares even including Silent and all other worksheets',V+2*B*a+a*a)
print('Same if every row in those sheets including headers counted',
      V+2*B*(a+len(spare))+(a+len(spare))**2)
print('Fewest additional records needed under broad rule and sample SD',
      ceil(sqrt(ss-Q+L*L)-L-a))
assert N==50098 and V+2*B*a+a*a==330817474 and V+2*B*a+a*a<ss
# A direct comparison, conditional on using S1E to infer the group split.
for label,group in [('S1E',set(crc190)),('rest',people-set(crc190))]:
    for kind,src in [('row',[r[0] for r in events]),('change',set(r[0] for r in events)), ('expanded row',[r[0] for r in expanded]),('expanded change',set(r[0] for r in expanded))]:
        c = Counter(k[0] for k in src)
        dist = [c[i] for i in group]
        print(label,kind,'n, sum, mean, median, SD',len(group),sum(dist),
              round(mean(dist),6),median(dist),round(stdev(dist),6))

print('\nColorectal summary reconstruction. S1E and complement checked against TCGA Table 1.')
with ZipFile(next(root.glob('*11252_MOESM71_ESM.zip'))) as z:
    filename, = [x for x in z.namelist() if x.endswith('Sup Table 1.xls')]
    clinic = xlrd.open_workbook(file_contents=z.read(filename)).sheet_by_name('summary')
info = {clinic.cell_value(i,0):(clinic.cell_value(i,10),clinic.cell_value(i,14))
        for i in range(1,clinic.nrows) if clinic.cell_value(i,1)==1}
flagged_high = {k for k,v in info.items() if v[1]==1}
hyper = people-set(crc190)  # Candidate group. Not every hypermutated case.
assert set(info)==people and hyper<flagged_high and len(hyper)==34 and len(flagged_high)==35
print('MSI categories in reconstructed and remaining groups',
      sorted(Counter(info[k][0] for k in hyper).items()),sorted(Counter(info[k][0] for k in crc190).items()))
novel = [x for x in events if x[8]=='novel']
print('Other dbSNP labels',Counter(str(x[8])[:2] for x in events if x[8]!='novel'))
assert all(str(x[8]).startswith('rs') for x in events if x[8]!='novel')
selected34 = [x for x in novel if x[0][0] in hyper]
print('Status of retained rows',Counter((x[3],x[4]) for x in selected34))
assert len(selected34)==54281
print('One group with two different statuses. Eight classes and novel only.')


def summary34(rows,mode='row'):
    # An additional definition keeps a change once PER gene or consequence.
    cols = {'row':(9,), 'change':(0,), 'change and gene':(0,1),
            'change, gene, class':(0,1,2),'change and first allele':(0,10),
            'full aliquot and change':(0,5)}
    unique = {tuple(x[k] for k in cols[mode]):x[0][0] for x in rows}
    counts = Counter(unique.values())
    values = [counts[k] for k in hyper]
    q1,m,q3 = quantiles(values,n=4,method='inclusive')
    stats = (mean(values),stdev(values),m,q1,q3)
    print(mode,'n, rows, sum squares, mean, SD, median, Q1, Q3, maximum',
          len(values),sum(values),sum(k*k for k in values),*stats,max(values))
    return stats


def same(a,b):
    return len(a)==len(b) and all(abs(x-y)<1e-9 for x,y in zip(a,b))


targ = data('1C',8,8)[0][3:8]
print('Workbook targets',targ)
assert same(summary34(selected34),targ)
for choice in ['full aliquot and change','change and first allele','change, gene, class','change and gene','change']:
    reduced = summary34(selected34,choice)
assert reduced[2:]==targ[2:]
print('Match count excluding dbSNP-listed records, presence of first allele, validation alternatives')
valid34 = [r for r in selected34 if r[3]=='Valid']
assert summary34(valid34)[0]==s1a[100][2]
summary34(valid34,'change')
somatic34 = [r for r in valid34 if r[4]=='Somatic']
summary34(somatic34,'change')
for title,rows in [('all statuses',selected34),('valid only',valid34)]:
    grouped = defaultdict(list)
    for r in rows:
        grouped[r[0]].append(r)
    two = [x for x in grouped.values() if len(x)>1]
    assert all(len(x)==2 for x in two)
    cross = [(x,y) for x,y in two if x[6]!=y[6]]
    print(title,'repeated',len(two),'platform pairs',len(cross),'counts by affected case',
          sorted(Counter(x[0][0] for x,y in cross).values()),
          'same gene',sum(x[1]==y[1] for x,y in cross),
          'same class',sum(x[2]==y[2] for x,y in cross),
          'different first allele',sum(x[10]!=y[10] for x,y in cross))
    print('Example cross-platform row indices',min((x[9],y[9]) for x,y in cross),
          'within platform',[(x[9],y[9]) for x,y in two if x[6]==y[6]])
    print('Percent reduction',ratio(len(two),len(rows)))
    assert len(grouped)==len(rows)-5782
print('Conditional mean change',targ[0]-reduced[0])
print('Sensitivity to group labels, within the original 224 only')
for label,subset in [('all hypermutated',flagged_high),
                     ('MSI-H',{s for s in people if info[s][0]=='MSI-H'}),
                     ('MSI-H and MSI-L',{s for s in people if info[s][0] in ('MSI-H','MSI-L')}),
                     ('MSS',{s for s in people if info[s][0]=='MSS'})]:
    for mode,col in [('rows',9),('sample changes',0)]:
        c = Counter({x[col]:x[0][0] for x in novel if x[0][0] in subset}.values())
        sample = [c[s] for s in subset]
        print(label,mode,len(subset),sum(sample),mean(sample),median(sample),stdev(sample))
norm = [r for r in novel if r[0][0] in crc190]
print('S1E group novel, plus earlier eleven from S1A, plus other start class if included',
      len(norm),len(norm)+round(s1a[0][1]*s1a[0][2]),len([r for r in expanded if r[0][0] in crc190 and r[8]=='novel']))
print('S1A row 102 implied value vs this filter, Valid and Unknown',
      s1a[99][1]*s1a[99][2],Counter(r[3] for r in norm))
assert len(norm)==13331
print('S1E transcription vs direct joins. Each counted annotation is a record, not evidence of selection.')


def counts(gmap,by_case,observed,emit=True):
    result = {}
    for sid in observed:
        genes = by_case[sid]
        result[sid] = tuple(sum(gmap.get(x)==role for x in genes) for role in ['TSG','Oncogene'])
    diffs = Counter((observed[s][0]-a,observed[s][1]-b) for s,(a,b) in result.items())
    if emit:
        print('TS, oncogene, matching cases, in 2-8, any oncogene, observed minus predicted',
              sum(a for a,b in result.values()),sum(b for a,b in result.values()),
              diffs[(0,0)],sum(2<=a+b<=8 for a,b in result.values()),
              sum(b>0 for a,b in result.values()),sorted(diffs.items()))
    return result


def by_gene(rows):
    bags = defaultdict(list)
    for r in rows:
        bags[r[0][0]].append(r[1])
    return bags


observed = by_gene(norm)
for label,group in [('all selected classes',events),('novel',norm),
                    ('novel validated',[x for x in norm if x[3]=='Valid'])]:
    print(label)
    for g in (g125,g138):
        print('Gene list length',len(g))
        counts(g,by_gene(group),crc190)
trained = counts(g125,observed,crc190,False)
# Exploratory residual matching: search for a single label that exactly
# accounts for each TSG sign, then all pairs accounting for excess oncogenes.
s5book = xl.load_workbook(root/'1235122TableS5.xlsx',data_only=True)
vocab = {row[0].strip() for t in s5book.worksheets[1:] for row in list(t.values)[1:] if row[0]}
print('Only in pathway workbook',sorted(vocab-set(g138)))
print('Only in S2',sorted(set(g138)-vocab))
cases = sorted(crc190)
matrix = {g:Counter() for g in {r[1] for r in norm}}
for sid,gs in observed.items():
    for gene in gs:
        matrix[gene][sid] += 1
miss = Counter({s:crc190[s][0]-trained[s][0] for s in cases if crc190[s][0]>trained[s][0]})
extra_t = Counter({s:trained[s][0]-crc190[s][0] for s in cases if crc190[s][0]<trained[s][0]})
extra_o = Counter({s:trained[s][1]-crc190[s][1] for s in cases if crc190[s][1]<trained[s][1]})
tsadds = sorted(g for g in matrix if g not in g125 and matrix[g]==miss)
tsdrops = sorted(g for g in matrix if g125.get(g)=='TSG' and matrix[g]==extra_t)
ons = sorted(g for g in matrix if g125.get(g)=='Oncogene')
odrops = [(g,h) for g in ons for h in ons if g<h and matrix[g]+matrix[h]==extra_o]
print('Candidate TSG add, drop, oncogene drop pair within stated search',tsadds,tsdrops,odrops)
swap = {'TRAF7','SETBP1','KLF4'}
recon = {g:v for g,v in g125.items() if g not in swap}|{'TCF7L2':'TSG'}
print('Exploratory four edits, fitted here. Not a validated historical gene list.')
assert counts(recon,observed,crc190)==crc190
print('Nonzero row matches for four edits',
      sorted((g,sum(matrix[g].values())) for g in swap|{'TCF7L2'}))
print('Printed score override applied to 125')
scored = {g:('TSG' if g in move else v) for g,v in g125.items()}
counts(scored,observed,crc190)
print('Effect on 2-8 membership in all 378 records if only the 190 joined fields are replaced',
      *[low+sum(2<=a+b<=8 for a,b in counts(g,observed,crc190,False).values())
        for g in [recon,g125,g138,scored]])

for label,genes in [('fitted',recon),('S2A',g125),('both lists',g138)]:
    bags = [Counter(g for g in observed[s] if g in genes) for s in cases]
    print(label,'records, gene-person pairs, cases with multiple records in a gene, in range by gene',
          sum(sum(v.values()) for v in bags),sum(len(v) for v in bags),
          sum(len(v)<sum(v.values()) for v in bags),sum(2<=len(v)<=8 for v in bags))

print('\nCrosswalk of pancreatic evidence. The former sample is the S1E pancreatic group.')
old = xl.load_workbook(root/'NIHMS105559-supplement-b.xlsx',data_only=True,read_only=True)
jones = [r for r in list(old.worksheets[0].values)[2:] if r[0] and r[2] and r[6]]
normj = [r for r in jones if r[6] in ('Missense','Nonsense','INDEL','Splice Site')]
pj = {r[0].upper():r[2:4] for r in s1e if r[6]==18772397}
assert len(pj)==24 and set(pj)=={r[2].upper() for r in jones}
print('Jones input, four classes, S1A projection',len(jones),len(normj),
      [(r[1],r[1]*r[2]) for r in s1a if r[5]==18772397])
assert len(normj)==1154
alias = {'HRPT2':'CDC73','PB1':'PBRM1'}
for oldname,current in alias.items():
    entry = ET.parse(root/(current+'.xml'))
    assert entry.find(".//str[@name='symbol']").text==current
    assert oldname in [r.text for r in entry.iter('str')]


def jmap(rename):
    m = defaultdict(list)
    for r in normj:
        m[r[2].upper()].append(rename.get(r[0],r[0]))
    return m


for rename in [{},alias]:
    print('Jones exact printed symbols, renamings',rename)
    hit = counts(g125,jmap(rename),pj)
    if not rename:
        assert hit==pj
        print('Result under the colorectal four-edit fit on the earlier dataset')
        counts(recon,jmap(rename),pj)

wk = xlrd.open_workbook(root/'pancreas.xls')
sheet4,sheet5,sheet6 = [wk.sheet_by_name(k) for k in ('SUPP TABLE 4','SUPP TAB 5','SUPP TAB 6')]
agg = {sheet4.cell_value(i,0):tuple(int(x or 0) for x in sheet4.row_values(i)[4:8])
       for i in range(3,sheet4.nrows) if sheet4.cell_value(i,0)}
assert sheet4.cell_value(2,4)=='Non-silent mutations'
bi = [sheet5.row_values(i) for i in range(2,sheet5.nrows)]
bn = [r for r in bi if 'Silent' not in r[8].split(';')]
assert len(set(r[15] for r in bi))==99 and len(bi)==2627 and len(bn)==2016
print('Biankin input / excluding silent labels / S1A estimate',len(bi),len(bn),
      [(r[1],r[1]*r[2]) for r in s1a if r[5]==23103869])
print('S6 headings',sheet6.row_values(0)[1:8])
for gid in [g125,g138]:
    totals = tuple(sum(cnt[i] for g,cnt in agg.items() if g in gid) for i in range(4))
    print(len(gid),'genes. S4 totals (records and person-gene pairs, Biankin then Jones)',totals)
    selected = [r for r in bn if r[0] in gid]
    print('Same Biankin events by source and validity',
          Counter(r[27] for r in selected),Counter(r[24] for r in selected))
    print('Genes with PCR source',sorted({r[0] for r in selected if r[27]=='PCR'}))
    for g in gid:
        v = [r for r in selected if r[0]==g]
        c = [r for r in normj if alias.get(r[0],r[0])==g]
        assert agg.get(g,(0,0,0,0))==(len(v),len(set(r[15] for r in v)),
                                         len(c),len(set(r[2].upper() for r in c)))
    if gid==g125:
        assert totals==(195,193,77,74)
print('37 percent from 1 - 159/251',1-159/251)
print('Cross-cohort sensitivity using S4, 99 vs 24. These are NOT false negative rates.')
for a,b in [(195,77),(193,74),(146,77),(195,74)]:
    print(a,b,'descriptive relative gap',round(1-(a/99)/(b/24),6))
print('Number missed given 159 recoveries, conditional on a fixed 251',
      251-159,'the reference event list is needed to establish matching.')

print('\nLater application. Publication ratios at zero article cutoff.')
with ZipFile(root/'genes-13-01105-s001.zip') as z:
    downstream = xl.load_workbook(BytesIO(z.read('Supplementary_file 2.xlsx')),
                                 data_only=True,read_only=True)
pubs = list(downstream.worksheets[0].values)[1:]
assert len(pubs)==19714
V = {r[5]:r[4] for r in pubs if r[5] and type(r[4]) in (int,float)}
P = [(r[7],r[4]) for r in pubs if r[7] and type(r[4]) in (int,float)]
p_names = Counter(g for g,x in P)
print('Passenger numeric rows, distinct symbols, repeated',len(P),len(p_names),sorted((g,n) for g,n in p_names.items() if n>1))
both = set(V)&set(p_names)
print('V, passenger, symbols in both, unused V symbols',len(V),len(P),sorted(both),sorted(set(g125)-set(V)))
print('Full list and role-only change',len(V),len(set(V)&set(scored)),len(set(V)&move))
assert set(scored)==set(g125) and set(V)<=set(g125)
for label,drop in [('original, overlaps retained',set()),('omit both memberships',both)]:
    a = [x for g,x in V.items() if g not in drop]
    b = [x for g,x in P if g not in drop]
    print(label,'N, means, sample SDs, contrast',len(a),len(b),mean(a),mean(b),stdev(a),stdev(b),mean(a)-mean(b))
    if not drop:
        assert (len(a),len(b))==(122,5574)
        assert [round(v,5) for v in (mean(a),stdev(a),mean(b),stdev(b))]==[.65829,.21241,.32873,.24935]
    else:
        test = ttest_ind(a,b,equal_var=False)
        print('Exploratory Welch test on disjoint groups, assumes independent genes',
              float(test.statistic),float(test.pvalue))

print('\nCheck stable labels against a second use of TCGA. Match exact IDs only.')
matched = xl.load_workbook(BytesIO((root/'NIHMS537460-supplement-01.xls').read_bytes()),
                          read_only=True,data_only=True)
kim = [r for r in list(matched.worksheets[0].values)[1:] if r[0]=='CRC']
shared = {r[1]:r[2] for r in kim if r[1] in info}
assert len(kim)==147 and len(shared)==146 and all(info[s][0]==t for s,t in shared.items())
print('Kim CRC total, exact links, classifications concordant',len(kim),len(shared),
      sum(info[s][0]==t for s,t in shared.items()))
print('Kim labels in reconstructed set',sorted(Counter(shared[s] for s in shared if s in hyper).items()))
all_ct = Counter(x[0][0] for x in selected34)
ranked = sorted(all_ct,key=all_ct.get,reverse=True)
print('Highest five original record totals and labels',[(all_ct[s],info[s][0]) for s in ranked[:5]])
for group in ['MSI-H','MSI-L','MSS']:
    members = [s for s in hyper if info[s][0]==group]
    tot = sum(all_ct[s] for s in members)
    print(group,len(members),ratio(tot,len(selected34)))
assert sum(all_ct[s] for s in hyper if info[s][0]=='MSS')==24316
print('Incomplete group sensitivity. Figure 5 observed fields only, no copy-count imputation.')
print('Medulloblastoma above two',sum(sum(t[2:6])>2 for t in s1e if t[1]=='Medulloblastoma'))
print('Role sensitivity unchanged for combined counts. Check direction only conditional on labels.')

print('\nTest the fitted edits on other S1E source cohorts. Only exact printed IDs ignoring case.')
import io
import json
import tarfile
import rdata


def compare(label,reference,by_case):
    joined = {s:v for s,v in reference.items() if s in by_case}
    relevant = Counter(g for s in joined for g in by_case[s] if g in swap or g=='TCF7L2')
    print(label,'target, joined, affected symbols',len(reference),len(joined),sorted(relevant.items()))
    print('Printed S2A then fitted list. Compare only the two sequence count columns.')
    called = counts(g125,by_case,joined)
    altered = counts(recon,by_case,joined)
    if label=='Colon':
        assert sum(called[k]==v for k,v in joined.items())==9 and joined==altered
    return len(joined)


# Read only serialized public data streams from the package, never execute its R code.
with tarfile.open(root/'CancerMutationAnalysis_1.26.0.tar.gz','r:gz') as pkg:
    for filename,suffix,group,pm in [('WoodColon07','Colon','Colorectal',17932254),
                                     ('WoodBreast07','Breast','Breast',17932254),
                                     ('ParsonsGBM08','GBM','Glioblastoma',18772396),
                                     ('JonesPancreas08','Pancreas','Pancreas',18772397)]:
        archive = pkg.extractfile('CancerMutationAnalysis/data/'+filename+'.RData')
        frame = rdata.read_rda(io.BytesIO(archive.read()))['GeneAlter'+suffix]
        by_case = defaultdict(list)
        for row in frame.itertuples():
            if row.Type=='Mut' and row.Screen=='Disc':
                by_case[row.Sample.upper()].append(row.Gene.split('@@')[0])
        targets = {r[0].upper():r[2:4] for r in s1e if r[1]==group and r[6]==pm}
        print('Case records in processed discovery data',sum(len(x) for x in by_case.values()))
        compare(suffix,targets,by_case)

calls = json.loads((root/'brca-sanger.json').read_text(encoding='utf-8'))
pa = defaultdict(list)
for r in calls:
    pa[r['sampleId'].upper()].append(r['gene']['hugoGeneSymbol'])
print('cBioPortal, later processed data, all retrieved rows',len(calls))
compare('Stephens',{r[0].upper():r[2:4] for r in s1e if r[6]==22722201},pa)

print('\nMedulloblastoma. Case count, sequence fields and exact symbol matches in the copy tables.')
with ZipFile(root/'1198056sTablesS1-10.zip') as mb:
    import re
    s4 = next(k for k in mb.namelist() if k.startswith('Table S4 '))
    t = xl.load_workbook(BytesIO(mb.read(s4)),read_only=True,data_only=True)
    disc = [r for r in t.worksheets[0].values if r[0]=='Discovery']
    samples = {r[5].upper() for r in disc}
    truth = {r[0].upper():r[2:6] for r in s1e if r[6]==21163964}
    assert len(disc)==225 and len(samples)==22 and len(truth)==21 and set(truth)<samples
    print('Discovery',sorted(Counter(r[9] for r in disc).items()))
    omitted = [r[9] for r in disc if r[5].upper() not in truth]
    print('Only row(s) for the unmatched subject',omitted)
    assert omitted==['Synonymous']
    by_case = defaultdict(list)
    for r in disc:
        if r[9] in ('Missense','Nonsense','INDEL','Splice site'):
            by_case[r[5].upper()].append(r[1])
    t2 = {k:v[:2] for k,v in truth.items()}
    assert counts(g125,by_case,t2)==t2
    assert counts(recon,by_case,t2)==t2
    for k in (5,6):
        sheet = xlrd.open_workbook(file_contents=mb.read(next(u for u in mb.namelist()
                                 if u.startswith('Table S%d '%k)))).sheet_by_index(0)
        exact = defaultdict(set)
        for i in range(2,sheet.nrows):
            sid = sheet.cell_value(i,0).upper()
            if sid in samples:
                exact[sid].update(set(re.split(r'[^A-Za-z0-9-]+',sheet.cell_value(i,4))) & set(g138))
        print('Copy table',k,'cases with rows, exact driver names',len(exact),sorted(g for s in exact for g in exact[s]))
        print('Unmatched subject in table and hits',[(s in exact,len(exact.get(s,()))) for s in samples-set(truth)])
        assert all(len(exact.get(s,()))==v[k-3] for s,v in truth.items())
print('If no listed driver is counted in the unmatched case, estimated zero share',
      ratio(11,21),ratio(12,22))
