"""Read-only crosswalk of the 2013 workbook with the published 2012 TCGA tables.
Usage: python colorectal.py JOURNAL_DIR SOURCES_DIR
Only aggregate counts are emitted. No alteration-level workflow.
"""
from pathlib import Path
from collections import Counter
from zipfile import ZipFile
from io import BytesIO
from hashlib import sha256
import openpyxl, xlrd, sys, json, statistics

p,source=map(Path,sys.argv[1:])
report={}
study=p/'1235122TablesS1-4.xlsx'
archive1,=source.glob('*MOESM71*.zip')
archive2,=source.glob('*MOESM70*.zip')
report['sha256']={f.name:sha256(f.read_bytes()).hexdigest() for f in [study,archive1,archive2]}
book=openpyxl.load_workbook(study,data_only=True,read_only=True)
candidates=[r for r in book.worksheets[4].values if len(r)>6 and r[6]==22810696]
selected={r[0] for r in candidates}
assert len(selected)==len(candidates)==190 and all(r[1]=='Colorectal' for r in candidates)
with ZipFile(archive1) as z:
    name,=[s for s in z.namelist() if s.endswith('Sup Table 1.xls')]
    s=xlrd.open_workbook(file_contents=z.read(name)).sheet_by_name('summary')
assert [s.cell_value(0,i) for i in (0,1,10,14)]==['patient','sequenced','MSI_status','hypermutated']
rows=[s.row_values(i) for i in range(1,s.nrows) if s.cell_value(i,1)==1]
all_ids={r[0] for r in rows}
assert len(all_ids)==len(rows)==224 and selected<=all_ids
for key,ids in [('S1E',selected),('not_in_S1E',all_ids-selected)]:
    report[key]=dict(total=len(ids),MSI=Counter(r[10] for r in rows if r[0] in ids),
                      hypermutated=sum(int(r[14]) for r in rows if r[0] in ids),
                      joint_MSI_hypermutated=Counter(f'{r[10]}/{int(r[14])}' for r in rows if r[0] in ids))
with ZipFile(archive2) as z:
    name,=[s for s in z.namelist() if s.endswith('Table 2.xlsx')]
    sheet=openpyxl.load_workbook(BytesIO(z.read(name)),data_only=True,read_only=True).worksheets[0]
stream=sheet.iter_rows(min_col=1,max_col=25,values_only=True)
head=next(stream)
assert head[8]=='Variant_Classification' and head[15]=='Tumor_Sample_Barcode' and head[24]=='Validation_Status'
counts={k:Counter() for k in all_ids}
genes={k:set() for k in all_ids}
kinds={k:Counter() for k in all_ids}
changes={k:set() for k in all_ids}
statuses={k:Counter() for k in all_ids}
codes={k:Counter() for k in all_ids}
with_starts=Counter()
all_but_silent=Counter()
howmany=Counter()
for r in stream:
    if r[15] is None:
        assert not any(r)
        continue
    key=r[15][:12]
    counts[key][r[8]]+=1
    if r[24]=='Valid' and r[8]!='Silent':
        all_but_silent[key]+=1
        if r[8].startswith(('De_novo_Start','Missense','Nonsense','Frame','In_Frame','Translation','Splice','Nonstop')):
            with_starts[key]+=1
    howmany[str(r[24])]+=1
    if r[8].startswith(('Missense','Nonsense','Frame','In_Frame','Translation','Splice','Nonstop')):
        genes[key].add(r[0])
        kinds[key][r[9]]+=1
        changes[key].add(tuple(r[4:7]))
        statuses[key][r[24]]+=1
        codes[key][(r[8],r[24])]+=1
for key,ids in [('S1E',selected),('not_in_S1E',all_ids-selected)]:
    freq=Counter()
    for i in ids:
        freq.update(counts[i])
    report[key]['classes']=freq
    report[key]['records']=sum(freq.values())
    for title,tally in [('coding_kinds',kinds),('status',statuses)]:
        report[key][title]=sum([tally[i] for i in ids],Counter())
    for title,values in [('by_gene',[len(genes[i]) for i in ids]),('by_record',[sum(kinds[i].values()) for i in ids]),('by_coordinate',[len(changes[i]) for i in ids])]:
        report[key][title]=dict(total=sum(values),mean=statistics.mean(values),sd=statistics.stdev(values),quartiles=statistics.quantiles(values,n=4,method='inclusive'))
valid=sorted([statuses[i]['Valid'] for i in all_ids], reverse=True)
contrast=Counter()
for c in codes.values():
    contrast.update(c)
report['by_class']={k+' '+v:count for (k,v),count in contrast.items()}
s1a=list(book.worksheets[0].values)
s1c=list(book.worksheets[2].values)
assert all(s1a[k-1][3]=='Validated' and s1a[k-1][5]==22810696 for k in (102,103))
assert s1c[6][2]==201 and s1c[7][2]==34
n,g=201,11
mu,sd=s1c[6][3:5]
# For g observations with sum S, removing the grand mean gives displacements
# summing to S-g*mu, while the others sum to its negative. By Cauchy-Schwarz,
# total squared deviations >= (S-g*mu)^2*(1/g + 1/(n-g)).
# n*sd^2 is conservative for either conventional SD denominator n-1 or n.
maximum=g*mu+sd*(g*(n-g))**.5
A=sum(s1a[j-1][1]*s1a[j-1][2] for j in (102,103))
B=round(s1c[7][2]*s1c[7][3])
C=round(mu*n)
report['broader_class_sets']={}
for tag,cs in [('coding_plus_de_novo_starts',with_starts),('even_including_all_noncoding_except_Silent',all_but_silent)]:
    report['broader_class_sets'][tag]=dict(greatest_34=sum(sorted(cs.values(),reverse=True)[:34]),all_224=sum(cs.values()))
report['all_records_by_status']=howmany
report['bounds']=dict(S1A_224_implied=A,S1C_34=B,S1C_201=C,valid_224=sum(valid),
                      valid_largest_34=sum(valid[:34]),deficit_at_34=B-sum(valid[:34]),
                      max_11_even_if_population_SD=maximum,
                      min_224_if_34_plus_190_disjoint=B+C-int(maximum),
                      deficit_when_disjoint=B+C-int(maximum)-sum(valid))
assert sum(howmany.values())==90059
assert sum(valid)==60313
assert all(s1c[k][9]==22810696 for k in (7,))
assert str(22810696) in str(s1c[6][9]) and str(17932254) in str(s1c[6][9])
assert s1a[2][1]==11 and s1a[2][5]==17932254
assert round(B)==54281 and round(C)==14177
print(json.dumps(report,sort_keys=True,indent=2))
