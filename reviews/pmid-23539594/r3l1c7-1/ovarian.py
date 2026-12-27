"""Read-only check of S1A and S1C against TCGA ovarian Supplementary Table S2.1.
Usage: python ovarian.py JOURNAL_DIR SOURCES_DIR
"""
from collections import Counter
from pathlib import Path
from hashlib import sha256
import csv, json, statistics, sys
import openpyxl

journal,sources=map(Path,sys.argv[1:])
f=sources/'NIHMS313090-supplement-13.txt'
study=journal/'1235122TablesS1-4.xlsx'
book=openpyxl.load_workbook(study,read_only=True,data_only=True)
A=list(book.worksheets[0].values)[31]
C=list(book.worksheets[2].values)[21]
assert A[5]==C[9]==21720365 and A[1]==C[2]==316
with f.open(encoding='latin-1',newline='') as stream:
    parsed=csv.reader(stream,delimiter='\t')
    assert next(parsed)[0]=='Somatic Mutations'
    headers=next(parsed)
    assert [headers[i] for i in [8,15,24,25]]==['Variant_Classification','Tumor_Sample_Barcode','Validation_Status','Mutation_Status']
    # Keep only fields required for aggregate counts, without separate exports.
    rows=[(r[15][:12],r[8],r[24]) for r in parsed if r[25]=='Somatic']
ids=set(r[0] for r in rows)
assert len(rows)==19356 and len(ids)==316
classes={'Missense_Mutation','Nonsense_Mutation','Splice_Site','Nonstop_Mutation',
         'Frame_Shift_Del','Frame_Shift_Ins','In_Frame_Del','In_Frame_Ins'}
def compare(include,valid):
    relevant=[r for r in rows if r[1] in include and (r[2]=='Valid' or not valid)]
    counts=Counter(r[0] for r in relevant)
    dist=[counts[t] for t in ids]
    return dict(records=len(relevant),status=Counter(r[2] for r in relevant),
                mean=statistics.mean(dist),sd=statistics.stdev(dist),
                quartiles=statistics.quantiles(dist,n=4,method='inclusive'))
output=dict(sha256={u.name:sha256(u.read_bytes()).hexdigest() for u in (f,study)},
            cases=len(ids),rows=len(rows),by_class_status=Counter(k+' '+v for _,k,v in rows),
            S1A_events=A[1]*A[2],S1C_events=C[2]*C[3],S1C_mean_sd_quartiles=[C[3],C[4],C[6],C[5],C[7]])
for title,include in [('coding',classes),('coding_plus_splice_region',classes|{'Splice_Region'})]:
    output[title]=dict(all=compare(include,False),valid=compare(include,True))
estimate=output['coding']['all']
assert [estimate['mean'],estimate['sd'],*estimate['quartiles']]==output['S1C_mean_sd_quartiles']
assert estimate['records']==output['S1C_events']
assert output['coding_plus_splice_region']['valid']['records']==output['S1A_events']
# The 2012 breast paper (PMID 22722201, Results) reports these aggregate
# class totals. Crosswalk only if all 11 cases from PMID 17932254 contribute
# the weighted S1A row 4 estimate. These are not participant data.
classes_breast={'missense':4737,'nonsense':422,'splice':158,'stop_readthrough':8,'indels':277}
early=list(book.worksheets[0].values)[3]
later=list(book.worksheets[0].values)[95]
assert early[5]==17932254 and later[5]==22722201 and (early[1],later[1])==(11,100)
B=list(book.worksheets[1].values)[2]
C=list(book.worksheets[2].values)[4]
D=list(book.worksheets[3].values)[4]
output['breast']=dict(earlier=early[1]*early[2],later_author_counts=classes_breast,
    combined_from_sources=early[1]*early[2]+sum(classes_breast.values()),
    S1A=early[1]*early[2]+later[1]*later[2],S1B=B[3],S1C=C[2]*C[3],S1D=D[2]*D[5])
print(json.dumps(output,sort_keys=True,indent=2))
