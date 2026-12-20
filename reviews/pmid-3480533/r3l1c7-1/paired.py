"""Check paired total substitution burdens, without fitting any UV signature.
Usage: python paired.py PMC12448954.1.xml ljaf173_supplementary_data.zip
"""
import csv, io, math, statistics, sys, zipfile
from xml.etree import ElementTree as ET
import openpyxl

def export(key, names, body):
    with open(key+".csv","w",newline="") as out:
        w=csv.writer(out)
        w.writerow(names.split())
        w.writerows(body)

def signed(values):
    # Enumerate the two tails of the signed-rank statistic under sign symmetry.
    # Double the average ranks for ties. Omit zero paired differences.
    a=[x for x in values if x]
    z=list(map(abs,a))
    ranks=[1+sum(y<x for y in z)+sum(y<=x for y in z) for x in z]
    observed=abs(sum(r if x>0 else -r for x,r in zip(a,ranks)))
    null=[0]
    for r in ranks:
        null=[s+d for s in null for d in (r,-r)]
    return sum(abs(k)>=observed for k in null)/len(null)

def main():
    table=ET.parse(sys.argv[1]).find(".//table-wrap[@id='ljaf173-T2']")
    if table is None:
        table=ET.parse(sys.argv[1]).findall(".//table-wrap")[1]
    assert "Table 2" in "".join(table.find("label").itertext())
    article={}
    for row in table.findall(".//tr"):
        a=["".join(cell.itertext()).strip() for cell in row.findall("td")]
        if not a: continue
        if len(a)==1 and "skin" in a[0].lower(): site=a[0].split()[0].capitalize()
        if len(a)==9 and a[0].isdigit():
            key=(site,int(a[0]))
            assert key not in article
            article[key]=tuple(float(x) for x in a[4:6])
    assert len(article)==24 and sum(k[0]=="Buttock" for k in article)==14
    with zipfile.ZipFile(sys.argv[2]) as archive:
        file=io.BytesIO(archive.read("Tables S1 and S2.xlsx"))
    sheet=openpyxl.load_workbook(file,read_only=True,data_only=True)["Table S1"]
    h=next(sheet.values)
    assert h[18:]==("Bp sequenced","Observed mutations","Corrected mutations")
    wb={}
    for i,r in enumerate(sheet.iter_rows(min_row=2,values_only=True),2):
        if (r[2],r[1]) not in article or r[3] not in ("Pre","Post"): continue
        key=r[2],r[1],r[3]
        assert key not in wb
        wb[key]=(i,r[20]*1e6/r[18],r[19]*1e6/r[18])
    records=[]
    for (s,n),(p,q) in article.items():
        i,x,rawx=wb[s,n,"Pre"]
        j,y,rawy=wb[s,n,"Post"]
        a,b=round(x,3),round(y,3)
        verdict="same" if (p,q)==(a,b) else "reversed" if (p,q)==(b,a) else "different"
        records.append([s,n,p,q,i,j,x,y,rawx,rawy,verdict])
    assert len(wb)==48 and [(r[0],r[1],r[-1]) for r in records if r[-1]!="same"]==[("Buttock",2,"reversed")]
    export("pairs","site patient T2_pre T2_post S1_pre_row S1_post_row S1_pre_corrected S1_post_corrected S1_pre_raw S1_post_raw comparison_3dp",records)
    results=[]
    for s in ("Buttock","Forearm"):
        for mode,start in (("table2",2),("supplement",6),("omit_conflict",6),("uncorrected_counts",8)):
            rows=[r for r in records if r[0]==s and (mode!="omit_conflict" or r[-1]=="same")]
            before=[r[start] for r in rows]
            after=[r[start+1] for r in rows]
            diff=[round(q-p,12) for p,q in zip(before,after)]
            up=sum(x>0 for x in diff)
            down=sum(x<0 for x in diff)
            n=up+down
            p=min(1,2*sum(math.comb(n,i) for i in range(min(up,down)+1))/2**n)
            results.append([s,mode,len(diff),up,down,diff.count(0),*[round(statistics.median(v),6) for v in (before,after,diff)],signed(diff),p])
    export("paired_checks","site source pairs up down tied median_pre median_post median_delta signed_rank_p sign_p",results)
    print(*results,sep="\n")
if __name__=="__main__": main()
