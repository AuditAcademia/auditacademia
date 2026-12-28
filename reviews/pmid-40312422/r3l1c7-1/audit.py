"""Reconcile the recorded observations and check the published contrasts. Offline."""
from pathlib import Path
import hashlib, itertools, json, re, subprocess, sys, zipfile
import xml.etree.ElementTree as ET
import numpy as np
import openpyxl
from scipy import stats
here = Path(__file__).resolve().parent
src = Path(sys.argv[1]).resolve()
book = next(src.glob("*MOESM4*ESM.xlsx"))
if (here/"review.json").exists():
    items = json.loads((here/"review.json").read_text(encoding="utf8"))["materials"]
    names = {"pdf":"article.pdf", "xml":"article.xml", "structure":"8rri.json", "atoms":"8rri.cif.gz", "chun":"immunity_oa.xml", "charamis":"leukemia_oa.xml"}
    for item in items:
        key=item["id"]
        if key.startswith("emd-"):names[key]=key[4:]+".json"
        if key.startswith("supp-"):names[key]=item["url"].rsplit("/",1)[-1]
    assert names["supp-4"] == book.name
    for key,fn in names.items():
        entry=next(v for v in items if v["id"]==key)
        if hashlib.sha256((src/fn).read_bytes()).hexdigest()!=entry["sha256"]:
            raise ValueError("Source file changed: "+fn)

def run(name, *args):
    return subprocess.check_output([sys.executable,"-I","-X","utf8",here/name,*args],encoding="utf8").strip()

# Exact duplicate screen. Include all stored numeric cells. Report matching values
# with more than five decimal places, including concentration grids separately.
with zipfile.ZipFile(book) as z:
    print("Embedded workbook objects", [p for p in z.namelist() if p.startswith("xl/media/")])
wb = openpyxl.load_workbook(book, data_only=True, read_only=True)
long = {}
print("Numeric cells by sheet, including time, concentrations, reference values and IDs")
for ws in wb:
    count=0
    for row in ws:
        for c in row:
            v=c.value
            if type(v) not in [float,int]:continue
            count+=1
            if abs(v-round(v,5))>1e-9:long.setdefault(v,[]).append(ws.title+"!"+c.coordinate)
    print(ws.title,count)
for v,places in long.items():
    if len(places)>1:print("Repeated",v,", ".join(places))

def block(key,cells):
    return np.array([[c.value for c in row] for row in wb[key][cells]],float)

print("S1G. Reconcile group differences across 4 donors")
obs=block("sFig-1G+H","C21:E24")
repaired=block("sFig-1G+H","C15:E18")-block("sFig-1G+H","C3:E6")
def paired(x):
    for i in (1,2):
        d=x[:,0]-x[:,i]
        lo,hi=stats.t.interval(.95,len(d)-1,loc=d.mean(),scale=stats.sem(d))
        print("Control minus group",i,"mean and unadjusted paired 95% interval","%.6f %.6f %.6f"%(d.mean(),lo,hi))
    res=x-x.mean(0)-x.mean(1,keepdims=True)+x.mean()
    df=(x.shape[0]-1)*(x.shape[1]-1)
    print("Pooled repeated measures sensitivity, control vs 5 and 10",
          stats.studentized_range.sf(abs(x.mean(0)[0]-x.mean(0)[1:])/np.sqrt(np.sum(res**2)/df/len(x)),3,df))
for label,x in [("source",obs),("reconstructed",repaired)]:
    print(label)
    paired(x)
# S2. No row order assumption needed for the comparison of means.
sa=block("sFig-2A+B","B6:F8"),block("sFig-2A+B","H6:L8")
sb=[block("sFig-2A+B",rg).sum(0).reshape(5,3).T for rg in ("C19:Q22","C31:Q34")]
for name,vals in (("S2A",sa),("S2B",sb)):
    print(name,"mean percentage-point decrease from stimulated control at 72h, CD4 CD8",*[round((x[:,1]-x[:,2]).mean(),5) for x in vals])
for label,b in [("same",sb),("crossed",sb[::-1])]:
    # Independently sort the three values in each condition for the minimum
    # absolute deviation among every possible within-condition donor pairing.
    distance=np.abs(np.sort(sa,axis=1)-np.sort(b,axis=1))
    print(label,"best within-condition matching, mean/max absolute distance",round(distance.mean(),6),round(distance.max(),6))
wb.close()
supp=run("supplement.py",book)
print(supp)
print(run("fig1.py",book,src/"article.pdf"))
print(run("particle_check.py","--archives",src))
for filename,rid in [("immunity_oa.xml","B33-antioxidants-14-01008"),("leukemia_oa.xml","CR157")]:
    article=ET.parse(src/filename)
    ref=article.find(".//ref[@id='"+rid+"']")
    assert ref is not None and "Shao" in "".join(ref.itertext())
    passages=[p for p in article.findall(".//p") if any(rid in x.get("rid","").split() for x in p.findall(".//xref"))]
    assert any("tigecycline" in "".join(p.itertext()).lower() for p in passages)
    print(filename,rid,"paragraphs including citation (tables may be nested)",len(passages))
print("Optional numerical back-check in R, see r-results.txt.")
