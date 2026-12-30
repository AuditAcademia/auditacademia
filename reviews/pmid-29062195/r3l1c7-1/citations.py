"""Offline cross-check of three public XMLs and Zhou supplement 1. Prints aggregates only."""
import sys
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from collections import Counter
import xlrd
from scipy.stats import fisher_exact,chi2_contingency,binomtest
from csv import writer

folder=Path(sys.argv[1])
def source(name,expected):
    raw=(sys.stdin.buffer.read() if name.endswith(".xls") and "--stdin" in sys.argv
         else (folder/name).read_bytes())
    assert sha256(raw).hexdigest()==expected,name
    return raw

def words(elem):
    return " ".join(" ".join(elem.itertext()).split())

def trace(article,h,ref):
    doc=ET.fromstring(source(article+".xml",h))
    assert "10.14202/vetworld.2017.1063-1065" in words(doc.find(".//ref[@id='"+ref+"']"))
    return [words(z) for z in doc.iter() if z.tag in ("tr","p") and
            any(q.get("rid")==ref for q in z.iter("xref"))]

zhou=trace("6420808","8c41695ea5bbd2d733cd65b03753d32f31a079ea25783ed53d48e14a464b32cc","ref-8")
duan=trace("7003632","dc620b9ab4ea76728765efc73495a51e6f792ea3b9ddffbd36df4c4b9938db5b","ref28")
teimouri=trace("9825698","1cee6683ad3908d8a8edb74645fd6704aa4377701836dac787304fd82ba60ba3","B37")
assert any("no significant difference" in t and "IgM" in t for t in zhou)
assert any("carcinogenesis" in t and "gene expression" in t for t in duan)
assert all(any("Leukemia 170 "+n in t and "10–60" in t for t in teimouri) for n in ("96","10 "))
print("Citations checked. Read each surrounding paragraph before assigning meaning.")
book=xlrd.open_workbook(file_contents=source("peerj-07-6604-s001.xls",
    "0a83c2e2f176a8227612dbd165e5ce784adb78ccc0366531eecd1244c8339ab9"))
case,control=book.sheets()
assert case.cell_value(0,3)=="Disease" and case.cell_value(0,14)=="Chemotherapy history"
def rows(sheet):
    assert sheet.nrows==340
    assert [v.lower() for v in sheet.row_values(0)[-3:]]==["igg","igm","infection"]
    data=[sheet.row_values(i) for i in range(1,sheet.nrows)]
    for r in data:
        assert set(r[-3:])<={"yes","no"}
        assert (r[-1]=="yes")==("yes" in r[-3:-1])
    return data

a,b=rows(case),rows(control)
cml=[r for r in a if r[3]=="CML"]
assert Counter(r[3] for r in a)=={"CML":53,"AML":132,"ALL":116,"CLL":38}
assert Counter(r[14] for r in cml)=={"yes":39,"no":14}
assert sum(r[-1]=="yes" and r[14]=="no" for r in cml)==0
assert sum(r[2]==1 for r in cml)==13
print("CML age 1, CML group and all controls:",13,len(cml),sum(r[2]==1 for r in b),len(b))
out=[]
for label,patients in [("all",a),("myeloid",[r for r in a if r[3] in ("CML","AML")]),("CML",cml)]:
    for j,test in [(-3,"IgG"),(-2,"IgM"),(-1,"either")]:
        x,y=[sum(r[j]=="yes" for r in group) for group in (patients,b)]
        table=[[x,len(patients)-x],[y,len(b)-y]]
        ci=binomtest(x,len(patients)).proportion_ci()
        # Age-only descriptive standardization of full controls to patient ages.
        expected=sum(sum(r[j]=="yes" for r in b if r[2]==age)/sum(r[2]==age for r in b)
                     for age in (r[2] for r in patients))/len(patients)
        out.append([label,test,x,len(patients),y,len(b),round(100*expected,4),round(100*ci.low,4),
                    round(100*ci.high,4),round(chi2_contingency(table,correction=False).pvalue,7),
                    round(fisher_exact(table).pvalue,7)])
assert [z[2] for z in out]==[48,13,57,20,8,25,2,2,4]
assert [z[4] for z in out]==[31,14,33]*3
with Path(__file__).with_name("zhou.csv").open("w",encoding="utf-8",newline="") as f:
    w=writer(f,lineterminator="\n")
    w.writerow("group antibody positive total control_positive control_total age_standardized_control_pct patient_pct_low95 patient_pct_high95 unpaired_pearson_p unpaired_fisher_p".split())
    w.writerows(out)
