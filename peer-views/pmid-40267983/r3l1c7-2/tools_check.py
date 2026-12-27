import json, re, pymupdf as fitz
rs="".join(p.get_text() for p in fitz.open("inputs/rs.pdf")); rs=re.sub(r"\s+"," ",rs)
j=json.load(open("inputs/review.json",encoding="utf-8"))
items=j["study_tools"]["items"]; print("tools listed:",len(items))
miss=[]
for it in items:
    nm=it["name"]; v=it["version"]
    inrs = nm.lower() in rs.lower()
    vers=[x.strip() for x in re.split(r" and |,",v)] if v!="not_reported" else []
    vok=all(x in rs for x in vers) if vers else None
    if v!="not_reported" and not (inrs and vok): miss.append((nm,v,inrs,vok))
    print("%-22s %-18s name_in_reporting_summary=%-5s version_in_text=%s"%(nm,v,inrs,vok))
print("\nlisted with a stated version but not found in Reporting Summary text:",miss)
