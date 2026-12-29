"""Audit aliquot overlap using only public GDC metadata. Do not download BAMs.
Run python match_fire.py ARCHIVES OUTPUT --download after prepare_fire.py.
Use a separate directory for changing GDC responses. Keep individual IDs offline.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path
import tarfile
import urllib.parse
import urllib.request
from prepare_fire import SOURCES, load, readmaf, write

def metadata_url(cohort):
    filters={"op":"and","content":[
        {"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-"+cohort]}},
        {"op":"in","content":{"field":"experimental_strategy","value":["WXS"]}},
        {"op":"in","content":{"field":"data_type","value":["Aligned Reads"]}}
    ]}
    return ("https://api.gdc.cancer.gov/files?filters="+urllib.parse.quote_plus(json.dumps(filters))+
            "&fields=file_name,cases.submitter_id,cases.samples.portions.analytes.aliquots.submitter_id&size=3000")

def pairs(cohort,path,download):
    f=path/(cohort+"_al.txt")
    if not f.exists() and download:
        with urllib.request.urlopen(metadata_url(cohort),timeout=90) as response:
            data=response.read()
        json.loads(data)
        f.write_bytes(data)
    g=json.loads(f.read_bytes())["data"]
    assert g["pagination"]["total"]==len(g["hits"])
    aliquots=defaultdict(set)
    for hit in g["hits"]:
        for case in hit["cases"]:
            for sample in case["samples"]:
                for portion in sample["portions"]:
                    for analyte in portion["analytes"]:
                        for a in analyte["aliquots"]:
                            aliquots[case["submitter_id"]].add(a["submitter_id"])
    return aliquots

def evaluate(src,args):
    cohort=src[0]
    aliquots=pairs(cohort.split("_")[0],args.archives,args.download)
    primary="03" if cohort=="LAML" else "01"
    f,_=load(src,args.archives,False)
    comparisons=defaultdict(set)
    with tarfile.open(f,"r:gz") as tar:
        for m in tar:
            if not m.isfile() or not m.name.endswith(".maf.txt"):
                continue
            lines=(s.decode("utf-8",errors="replace").split("\t")
                   for s in tar.extractfile(m) if s.strip() and not s.startswith(b"#"))
            header=[k.lower() for k in next(lines)]
            t=header.index("tumor_sample_barcode")
            n=header.index("matched_norm_sample_barcode")
            for row in lines:
                tumor,normal=row[t],row[n]
                if tumor[13:15]!=primary:
                    continue
                assert tumor[:12]==normal[:12]
                comparisons[tumor[:12]].add((tumor,normal))
    found={c for c,v in comparisons.items() if all(t in aliquots[c] and n in aliquots[c] for t,n in v)}
    print(cohort,len(comparisons),len(found),sum(len(v)>1 for v in comparisons.values()))
    if cohort=="LAML":
        records=[row for code,row in readmaf(f) if code==primary and row[0] in found]
        write("LAML_wxs",args.out,records)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archives",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--download",action="store_true")
    args=p.parse_args()
    print("Cohort cases exact_WXS_metadata_matches multiple_primary_aliquot_pairs")
    for src in SOURCES[:5]+[s for s in SOURCES if s[0]=="PCPG_aug"]:
        evaluate(src,args)
