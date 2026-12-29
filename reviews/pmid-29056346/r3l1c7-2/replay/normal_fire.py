"""Alternative matched normal conventions for the primary PRAD and PCPG tumors.
Run python normal_fire.py ARCHIVES OUTPUT after prepare_fire.py.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import re
import tarfile
from prepare_fire import SOURCES,load,write

def controls(src,archive,out):
    cohort=src[0]
    path,_=load(src,archive,False)
    cases=defaultdict(lambda:defaultdict(dict))
    samples=defaultdict(set)
    with tarfile.open(path,"r:gz") as tar:
        for m in tar:
            if not m.isfile() or not m.name.endswith(".maf.txt"):
                continue
            lines=(s.decode("utf-8",errors="replace").split("\t")
                   for s in tar.extractfile(m) if s.strip() and not s.startswith(b"#"))
            header=[k.lower() for k in next(lines)]
            assert header[15:17]==["tumor_sample_barcode","matched_norm_sample_barcode"]
            assert header[10:13]==["reference_allele","tumor_seq_allele1","tumor_seq_allele2"]
            for row in lines:
                tumor,normal=row[15:17]
                if tumor[13:15]!="01":continue
                case=tumor[:12]
                assert case==normal[:12]
                assert row[3]=="37" and row[10]==row[11]!=row[12]
                samples[case].add(tumor)
                control=normal[13:15]
                assert control in ("10","11")
                key=(case,re.sub("^chr","",row[4],flags=re.I),int(row[5]),row[10],row[12])
                cases[case][control][key]=None
    assert all(len(v)==1 for v in samples.values())
    print(cohort,"cases with two controls",sum(len(x)>1 for x in cases.values()))
    for mode in ("blood","solid","both"):
        result=[]
        for options in cases.values():
            if len(options)==1:
                result.extend(next(iter(options.values())))
            elif mode=="both":
                result.extend(k for k in options["10"] if k in options["11"])
            else:
                result.extend(options["10" if mode=="blood" else "11"])
        write(cohort+"_"+mode,out,result)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archives",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    for src in SOURCES:
        if src[0] in ("PCPG","PRAD","PCPG_aug"):
            controls(src,args.archives,args.out)
