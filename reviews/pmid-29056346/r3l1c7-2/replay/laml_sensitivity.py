"""Post hoc LAML illustration. The two restrictions here are NOT in the paper.
A sample count match alone cannot identify the cohort. Run after the two hg19 maps.
python laml_sensitivity.py ARCHIVES OUTPUT
"""
from pathlib import Path
import argparse
import tarfile
from prepare_fire import load,SOURCES,write

def sensitivity(archives,out):
    src=next(x for x in SOURCES if x[0]=="LAML")
    archive,_=load(src,archives,False)
    cases={r.split("\t")[0] for r in (out/"LAML_wxs.tsv").read_text().splitlines()[1:]}
    paired={}
    with tarfile.open(archive,"r:gz") as tar:
        for member in tar:
            if not member.isfile() or not member.name.endswith(".maf.txt"):
                continue
            rows=(line.decode().split("\t") for line in tar.extractfile(member)
                  if line.strip() and not line.startswith(b"#"))
            header=next(rows)
            assert header[15:17]==["Tumor_Sample_Barcode","Matched_Norm_Sample_Barcode"]
            for row in rows:
                t,n=row[15:17]
                case=t[:12]
                if case in cases:
                    assert paired.setdefault(case,(t,n))==(t,n)
    assert cases==paired.keys()
    # Deliberately chosen AFTER comparing candidate denominators with Table S1.
    chosen={case for case,(t,n) in paired.items() if t[-2:]==n[-2:] and n[13:15]=="11"}
    print("Exome pairs, post hoc subset",len(paired),len(chosen))
    for key in ("hg19","broad"):
        records=[r.split("\t") for r in (out/("LAML_wxs_"+key+".tsv")).read_text().splitlines()[1:]]
        write("LAML_posthoc_"+key,out,[tuple(r) for r in records if r[0] in chosen])

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archives",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    sensitivity(args.archives,args.out)
