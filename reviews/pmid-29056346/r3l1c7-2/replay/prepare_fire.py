"""Stage public Broad Firehose mutation tables for a candidate 2017 replay.

python prepare_fire.py ARCHIVES OUTPUT --download
Omit --download for offline verification. Do not publish the staged patient files.
A similar sample total does not establish membership in the historical analysis.
"""
import argparse
import hashlib
from pathlib import Path
import re
import tarfile
import urllib.request

# Table labels are local scenario labels. Dates and checksums specify actual files.
SOURCES = [
    ("KICH","2015_11_01","Calls","7364b016221c83a3d35227a31f44b4f3aa6a5a3777f3e2b3ac03e1cbb2a53539"),
    ("LAML","2015_11_01","Calls","4b053313dd19ce507053480cea2b525010acfc0192d9294b09a067bb3ec84592"),
    ("PAAD","2015_11_01","Calls","b7606d921b0b565271bfc1d77a99ba324c247b7f4cc4b81d14f62997743bf4ea"),
    ("PCPG","2015_11_01","Calls","1417a5f19b1c144c722f27a3e8dedc09439354e95bc2f6b61f8d1d1b35eca930"),
    ("PRAD","2016_01_28","Raw_Calls","777c1d322cfe27cb9da67d2ddf5cb33e146947a41c5e1635d2ac6863f53fd703"),
    ("PAAD_jan","2016_01_28","Calls","d63ebf2a8c73956f533e0354497772a8a8db0524bc2935efc45e802b71cc6b71"),
    ("PAAD_raw","2016_01_28","Raw_Calls","bdf507ff978c342327547920561c2777a1b77acc3c19d6da8e5288c46b1817e6"),
    ("PRAD_nov","2015_11_01","Calls","477de58fa367a855d28f142bdf3997c16b73c0196e1b6cf38326cc5ec693bc6a"),
    ("PCPG_aug","2015_08_21","Calls","7913ba7624c6371983865e4398c05c345e56e8c3ac6b361953e193abc3c12ef1")
]
BASE = "https://gdac.broadinstitute.org/runs/stddata__{d}/data/{c}/{stamp}/"
ARCHIVE = "gdac.broadinstitute.org_{c}.Mutation_Packager_{kind}.Level_3.{stamp}00.0.0.tar.gz"

def load(src,archive,download):
    name,d,kind,sha=src
    c=name.split("_")[0]
    url=(BASE+ARCHIVE).format(c=c,d=d,kind=kind,stamp=d.replace("_",""))
    local=archive/(c+("_raw_" if kind=="Raw_Calls" else "_")+d+".tar.gz")
    if not local.exists() and download:
        with urllib.request.urlopen(url,timeout=120) as response:
            data=response.read()
        if hashlib.sha256(data).hexdigest()!=sha:
            raise ValueError(url)
        local.write_bytes(data)
    if hashlib.sha256(local.read_bytes()).hexdigest()!=sha:
        raise ValueError(local)
    return local,url

def readmaf(archive):
    fields="tumor_sample_barcode chromosome start_position reference_allele tumor_seq_allele1 tumor_seq_allele2".split()
    with tarfile.open(archive,"r:gz") as tar:
        for member in tar:
            if not member.isfile() or not member.name.endswith(".maf.txt"):
                continue
            lines=(line.decode("utf-8",errors="replace").rstrip("\r\n").split("\t")
                   for line in tar.extractfile(member) if line.strip() and not line.startswith(b"#"))
            header=[v.lower() for v in next(lines)]
            ix=[header.index(k) for k in fields]
            for row in lines:
                tumor,chrom,pos,ref,a1,a2=[row[j] for j in ix]
                assert re.match(r"^TCGA-\w\w-\w{4}-\d\d",tumor)
                alt=a2 if a2!=ref else a1
                assert alt!=ref and (a1==ref or a2==ref or a1==a2)
                yield tumor[13:15],(tumor[:12],re.sub("^chr","",chrom,flags=re.I),int(pos),ref,alt)

def write(name,folder,records):
    # Stable de-duplication. Retain all annotations and pre-ceiling rows.
    unique=dict.fromkeys(records)
    with (folder/(name+".tsv")).open("w",encoding="ascii",newline="") as f:
        f.write("sampleID\tchr\tpos\tref\talt\n")
        for row in unique:
            f.write("\t".join(map(str,row))+"\n")
    n=len({row[0] for row in unique})
    print(name,n,len(records),len(unique),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("archives",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--download",action="store_true")
    args=p.parse_args()
    for d in (args.archives,args.out):
        d.mkdir(exist_ok=True,parents=True)
    print("Dataset patients raw_rows patient_variants")
    for src in SOURCES:
        name=src[0]
        local,url=load(src,args.archives,args.download)
        records=list(readmaf(local))
        # Pool primary records by case and variant. LAML uses primary blood.
        primary=[row for code,row in records if code==("03" if name=="LAML" else "01")]
        write(name,args.out,primary)
        if len(primary)<len(records):
            # Alternate coding of metastatic/additional aliquots for sensitivity.
            write(name+"_all",args.out,[row for code,row in records])

if __name__=="__main__":
    main()
