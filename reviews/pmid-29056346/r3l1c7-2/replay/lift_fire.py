"""Remap LAML build 36 mutation coordinates to hg19. Run after match_fire.py.
python lift_fire.py ARCHIVES OUTPUT --download
Uses the UCSC chain as data. Requires full, unique, same-chromosome block mapping.
"""
import argparse
import hashlib
import gzip
import urllib.request
from pathlib import Path
from collections import defaultdict, Counter
from prepare_fire import write

SHA="f1e57673d8f306ea4ed1553ea5fc2001b3cc3d149eef501fc97305b3b3e2a9d6"
URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg19.over.chain.gz"

def blocks(args):
    archive=args.archives/URL.rsplit("/",1)[1]
    if not archive.exists() and args.download:
        with urllib.request.urlopen(URL,timeout=60) as response:
            content=response.read()
        assert hashlib.sha256(content).hexdigest()==SHA
        archive.write_bytes(content)
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==SHA
    table=defaultdict(list)
    with gzip.open(archive,"rt") as f:
        for line in f:
            if not line.strip():
                continue
            x=line.split()
            if x[0]=="chain":
                assert x[4]=="+"
                old,new=x[2].removeprefix("chr"),x[7].removeprefix("chr")
                a,b,lim,orientation=int(x[5]),int(x[10]),int(x[8]),x[9]
                continue
            length=int(x[0])
            if old==new:
                table[old].append((a,a+length,b,lim,orientation))
            if len(x)>1:
                a+=length+int(x[1])
                b+=length+int(x[2])
    return table

def rc(s):
    return s.translate(str.maketrans("ACGT","TGCA"))[::-1]

def lift(folder,name,table):
    out=[]
    summary=Counter()
    for row in (folder/(name+".tsv")).read_text().splitlines()[1:]:
        case,chrom,pos,ref,alt=row.split("\t")
        # Use both insertion flanks. Convert 1-based closed MAF to 0-based half-open.
        left=int(pos)-1
        right=left+(2 if ref=="-" else len(ref))
        hits=[(a,b,lim,orient) for a,end,b,lim,orient in table[chrom] if a<=left and right<=end]
        if len(hits)!=1:
            summary["ambiguous_or_unmapped"]+=1
            continue
        a,b,lim,orient=hits[0]
        if orient=="+":
            target=b+(left-a)
        else:
            target=lim-(b+right-a)
            ref,alt=rc(ref),rc(alt)
        summary[orient]+=1
        out.append((case,chrom,target+1,ref,alt))
    print(name,dict(summary))
    write(name+"_hg19",folder,out)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archives",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--download",action="store_true")
    args=p.parse_args()
    table=blocks(args)
    for name in ["LAML","LAML_wxs"]:
        lift(args.out,name,table)
