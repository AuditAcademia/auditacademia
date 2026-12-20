"""Read public sample labels and series membership only."""
import sys,gzip,csv
from pathlib import Path
root=Path(sys.argv[1])
data={}
for series in ("17593","17349","17359","20156"):
    with gzip.open(root/(series+".soft.gz"),"rb")as stream:
        h=""
        votes={}
        for line in stream:
            if line.startswith(b"^SAMPLE = "):
                h=line.split(b" = ")[1].strip().decode()
            elif h and line.startswith(b"!Sample_title = "):
                votes[h]=line.decode().strip().split(" = ")[1]
        data[series]=votes
        print(series,len(votes),list(votes.values())[:4],list(votes.values())[-2:],flush=True)
with open("inventory.csv","w",newline="",encoding="utf8")as fout:
    w=csv.writer(fout);w.writerow(["accession","series","label"])
    for s in ["17349","17359","20156"]:
        for h,v in data[s].items():
            assert v==data["17593"][h]
            w.writerow([h,"GSE"+s,v])
assert sum(len(data[s])for s in data if s!="17593")==len(data["17593"])==41
