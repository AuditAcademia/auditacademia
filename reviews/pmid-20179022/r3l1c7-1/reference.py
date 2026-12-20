"""Recover hg18 contexts at published coordinates (UCSC Genome Browser API)."""
from pathlib import Path
import requests, csv, time
from collections import Counter
D=Path("raw");D.mkdir(exist_ok=True)
with open("reference.csv","w",newline="")as f:
    out=csv.writer(f);out.writerow(["gene","chrom","S5_position","hg18_trinucleotide","table_position_base","exchange","dipyrimidine","CpG"])
    for line in Path('table3.txt').read_text().splitlines():
        gene,p,change,protein,chrnum=line.split()
        chrnum="9" if gene=="SETX" else chrnum
        path=D/(gene+".json")
        if not path.exists():
            u="https://api.genome.ucsc.edu/getData/sequence?genome=hg18;chrom=chr"+chrnum+";start="+str(int(p)-1)+";end="+str(int(p)+2)
            for j in range(3):
                r=requests.get(u,timeout=35)
                if r.ok:break
                time.sleep(2)
            r.raise_for_status()
            path.write_bytes(r.content)
            time.sleep(.25)
        import json
        trip=json.loads(path.read_bytes())["dna"].upper()
        assert len(trip)==3
        pyr="CT"if change=="CT"else "AG"
        out.writerow([gene,chrnum,int(p)+1,trip,trip[0],change,int(any(t in pyr for t in (trip[0],trip[2])))if change in ("CT","GA")else "",int("CG"in trip)if change in ("CT","GA")else ""])
        print(gene,change,trip,flush=True)
