"""Count nonduplicate RNA read bases at the published sites. Python 3.10+, xlrd.
No read names or individual read sequences are exported. BAM is 0-based.
"""
import collections,struct,gzip,sys,csv,xlrd,bisect
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

def scan(args):
    path,sites=args
    def number():return u(g.read(4))[0]
    u=struct.Struct("<i").unpack
    head=struct.Struct("<iiBBxxHHI").unpack_from
    counts=collections.defaultdict(collections.Counter)
    with gzip.open(path,"rb")as g:
        assert g.read(4)==b"BAM\1"
        assert b"AS:HG18" in g.read(number()).upper()
        chroms=[]
        for _ in range(number()):
            chroms.append(g.read(number()).rstrip(b"\0").decode())
            g.read(4)
        targets={i:sorted(set(p for ch,p in sites if ch==chrname))for i,chrname in enumerate(chroms)}
        while buf:=g.read(4):
            b=g.read(u(buf)[0])
            c,x,n,mq,nops,fl,size=head(b)
            if fl&0xf04 or not mq or not targets.get(c):continue
            idx=bisect.bisect_left(targets[c],x)
            if idx==len(targets[c]):continue
            first=targets[c][idx]
            if nops==1 and x+size<=first and b[32+n]&15 in (0,7,8):continue
            y=0
            seq=32+n+4*nops
            for op in struct.unpack_from("<%dI"%nops,b,32+n):
                z=op>>4
                k=op&15
                if k in (0,7,8):
                    while idx<len(targets[c]) and targets[c][idx]<x+z:
                        pos=targets[c][idx]
                        idx+=1
                        if pos<x:continue
                        off=y+pos-x
                        assert 0<=off<size
                        base="=ACMGRSVTWYHKDBN"[(b[seq+off//2]>>(0 if off%2 else 4))&15]
                        counts[(chroms[c],pos)][base]+=1
                if k in (0,1,4,7,8):y+=z
                if k in (0,2,3,7,8):x+=z
    return counts

if __name__=="__main__":
    w=xlrd.open_workbook(sys.argv[1],logfile=open(__import__('os').devnull,'w')).sheet_by_index(0)
    tab={line.split()[0]:line.split()[1:]for line in Path("table3.txt").read_text().splitlines()}
    sites=collections.defaultdict(list)
    facts=[]
    for i in range(1,w.nrows):
        s,c,p,g,t,a,v=w.row_values(i)
        if v!="valid - somatic":continue
        pos,ex,protein,chrom=tab[g]
        assert int(pos)+1==p
        check=[(c,int(p)-1),("chr"+chrom,int(pos)-1),("chr"+chrom,int(pos))]
        sites[s].extend(check)
        facts.append((s,g,i+1,chrom,pos,protein,c,int(p),a,ex,check))
    jobs=[(next(Path("bam").glob("*_"+s+".*.bam")),v)for s,v in sites.items()]
    with ProcessPoolExecutor(2)as pool:
        d=dict(zip(sites,pool.map(scan,jobs)))
    with open("pileup.csv","w",newline="")as f:
        out=csv.writer(f)
        out.writerow(["sample","gene","S5_row","T3_chr","T3_position","T3_protein","S5_chr","S5_position","S5_protein","change"]+[label+"_"+h for label in ("S5_one_based","T3_one_based","T3_zero_based")for h in ("ref","alt","total")])
        for s,g,i,ch,pos,prot,c,p,a,ex,check in facts:
            vec=[]
            for coord in check:
                x=d[s][coord]
                vec.extend([x[ex[0]],x[ex[1]],sum(x.values())])
            out.writerow([s,g,i,ch,pos,prot,c,p,a,ex]+vec)
            print(g,vec)
