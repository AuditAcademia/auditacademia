"""Independent supporting evidence only. Count bases at the published sites within the indicated culture, after removing marked duplicates and zero quality mappings. No base quality cut. Do not call variants."""
from pathlib import Path
import sys, csv, xlrd, os,json
from concurrent.futures import ProcessPoolExecutor
from pileup import scan

def count(item):
    f,s,sites=item
    out=Path("bam")/(f.name+".counts")
    if out.exists():return
    vals=scan((f,sites))
    out.write_text(json.dumps([dict(vals[p])for p in sites]))
    print(f.name, len(sites),sum(1 for key in sites if sum(vals[key].values())>0),flush=True)
if __name__=="__main__":
    t=xlrd.open_workbook(sys.argv[1],logfile=open(os.devnull,'w')).sheet_by_index(0)
    labels=[r[0]for r in [t.row_values(i)for i in range(1,t.nrows)]]
    jobs=[]
    for f in sorted(Path('bam').glob('GSM*.bam')):
        code=f.name.split('_')[1].split('.')[0].split('rep')[0].upper()
        if code.startswith("K-"):continue
        match=next(label for label in labels if label.upper().replace(' ','')==code)
        sites=[(t.cell_value(i,1),int(t.cell_value(i,2))-1)for i in range(1,t.nrows)if labels[i-1]==match]
        jobs.append((f,match,sites))
    assert len(jobs)==12
    with ProcessPoolExecutor(3)as pool:list(pool.map(count,jobs))
    from hg18 import p,readgenome
    from collections import Counter
    with p.open("rb")as f,open("lanes.csv","w",newline="")as h:
        get=readgenome(f)
        fp=csv.writer(h)
        fp.writerow(["sample","library","S5_calls","RNA_depth_ge1","RNA_depth_ge5","nonref_ge1","nonref_ge2","nonref_ge3","nonref_ge5","CT_GA_ge2","pyrimidine_neighbor_among_CT_GA_ge2","CpG_among_CT_GA_ge2"])
        def run(s,id,sites,vals):
            data=Counter()
            for (c,pos),row in zip(sites,vals):
                b=get(c,pos)
                assert b in "ACGT"
                depth=sum(row.values())
                a=max("ACGT".replace(b,""),key=lambda a:row.get(a,0))
                k=row.get(a,0)
                for n in (1,5):data["dp"+str(n)]+=int(depth>=n)
                for n in (1,2,3,5):data["n"+str(n)]+=int(k>=n)
                if k>=2 and b+a in ("CT","GA")and sum(row.get(base,0)==k for base in "ACGT"if base!=b)==1:
                    trip=get(c,pos-1)+b+get(c,pos+1)
                    data["target"]+=1
                    chars="CT" if b=="C"else "GA"
                    data["neighbor"]+=int(trip[0]in chars or trip[2]in chars)
                    data["cg"]+=int("CG"in trip)
            fp.writerow([s,id,len(sites)]+[data[key]for key in ("dp1","dp5","n1","n2","n3","n5","target","neighbor","cg")])
        me=[]
        for path,s,sites in jobs:
            d=json.loads((Path('bam')/(path.name+".counts")).read_text())
            run(s,path.name.split("_")[0],sites,d)
            if s=="MeWo":me.append(d);ms=sites
        combined=[sum((Counter(d)for d in x),Counter())for x in zip(*me)]
        run("MeWo","3 lanes combined",ms,combined)
        res=Counter()
        groups=Counter()
        for (c,pos),three,allreads in zip(ms,zip(*me),combined):
            ref=get(c,pos)
            a=max("ACGT".replace(ref,""),key=lambda base:allreads.get(base,0))
            assert sum(allreads[z]==allreads[a]for z in "ACGT"if z!=ref)==1
            for n in [1,2,3,5]:
                res[n]+=int(all(r.get(a,0)>=n for r in three))
            groups[ref+a]+=1
        print("Same nonreference base on all three lanes",res)
        with open("repeat.csv","w",newline="")as o:
            w=csv.writer(o);w.writerow(["minimum_per_lane","same_alternate_on_3_lanes","sites"])
            w.writerows([[i,res[i],len(ms)]for i in sorted(res)])
        with open("spectrum.csv","w",newline="")as o:
            w=csv.writer(o);w.writerow(["validation_class","sites","CT_or_GA","dipyrimidine","CpG","ambiguous_max"])
            for label in ["valid - somatic","valid - germline","valid - ?","bad assay","failed to validate","MeWo pooled"]:
                total=target=neighbor=cpg=ties=0
                for path,s,sites in jobs:
                    if label=="MeWo pooled":
                        if s!="MeWo":continue
                        vals=combined
                    else:
                        if s not in ["M970109","M000921"]:continue
                        vals=json.loads((Path('bam')/(path.name+".counts")).read_text())
                    tags=[t.cell_value(i,6)for i in range(1,t.nrows)if t.cell_value(i,0)==s]
                    for (c,pos),row,tag in zip(sites,vals,tags):
                        if tag!=label and label!="MeWo pooled":continue
                        total+=1
                        ref=get(c,pos)
                        alt=max("ACGT".replace(ref,""),key=lambda b:row.get(b,0))
                        if sum(row.get(z,0)==row.get(alt,0)for z in "ACGT"if z!=ref)!=1:
                            ties+=1
                            continue
                        if ref+alt in ("CT","GA"):
                            target+=1
                            trip=get(c,pos-1)+ref+get(c,pos+1)
                            chars="CT"if ref=="C"else "GA"
                            neighbor+=int(trip[0]in chars or trip[-1]in chars)
                            cpg+=int("CG"in trip)
                    if label=="MeWo pooled":break
                w.writerow([label,total,target,neighbor,cpg,ties])
