"""Read the three printed APRT tables and recheck the Berger audit's summary files.
Python 3.10+, no external packages. Optional argument is the Berger results directory.
"""
import collections, csv, math, sys
from pathlib import Path

def save(name,header,rows):
    with open(name+".csv","w",newline="") as out:
        w=csv.writer(out)
        w.writerow(header.split())
        w.writerows(rows)

# Manual transcription of the single substitutions. Only the transitions
# of interest need flanks. The strings are the three central letters in the
# printed orientation. Repeated events are distinct mutants, even at one site.
# id(s) separated by comma / position / central three letters or '-' for other singles.
uv="""26 58 CCC
41 208 AGG
11 222 CCT
2,4,13,35,47 241 TCC
29 253 TCC
54 1299 AGA
39 1303 TCC
50 1309 GGA
27 1597 CCA
1 1642 GGA
18,32 1769 AGG
16 1770 GGA
36 1854 -
7 230 -
51 244 -
34,40,56 1351 -
52 1381 -
44 1644 -
33 1794 -"""
sp="""2,16,29,57,61,84,93 241 TCC
5 1324 CCC
13 1351 GGC
21 58 CCC
27 210 GGA
39 1309 GGA
55,75,94 222 CCT
59,66 253 TCC
60 1786 GCC
65 1384 CCA
68 1383 GCC
70 1303 TCC
100 59 CCC
17 1422 -
43 1591 -
48 1780 -
63 1573 -
104 1581 -"""

def context(t):
    assert t[1] in "CG"
    if t[1]=="G": t=t.translate(str.maketrans("ACGT","TGCA"))[::-1]
    assert t[1]=="C"
    return int(t[0] in "CT"),int(t[2] in "CT")

def fisher(x,n,y,m):
    # Two-sided fixed-margin probability ordering with exact integer weights.
    k=x+y
    weight=lambda i: math.comb(n,i)*math.comb(m,k-i)
    w=[weight(i) for i in range(max(0,k-m),min(k,n)+1)]
    assert sum(w)==math.comb(n+m,k)
    return sum(t for t in w if t<=weight(x))/sum(w)

comparisons=[]
def compare(label,a,b):
    x,n=a
    y,m=b
    comparisons.append([label,x,n,y,m,round(100*(x/n-y/m),6),round(fisher(x,n,y,m),9)])

def lab():
    # For non-single outcomes, include each mutant once. Tandems with
    # two transitions are counted separately from single substitutions.
    data=[]
    counts={}
    for study,events,doubles,other,total in [
        ("1987_UVC",uv,[10,49],[24,37,43,17,25,6],34),
        ("1988_spontaneous",sp,[],[20,69,86],30)]:
        singles={}
        for line in events.splitlines():
            ids,site,triplet=line.split()
            ct=int(triplet!="-")
            l,r=context(triplet) if ct else (0,0)
            for k in map(int,ids.split(",")):
                assert k not in singles
                data.append([study,k,site,ct,l if ct else "",r if ct else "",max(l,r)])
                singles[k]=(int(site),ct,l,r)
        assert len(singles)+len(doubles)+len(other)==len(set(singles)|set(doubles)|set(other))==total
        rows=list(singles.values())
        n=len(rows)
        ct=sum(v for p,v,l,r in rows)
        pair=sum(max(l,r) for p,v,l,r in rows)
        assert pair==ct
        counts[study]=[(pair,n),(pair,total),(pair,ct),
                       (sum(v for p,v,l,r in rows if p!=241),sum(p!=241 for p,v,l,r in rows)),
                       (len({p for p,v,l,r in rows if v}),len({p for p,v,l,r in rows})),
                       (len(doubles),total),
                       (sum(l for p,v,l,r in rows),ct),(sum(l for p,v,l,r in rows),n),
                       (sum(l*r for p,v,l,r in rows),ct)]
    save("aprt","series mutant position transition left_pyrimidine right_pyrimidine transition_at_pair",data)
    u,s=counts.values()
    assert u[0]==(17,26) and s[0]==(22,27)
    for name,a,b in zip(["singles","all_mutants_single_change_only","given_transition","singles_drop241","unique_single_sites","CC_TT_per_mutant","left_given_transition","left_given_single","both_given_transition"],u,s):
        compare(name,a,b)
    save("frequency","per_million_background per_million_UVC difference ratio survival_relative",[[1.7,75,73.3,round(75/1.7,6),0.81]])
    # 1995 Table 1, read across rows. CC to TT is a subset of tandem.
    cols=["background","pooled_UVC","UVB","UVA","simulated_sun"]
    lines=[[22,33,49,12,13],[9,4,0,5,1],[11,0,1,2,0],[9,5,1,5,0],[2,3,2,1,2],[2,3,7,20,9],
           [0,6,5,6,11],[1,4,6,2,0],[0,3,4,3,9],[1,0,0,0,0],[18,0,0,0,0],[6,1,2,1,0],[5,0,1,0,0],[86,59,74,54,36]]
    summary=[]
    for name,row in zip(cols,zip(*lines)):
        n=sum(row[:6])
        double=row[8]
        total=row[-1]
        assert sum(row[:-1])-double==total and double<=row[6]
        summary.append([name,row[0],n,double,total,round(row[0]/n,6),round(row[0]/total,6),round(double/total,6)])
    save("light","group transitions singles CC_TT total transition_per_single transition_per_total double_per_total",summary)
    compare("1987_vs_1995_history",u[0],tuple(summary[0][1:3]))

def berger(path):
    def read(name):
        with open(path/(name+".csv"),encoding="utf8",newline="") as f: return list(csv.DictReader(f))
    samples={r["gene"]:r["sample"] for r in read("pileup")}
    rows=read("reference")
    assert len(samples)==len(rows)==27
    sums=[]
    detail=[]
    for group in ["all"]+sorted(set(samples.values())):
        subset=[r for r in rows if group=="all" or samples[r["gene"]]==group]
        n=len(subset)
        changes=collections.Counter(r["exchange"] for r in subset)
        a,b=changes["CT"],changes["GA"]
        num=left=right=cpg=0
        for r in subset:
            if r["exchange"] not in ("CT","GA"): continue
            t=r["hg18_trinucleotide"]
            assert t[1]==r["exchange"][0]
            x,y=context(t)
            assert max(x,y)==int(r["dipyrimidine"])
            if group=="all": detail.append([samples[r["gene"]],r["gene"],r["exchange"],x,y,max(x,y)])
            left+=x
            right+=y
            num+=max(x,y)
            cpg+=int(t[1:]=="CG" if t[1]=="C" else t[:2]=="CG")
        sums.append([group,n,a,b,a+b,num,left,right,cpg])
    save("berger_flanks","sample gene exchange left right either",detail)
    save("berger","group singles CT GA transitions at_pair left right CpG",sums)
    assert sums[0][1:6]==[27,13,10,23,21] and sums[0][6:]==[17,18,2]
    g,=[s for s in read("spectrum") if s["validation_class"]=="valid - germline"]
    n,ct,pair=map(int,[g["sites"],g["CT_or_GA"],g["dipyrimidine"]])
    compare("Berger_all_somatic_vs_inherited",(21,27),(pair,n))
    compare("Berger_conditional_somatic_vs_inherited",(21,23),(pair,ct))

if __name__=="__main__":
    lab()
    if len(sys.argv)>1: berger(Path(sys.argv[1]))
    save("contrasts","contrast x n y m difference_percentage_points fisher_two_sided",comparisons)
    print(*comparisons,sep="\n")
