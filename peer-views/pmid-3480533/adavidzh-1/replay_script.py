"""Count spectra in the already published human exome rows. No signature fitting.
Arguments: Supplementary Table 1, Supplementary Table 3, hg19.2bit.
"""
import openpyxl,collections,csv,sys,struct,statistics
from pathlib import Path

# Two-bit reference reader. Coordinates to lookup are zero-based.
def readgenome(f):
    order=">"if f.read(4)==b"\x1aA'C"else "<"
    f.seek(0)
    num=lambda:struct.unpack(order+"I",f.read(4))[0]
    assert num()==0x1a412743 and num()==0
    size=num();num()
    index={}
    for _ in range(size):
        name=f.read(f.read(1)[0]).decode();index[name]=num()
    offsets={}
    for name,start in index.items():
        f.seek(start)
        size=num()
        n=num()
        a=struct.unpack(order+str(n)+"I",f.read(4*n))
        b=struct.unpack(order+str(n)+"I",f.read(4*n))
        f.seek(num()*8+4,1)
        offsets[name]=(f.tell(),a,b,size)
    def lookup(ch,p):
        pos,a,b,size=offsets[ch]
        import bisect
        assert 0<=p<size
        j=bisect.bisect_right(a,p)-1
        if j>=0 and p<a[j]+b[j]:return "N"
        f.seek(pos+p//4)
        return "TCAG"[(f.read(1)[0]>>(6-2*(p%4)))&3]
    return lookup

def load(t,name):
    return openpyxl.load_workbook(t,read_only=True,data_only=True)[name]
def counts(rows):
    d=collections.Counter(r[1]for r in rows)
    return [len(rows),d['snp']+d['ct']+d['pair'],d['ct']+d['pair'],d['pair'],d['double'],sum(r[3] for r in rows)]
def body():
    cell={}
    for row in load(sys.argv[1],"Single clones").iter_rows(min_row=3,values_only=True):
        if row[1]:site=row[1].split(" (")[0]
        if not row[3]:continue
        key=row[3].strip()
        assert key not in cell
        cell[key]=(key.split("_")[0],site,row[4].strip().lower(),row[5].strip().lower())
    events=collections.defaultdict(list)
    with open(sys.argv[3],'rb') as f:
        get=readgenome(f)
        sheet=load(sys.argv[2],"Exome")
        hdr=next(sheet.iter_rows(max_row=1,values_only=True))
        assert hdr[5:8]==("TYPE","REF","ALT") and hdr[25]=="CALL"and hdr[27]=="SAMPLE"
        for r in sheet.iter_rows(min_row=2,values_only=True):
            s=r[27].strip()
            donor,site,kind,mod=cell[s]
            if kind!="melanocyte"or mod!="no":continue
            if donor not in ("D04","D07"): continue
            ch="chr"+str(r[1]).removeprefix("chr")
            x,typ,old,new=int(r[2])-1,r[5],r[6],r[7]
            flag="other"
            left=0
            if typ=="SNP":
                assert get(ch,x)==old, (s,ch,x+1,old,get(ch,x))
                flag="snp"
                if (old,new) in [("C","T"),("G","A")]:
                    allowed="CT" if old=="C"else "GA"
                    left=int(get(ch,x-1 if old=="C" else x+1) in allowed)
                    flag="pair" if any(get(ch,x+j) in allowed for j in [-1,1]) else "ct"
            if typ=="DNP"and (old,new)in [("CC","TT"),("GG","AA")]:
                assert get(ch,x)+get(ch,x+1)==old
                flag="double"
            events[s].append(((ch,x,old,new),flag,r[25],left))
    def group(s):
        donor,site,_,_=cell[s]
        return donor, "sole" if site=="Foot sole"else "other"
    result=[]
    per=[];validated=[]
    for donor,g in sorted(set(map(group,events))):
        keys=[key for key in events if group(key)==(donor,g)]
        for mode in ["all","validated","unique","omit_buttock"]:
            current=[];cs=[]
            for key in keys:
                if mode=="omit_buttock" and cell[key][1]=="Right Buttock":continue
                rows=[r for r in events[key]if mode!="validated" or r[2]=="Validated"]
                current.extend(rows)
                cs.append(counts(rows))
                if mode=="validated":validated.append([donor,cell[key][1],key]+counts(rows))
                if mode=="all":per.append([donor,cell[key][1],key]+counts(rows))
            if mode=="unique":
                current=list({t[0]:t for t in current}.values())
            n,sn,ct,pair,db,left=counts(current)
            result.append([donor,g,mode,len(cs),n,sn,ct,pair,db,left,round(pair/sn,6)if sn else "",round(db/n,6)if n else "",round(statistics.median(z[3]/z[1]for z in cs if z[1]),6)if mode!="unique" else ""])
    for file,h,r in [("checked_clones","donor site published_clone rows SNP CT_or_GA CT_at_pair CC_TT left_CT",sorted(validated)),("donors","donor site restriction clones rows SNP CT_or_GA CT_at_pair CC_TT left_CT pair_over_SNP CC_TT_over_rows median_clone_pair_over_SNP",result),("clones","donor site published_clone rows SNP CT_or_GA CT_at_pair CC_TT left_CT",sorted(per))]:
        with open(file+".csv","w",newline="")as f:
            w=csv.writer(f);w.writerow(h.split());w.writerows(r)
    print(*[row for row in result if row[2]in ("all","validated")],sep="\n")
if __name__=="__main__":body()
