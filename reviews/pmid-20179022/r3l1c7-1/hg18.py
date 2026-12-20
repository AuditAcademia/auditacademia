from pathlib import Path
import requests,struct,hashlib,sys
p=Path("raw/hg18.2bit")
url="https://hgdownload.soe.ucsc.edu/goldenPath/hg18/bigZips/hg18.2bit"
if not p.exists():
    with requests.get(url,stream=True,timeout=120)as r:
        r.raise_for_status()
        with p.with_suffix(".part").open("wb")as f:
            for block in r.iter_content(1024**2):f.write(block)
    p.with_suffix(".part").rename(p)
h=hashlib.sha256()
with p.open("rb")as f:
    for block in iter(lambda:f.read(2**20),b""):h.update(block)
print(h.hexdigest(),p.stat().st_size)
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
if __name__=="__main__":
    with p.open("rb")as f:
        get=readgenome(f)
        for c,pos in [("chr9",134129889),("chr8",134129889),("chr1",2486257)]:print(c,pos,"".join(get(c,pos+j)for j in range(-4,3)))
