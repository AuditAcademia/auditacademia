"""Offline audit of the Scott discovery arrays. See ARRAY_METHODS.md."""
from collections import defaultdict, Counter
from datetime import datetime
from itertools import product
from pathlib import Path
from statistics import mean, median
from bisect import bisect_left,bisect_right
import csv,gzip,hashlib,math,re,struct,sys,tarfile

src,out=map(Path,sys.argv[1:3])
out.mkdir(exist_ok=True,parents=True)
focus={54:'ACP5',6624:'FSCN1',3198:'HOXA1',3297:'HSF1',10403:'NDC80',11326:'VSIG4'}
def checked(name,root=src):
    f=root/name
    print(hashlib.sha256(f.read_bytes()).hexdigest(),name)
    return f
def save(name,rows):
    with (out/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:w.writerow({k:round(v,8) if type(v) is float else v for k,v in row.items()})
def summary(v):
    return [round(fn(v),5) for fn in (min,median,max)]
def groups(v):
    return [summary(v[:4]),summary(v[4:10]),summary(v[10:])]
with gzip.open(checked('matrix.gz'),'rt') as f:
    for r in csv.reader(f,delimiter='\t'):
        if not r:continue
        if r[0]=='!Sample_title':names=[s.split()[-1] for s in r[1:]]
        if r[0]=='ID_REF':ids=r[1:];break
    X={r[0]:tuple(map(float,r[1:])) for r in csv.reader(f,delimiter='\t') if len(r)==17}
assert ids==['GSM'+str(i)for i in range(720426,720442)]
assert names==[g+str(i+1)for g,n in [('Cnt',4),('cMet',6),('ras',6)] for i in range(n)],names
assert len(X)==22690
M,H=tuple(range(4,10)),tuple(range(10,16))
controls={t:[p for p in X if p.startswith('AFFX-') and t.lower() in p.lower()] for t in ['BioB','BioC','BioD','Cre']}
assert list(map(len,controls.values()))==[6,4,4,4]
def combine(ps,fn=median):
    return [fn(x) for x in zip(*(X[p] for p in sorted(ps)))]
signals={t:combine(ps,mean) for t,ps in controls.items()}
for tag in ['b-ActinMur/M12481','GapdhMur/M32599']:
    a,b=[X['AFFX-'+tag+'_'+side+'_at'] for side in ['3','5']]
    signals[tag.split('/')[0]]=[2**(x-y) for x,y in zip(a,b)]
for k,v in signals.items():print('matrix',k,groups(v))
print('BioB',[(p,round(mean(X[p][4:10])-mean(X[p][10:]),4),min(X[p][4:10])>max(X[p][10:]))for p in controls['BioB']])
# A shared rank distribution across the 12 tumors, averaging ties at each rank.
cols=[sorted(row[i] for row in X.values()) for i in M+H]
ref=[mean(line) for line in zip(*cols)]
def qnorm(p):
    return [mean(ref[bisect_left(col,x):bisect_right(col,x)])for x,col in zip(X[p][4:],cols)]
bio_q=[mean(q) for q in zip(*(qnorm(p) for p in controls['BioB']))]
print('Quantile BioB',summary(bio_q[:6]),summary(bio_q[6:]))
genes,symbols=defaultdict(set),defaultdict(set)
with checked('platform.txt').open(encoding='utf8') as f:
    for line in f:
        if line.startswith('ID\t'):fields=line.rstrip().split('\t');break
    col=fields.index('ENTREZ_GENE_ID');cs=fields.index('Gene Symbol')
    for line in f:
        r=line.rstrip('\r\n').split('\t')
        if len(r)>col and r[0] in X and r[col].isdigit():
            genes[int(r[col])].add(r[0]);symbols[r[cs]].add(r[0])
def mapping(file):
    keys=defaultdict(set);link=defaultdict(set)
    with checked(file).open(encoding='utf8') as f:
        for line in f:
            r=line.split('\t')
            group,taxon,entrez=(r[0],r[2],r[4]) if file=='mgi.txt' else r[:3]
            if entrez.isdigit():
                if taxon=='9606': keys[int(entrez)].add(group)
                if taxon=='10090': link[group].add(int(entrez))
    return {h:set().union(*(link[k] for k in v)) for h,v in keys.items()}
markers='Xist Ddx3y Eif2s3y Kdm5d Uty Hgf Krt6a Krt16 Ptprc Adgre1 Cd68 Csf1r Aif1 Lyz2 Itgam Mrc1 Cd163 Tyrobp C1qa Pecam1 Vwf Dct Tyr Mitf Pmel Sox10'.split()
marks={s:combine(symbols[s]) for s in markers if symbols[s]}
for s,v in marks.items():
    signals[s]=v
    print(s,len(symbols[s]),round(mean(v[4:10])-mean(v[10:]),3))
yhi=[i for i in range(16) if median(marks[s][i] for s in markers[1:4])>marks['Xist'][i]]
print('Y marker above Xist', [ids[i] for i in yhi])
save('array_signals.csv',[dict(accession=ids[i],sample=names[i],**{s:v[i] for s,v in signals.items()})for i in range(16)])
with checked('s2_ids.csv',Path(__file__).resolve().parent).open() as f:
    s2=[(int(r['row']),int(r['entrez'])) for r in csv.DictReader(f)]
assert len(s2)==295 and len(set(x[1] for x in s2))==295
def fold(p,a=M,b=H,method='geometric'):
    v=X[p]
    def avg(ind):
        u=[v[i] for i in ind]
        if method=='linear':return math.log2(sum(2**x for x in u)/len(u))
        return median(u) if method=='median' else sum(u)/len(u)
    return 2**(avg(a)-avg(b))
def minus(group,j):
    return [i for i in group if i!=j]
def audit(source):
    ortho=mapping(source);rows=[];probes=[];omits=[];ranges=[0]*4;changed=0
    b,c=[signals[k][4:] for k in ('BioB','BioC')]
    for row,h in s2:
        mouse=sorted(g for g in ortho.get(h,[]) if genes[g])
        ps=sorted(set().union(*(genes[g] for g in mouse)))
        if not ps:continue
        def best(a=M,b=H,method='geometric'):
            return max(fold(p,a,b,method) for p in ps)
        v=[median(col)for col in zip(*(combine(genes[g]) for g in mouse))]
        level=mean(v[4:])
        ranges[0]+=min(b)<=level<=max(c)
        ranges[1]+=any(min(band)<=level<=max(band)for z in (b,c)for band in (z[:6],z[6:]))
        ranges[2]+=mean(b)<=level<=mean(c)
        ranges[3]+=sum(lo<=value<=hi for lo,value,hi in zip(b,v[4:],c))>=6
        record={'row':row,'human_entrez':h,'label':focus.get(h,''),'mouse_ids':' '.join(map(str,mouse)),'probes':len(ps)}
        for method in ('geometric','linear'):
            values=[best(minus(M,j),minus(H,j),method) for j in M+H]
            record[method]=best(method=method)
            record[method+'_minimum']=min(values)
            record[method+'_below']=sum(x<2 for x in values)
            if method=='geometric':record.update(zip(names[4:],values))
        record['median_fold']=best(method='median')
        record['without_y_high']=best(b=[i for i in H if i not in yhi])
        changed+=(record['geometric']>1)!=(record['without_y_high']>1)
        rows.append(record)
        if h in focus:
            pairs=[best(minus(M,i),minus(H,j))for i,j in product(M,H)]
            print(focus[h],len(ps),'full/min/median/balanced min/below',*[round(x,5) for x in [record['geometric'],record['geometric_minimum'],record['median_fold'],min(pairs)]],sum(x<2 for x in pairs))
            for p in ps:
                probes.append(dict(gene=focus[h],probe=p,fold=fold(p),median_fold=fold(p,method='median'),without_ras4=fold(p,b=minus(H,13)),low_tumor=min(X[p][4:]),high_tumor=max(X[p][4:])))
            for i,j in product(M,H):
                omits.append(dict(gene=focus[h],omit_met=names[i],omit_ras=names[j],fold=best(minus(M,i),minus(H,j))))
    print(source,'mapped',len(rows),'intensity overlap',ranges,'direction changes',changed)
    for method in ['geometric','linear']:
        passed=[r for r in rows if r[method]>=2]
        print(method,len(passed),sum(r[method+'_below']==0 for r in passed))
    print('omitted, drop, new',[(j,sum(r[j]<2<=r['geometric'] for r in rows),sum(r[j]>=2>r['geometric'] for r in rows)) for j in names[4:]])
    label=source.split('.')[0]
    save(label+'_candidates.csv',rows);save(label+'_probes.csv',probes);save(label+'_balanced.csv',omits)
audit('mgi.txt')
audit('homo.txt')

def chipmap():
    # Read only the integer matrices in this pinned RDX2 data object.
    # Never deserialize an environment or run any R code from the package.
    with tarfile.open(checked('cdf.tar.gz')) as arc:
        data=gzip.decompress(arc.extractfile('mouse430a2cdf/data/mouse430a2cdf.rda').read())
    assert data.startswith(b'RDX2\nX\n')
    rx=rb'\x00\x04\x00\x09\x00\x00\x00(.)([\x20-\x7e]{3,110}?)\x00\x00\x02\x0d(....)'
    pairs={}
    for match in re.finditer(rx,data,re.S):
        key=match[2].decode()
        n=int.from_bytes(match[3],'big')
        assert len(key)==match[1][0] and 16<=n<=42 and n%2==0
        cell=[i-1 for i in struct.unpack_from('>'+str(n)+'I',data,match.end())]
        pairs[key]=cell[:n//2],cell[n//2:]
    assert set(pairs)==set(X)
    return pairs

def rawdata():
    cdf=chipmap()
    positions=sorted(set(i for pm,mm in cdf.values() for i in pm+mm))
    print('Distinct expression cells',len(positions))
    slope_sets=[pm for p,(pm,mm) in cdf.items() if len(pm)==11 and not p.startswith('AFFX-')]
    print('11-pair sets',len(slope_sets))
    zones=[[] for _ in range(16)]
    for i in positions:zones[(i%732)//183+4*((i//732)//184)].append(i)
    # Pre-average normalized inverse distance weights by zone. This gives
    # exactly the same global mean as smoothing at each included cell.
    weights=[0.]*16
    centers=[((k%4+.5)*183,(k//4+.5)*184)for k in range(16)]
    for i in positions:
        y,x=divmod(i,732)
        w=[1/((x-u)**2+(y-v)**2+100)for u,v in centers]
        ws=sum(w)
        for k in range(16):weights[k]+=w[k]/ws/len(positions)
    rows=[];slopes=[];bright=None;stamps=[];configs=set()
    with tarfile.open(checked("raw.tar")) as arc:
        for idx,gsm in enumerate(ids):
            with gzip.open(arc.extractfile(gsm+'.CEL.gz')) as f:
                header=f.read().split(b'CellHeader=X\tY\tMEAN\tSTDV\tNPIXELS\r\n',1)
            d=re.search(rb'(\d\d/\d\d/\d\d \d\d:\d\d:\d\d) (\d+)',header[0])
            stamps.append(datetime.strptime(d[1].decode(),'%m/%d/%y %H:%M:%S'))
            configs.add(header[0].split(b'AlgorithmParameters=')[-1])
            record=dict(id=gsm,sample=names[idx],scan=stamps[-1].isoformat(),instrument=d[2].decode())
            F=[0.0]*(732**2); noise=F.copy()
            for line in header[1].splitlines()[:len(F)]:
                x,y,m,sd,n=line.split()
                k=int(x)+732*int(y)
                F[k]=float(m)
                noise[k]=float(sd)/math.sqrt(int(n))
            record['chip_median']=median(F)
            for t,ps in controls.items():record[t]=median(median(F[i] for i in cdf[p][0])for p in ps)
            for p in ['1416516_at','1416515_at','1431609_a_at']:
                pm,mm=cdf[p]
                record[p+'_pm']=median(F[i] for i in pm)
                record[p+'_pm_minus_mm']=median(F[i]-F[j] for i,j in zip(pm,mm))
            lo=hi=point=bg=0.
            for weight,zone in zip(weights,zones):
                cells=sorted(zone,key=F.__getitem__)
                k=int(.02*len(cells))
                bg+=weight*sum(F[i] for i in cells[:k])/k
                n=669
                cut=F[cells[n-1]]
                i=bisect_left(cells,cut,key=F.__getitem__)
                j=bisect_right(cells,cut,key=F.__getitem__)
                fixed=sum(noise[c] for c in cells[:i])
                tied=sorted(noise[c] for c in cells[i:j])
                lo+=(fixed+sum(tied[:n-i]))/(n*16)
                hi+=(fixed+sum(tied[-(n-i):]))/(n*16)
                point+=sum(noise[c] for c in cells[:n])/(n*16)
            record.update(background=bg,noise=point,noise_low=lo,noise_high=hi)
            record['relative_BioB']=(record['BioB']-bg)/(record['Cre']-bg)
            record['relative_BioC']=(record['BioC']-bg)/(record['Cre']-bg)
            slope=[sum((j-5)*math.log2(F[i])for j,i in enumerate(pm))/110 for pm in slope_sets]
            record['position_slope']=mean(slope)
            rows.append(record)
            print('Read',gsm,record['scan'],flush=True)
    print('Distinct extraction settings',len(configs),'gap in calendar days',(stamps[10].date()-stamps[4].date()).days)
    for key in list(rows[0])[4:]:print('raw',key,groups([r[key]for r in rows]))
    save('chip_audit.csv',rows)
if '--chips' in sys.argv:rawdata()
