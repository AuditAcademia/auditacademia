"""Read S3 wide boundaries. Coordinates are 1-based, closed. No study programs used."""
import argparse, csv, gzip, hashlib, io, json, re, statistics
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
import openpyxl
from openpyxl.utils import get_column_letter

def csvout(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def arms(file):
    # UCSC hg19 database/cytoBand.txt.gz, zero-based half-open.
    raw=gzip.decompress(file.read_bytes())
    d=defaultdict(dict)
    for line in raw.decode().splitlines():
        chrom,lo,hi,band,stain=line.split()
        if chrom=='chrY':
            continue
        if band.startswith('p'):
            d[chrom]['split']=int(hi)
        d[chrom]['length']=int(hi)
    assert len(d)==23
    return d,hashlib.sha256(raw).hexdigest()

def read_peaks(file,arm):
    wb=openpyxl.load_workbook(io.BytesIO(file.read_bytes()), read_only=True, data_only=True)
    pooled=[]; single=[]
    for sheet in wb:
        a=re.fullmatch(r'(amp|del)_genes\.(?:All_cancer|annotated\.([A-Z]+)\.txt)',sheet.title)
        if not a:
            continue
        direction,lineage=a.groups()
        row=next(sheet.iter_rows(min_row=4,max_row=4,values_only=True))
        for i,span in enumerate(row[1:],2):
            if span is None:
                continue
            chrom,start,end=re.fullmatch(r'(chr[\dX]+):(\d+)-(\d+)',span).groups()
            start,end=int(start),int(end)
            mid,size=arm[chrom]['split'],arm[chrom]['length']
            assert 1<=start<=end<=size
            w=end-start+1
            side='p' if end<=mid else ('q' if start>mid else 'cross')
            item=dict(cell=sheet.title+'!'+get_column_letter(i)+'4',lineage=lineage or 'pooled',
                      sense=direction,chrom=chrom,start=start,end=end,width=w,arm=side,
                      overlong=int(w>max(mid,size-mid)),whole=int(w==size))
            (single if lineage else pooled).append(item)
    assert len(single)==770 and len(pooled)==140
    return single,pooled

def groups(items):
    g=defaultdict(list)
    for x in items:
        g[x['chrom'],x['sense']].append(x)
    return g

def fraction(a,b):
    intersection=max(0,min(a['end'],b['end'])-max(a['start'],b['start'])+1)
    return intersection/max(a['width'],b['width'])

def count_peaks(items,ref=None):
    gg=groups(ref if ref is not None else items)
    rows=[]
    for a in items:
        f=[(fraction(a,b),b['whole']) for b in gg[a['chrom'],a['sense']] if a['lineage']!=b['lineage']]
        rows.append((max((r for r,_ in f),default=0),max((r for r,w in f if not w),default=0)))
    return rows

def cluster(items):
    # Greedy earliest end gives a minimum hitting set on a line.
    n=m=0
    for g in groups(items).values():
        last=0
        for r in sorted(g,key=lambda a:a['end']):
            if r['start']>last:
                last=r['end']
                n+=1
            r['point']=last
        last=0
        for r in sorted(g,key=lambda a:a['start']):
            if r['start']>last:
                m+=1
            last=max(last,r['end'])
            r['chain']=m
    return dict(unmatched=len(items),points=n,chains=m)

def observations(items,pooled,out):
    other=count_peaks(items)
    ref=count_peaks(items,pooled)
    unmatched=[]
    for row,(score,short),(pool,_) in zip(items,other,ref):
        row.update(best_other=round(score,10),best_pool=round(pool,10),
                   whole_partners_only=int(score>0 and short==0))
        if not pool:
            unmatched.append(dict(row))
    stats=cluster(unmatched)
    csvout(out/'unmatched.csv',unmatched)
    csvout(out/'intervals.csv',items)
    rule=[]
    for f in (0,.1,.25,.5,.75):
        rule.append(dict(min_fraction=f,other=sum(s>0 and s>=f for s,_ in other),
                         pooled=sum(s>0 and s>=f for s,_ in ref)))
    csvout(out/'thresholds.csv',rule)
    drop=[]
    for remove in sorted({x['lineage'] for x in items}):
        keep=[a for a in items if a['lineage']!=remove]
        vals=count_peaks(keep)
        hits=sum(r>0 for r,_ in vals)
        drop.append(dict(omitted=remove,n=len(keep),any=hits,percent=round(100*hits/len(keep),4),
                         reciprocal_50=sum(r>=.5 for r,_ in vals)))
    csvout(out/'leave_one_lineage_out.csv',drop)
    return dict(**stats,rules=rule,whole_only=sum(r['whole_partners_only'] for r in items),
                whole=sum(r['whole'] for r in items),overlong=sum(r['overlong'] for r in items),
                crossing=sum(r['arm']=='cross' for r in items),
                median_bp=[statistics.median(a['width'] for a in s) for s in (items,pooled)])

def simulate(items,arm,n,seed,out):
    """Run matched shuffles in blocks by chromosome and direction, one extra column for observations."""
    rng=np.random.Generator(np.random.PCG64(seed))
    result=np.zeros((4,n+1),np.int32)
    for (chrom,_),group in sorted(groups(items).items()):
        mid,size=arm[chrom]['split'],arm[chrom]['length']
        starts=np.empty((len(group),n+1),np.int32)
        for i,a in enumerate(group):
            if a['arm']=='cross':
                starts[i,:n]=a['start']
            else:
                lo,hi=(1,mid) if a['arm']=='p' else (mid+1,size)
                starts[i,:n]=rng.integers(lo,hi-a['width']+2,size=n,dtype=np.int32)
            starts[i,n]=a['start']
        hit=np.zeros((4,*starts.shape),bool)
        for i,j in combinations(range(len(group)),2):
            a,b=group[i],group[j]
            if a['lineage']==b['lineage']:
                continue
            movable=a['arm']!='cross' and b['arm']!='cross'
            if movable and a['arm']!=b['arm']:
                continue
            u,v=a['width'],b['width']
            delta=starts[j]-starts[i]
            for k,t in [(0,1),(2,(max(u,v)+1)//2)]:
                if t>min(u,v):
                    continue
                flags=(delta<=u-t)&(delta>=t-v)
                assert bool(flags[-1])==(fraction(a,b)>0 if k==0 else fraction(a,b)>=.5)
                hit[k,i]|=flags
                hit[k,j]|=flags
                if movable:
                    hit[k+1,i]|=flags
                    hit[k+1,j]|=flags
        result+=hit.sum(axis=1,dtype=np.int32)
    runs=[]
    keep=[x for x in items if x['arm']!='cross']
    hist=[]
    for k,series in enumerate(result):
        score=int(series[-1])
        vals=series[:-1]
        m=items if k%2==0 else keep
        assert score==sum(r>0 if k<2 else r>=.5 for r,_ in count_peaks(m))
        name=('any' if k<2 else 'half')+('_omit' if k%2 else '_fixed')
        counts=Counter(map(int,vals))
        exceed=int((vals>=score).sum())
        runs.append(dict(rule=name,n=len(m),observed=score,null_mean=round(float(vals.mean()),6),
                         maximum=int(vals.max()),at_least=exceed,add_one=(1+exceed)/(1+n)))
        hist.extend(dict(rule=name,matches=v,frequency=counts[v]) for v in sorted(counts))
    csvout(out/'shuffles.csv',hist)
    return dict(seed=seed,draws=n,trials=runs)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('source',type=Path)
    parser.add_argument('cytobands',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--draws',type=int,default=100000)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    arm,digest=arms(args.cytobands)
    s,pooled=read_peaks(next(args.source.glob('*41588_2013_BFng2760_MOESM72_ESM.xlsx')),arm)
    stats=dict(cytoband_uncompressed_sha256=digest,**observations(s,pooled,args.output))
    stats.update(simulate(s,arm,args.draws,27602013,args.output))
    output=json.dumps(stats,indent=2)
    print(output)
    (args.output/'overlap.json').write_text(output+'\n',encoding='utf8',newline='\n')
