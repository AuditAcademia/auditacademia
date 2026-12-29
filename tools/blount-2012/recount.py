"""Independent numerical audit of the Dryad 8q6n4 plotted-data release.
Usage: python recount.py [directory containing the unmodified CSVs]. NumPy only.
No author executables or network access. Optional dryad.json is the archived
file-list response for Dryad version 26963, https://datadryad.org/api/v2/versions/26963/files?per_page=100
"""
import csv,hashlib,json,sys,re,math,collections
from pathlib import Path
from decimal import Decimal as D
import numpy as np
from itertools import combinations
source = Path(sys.argv[1]) if len(sys.argv)>1 else Path('source')
files=sorted(source.glob('Blount et al Nat 2012 *.csv'))
assert len(files)==23
if (source/'dryad.json').exists():
    meta=json.loads((source/'dryad.json').read_text(encoding='utf-8'))
    rows=meta['_embedded']['stash:files']
    assert len(rows)==meta['total']==46
    guides={r['digest'] for r in rows if r['path'].endswith('.rtf')}
    csv_md={r['path']:r['digest'] for r in rows if r['path'].endswith('.csv')}
    assert all(r['digestType']=='md5' for r in rows)
    assert len(guides)==1 and len(csv_md)==23
    assert {p.name:hashlib.md5(p.read_bytes()).hexdigest() for p in files}==csv_md
    print('All CSV digests agree. Identical MD5 across 23 guide entries:',next(iter(guides)))
def sheet(f):
    with f.open(encoding='latin1',newline='') as fp: return list(csv.reader(fp))
sheets={p.stem.split('2012 ')[1]:sheet(p) for p in files}
assert not any(cell.strip().startswith(('=','@','+')) for table in sheets.values() for row in table for cell in row)
print('No formula prefixes in exported text.')
def times(k):
    ss=sheets[k]
    matches=[i for i,r in enumerate(ss) if r and re.fullmatch(r'\d+:\d\d(:\d\d)?',r[0])]
    stamps=[list(map(int,ss[i][0].split(':'))) for i in matches]
    assert all(60*hr+mn==10*j and not any(s) for j,(hr,mn,*s) in enumerate(stamps))
    return ss[matches[0]-1],[ss[i] for i in matches]
def col(i):
    return (col(i//26-1) if i>=26 else '') + chr(65+i%26)
def nums(rows,ids):
    return np.array([[float(r[j]) if r[j] else np.nan for j in ids] for r in rows])
count=collections.Counter()
worstLog=worstAvg=0
unique_series={}
unique_means={}
scenarios=[]
zero_vs_binary=collections.Counter()
all_ties=[]
for tq in sorted(k for k in sheets if k.endswith(' transformed')):
    panel=tq.split(' transformed')[0]
    rh,rs=times(('fig 4b' if panel=='fig 4c' else panel)+' raw')
    th,ts=times(tq)
    assert len(rs)==len(ts)
    cols={k:[j for j,c in enumerate(rh) if c==k] for k in rh}
    blanks=[i for i,c in enumerate(rh) if c.startswith(('DM25','Blank')) and 'Average' not in c]
    bg=nums(rs,blanks)
    assert np.isfinite(bg).all() and np.max(abs(bg*10000-(bg*10000).round()))<1e-9
    ibg=(bg*10000).round().astype(int)
    candidates=[(ids,ibg[:,ids].sum(axis=1)) for n in range(1,len(blanks)+1) for ids in combinations(range(len(blanks)),n)]
    pos=1
    while pos<len(th):
        label=th[pos].strip()
        ids=cols[label]
        raw=nums(rs,ids)
        assert np.isfinite(raw).all() and np.max(abs(raw*10000-(raw*10000).round()))<1e-9
        iraw=(raw*10000).round().astype(int)
        n=len(ids)
        assert all(th[i].strip()==label for i in range(pos,pos+n))
        assert th[pos+n].replace('Average','').strip()==label
        if pos+n+1<len(th): assert not th[pos+n+1]
        observed=nums(ts,range(pos,pos+n))
        summary=nums(ts,[pos+n])[:,0]
        good=np.isfinite(observed)
        # Infer the background selected by the transformed data. Retain a
        # reference only if every implied background matches to 1e-8.
        inv=(raw-np.exp(observed))
        base=np.full(len(inv),np.nan)
        base[good.any(axis=1)]=np.nanmedian(inv[good.any(axis=1)],axis=1)
        ii=np.isfinite(base)
        matches=[(sel,num) for sel,num in candidates if np.max(abs(base[ii]-num[ii]/(10000*len(sel))))<1e-8]
        assert len(matches)==1,(panel,label,len(matches))
        sel,num=matches[0]
        den=len(sel)
        d=iraw*den-num[:,None]
        expected=d>0
        assert not np.any(expected & ~good)
        assert not np.any((d<0)&good)
        diff=np.max(np.abs(np.log(d[expected]/(10000*den))-observed[expected]))
        worstLog=max(worstLog,diff)
        assert diff<1e-7
        avg_pred=np.array([math.fsum(row[ok])/sum(ok) if any(ok) else np.nan for row,ok in zip(observed,good)])
        assert np.array_equal(np.isnan(summary),np.isnan(avg_pred))
        am=np.nanmax(abs(avg_pred-summary))
        worstAvg=max(worstAvg,am)
        assert am<1e-7
        # Rounding sensitivity. If each input is independently rounded to the nearest
        # 0.0001, a difference can change by at most 0.0001. A strict positive
        # smaller than 0.0001 can cross zero in that hypothetical model.
        small=(d>0)&(d<den)
        smallrows=small.any(axis=1)
        for j in range(n):
            key=(iraw[:,j].tobytes(),(num*60//den).tobytes())
            assert (num*60%den==0).all()
            entry=(len(rs),int(good[:,j].sum()),int((d[:,j]==0).sum()),int((d[:,j]<0).sum()),int(small[:,j].sum()))
            if key in unique_series: assert entry==unique_series[key]
            unique_series[key]=entry
        unique_means[(iraw.tobytes(),(num*60//den).tobytes())]=(len(rs),int(np.isfinite(summary).sum()),int(smallrows.sum()))
        for i in np.flatnonzero(smallrows):
            keep=good[i]&~small[i]
            shift=np.mean(observed[i,keep])-summary[i] if keep.any() else np.nan
            scenarios.append((panel,label,int(i),float(shift)))
        for i,j in zip(*np.where(d==0)):
            all_ties.append((panel,label,int(i+2),col(ids[j]),col(pos+j)+str(i+1+(2 if panel in ('fig 4b','fig 4c') else 1)),ts[i][pos+j]))
            x=0.
            for k in sel: x+=float(rs[i][blanks[k]])
            residual=float(rs[i][ids[j]])-x/den
            zero_vs_binary[int(np.sign(residual)),int(good[i,j])]+=1
            if good[i,j]:
                h=D(rs[i][ids[j]])-sum(D(rs[i][blanks[k]]) for k in sel)/den
                assert h==0
                assert abs(math.log(residual)-observed[i,j])<1e-7
                print('Decimal zero retained as finite:',all_ties[-1],'binary residual',residual,'filed vs omit',summary[i],np.nanmean(np.delete(observed[i],j)))
        z=int((d==0).sum());neg=int((d<0).sum())
        count.update(groups=1,entries=int(good.sum()),means=int(np.isfinite(summary).sum()),slots=int(good.size),strictPositive=int(expected.sum()),zeros=z,negative=neg,zeroRetained=int(((d==0)&good).sum()),smallPositive=int(small.sum()),smallRows=int(smallrows.sum()),unmeasuredMeans=int((~np.isfinite(summary)).sum()),reducedMeans=int((good.any(axis=1)&~good.all(axis=1)).sum()))
        print(panel,label,'columns',col(pos),col(pos+n-1),'mean',col(pos+n),'reference',''.join(col(blanks[k]) for k in sel),'of',len(candidates),'low positives',int(small.sum()),'latest row',max(np.flatnonzero(smallrows)+2,default='-'))
        pos+=n+2
print('Maximum absolute discrepancy',worstLog,'log,',worstAvg,'mean')
print('Including duplicated panels',dict(count))
print('Unique raw series and blank means',len(unique_series),'slots, finite, zeros, negatives, small',np.sum(list(unique_series.values()),axis=0))
print('Unique summaries by raw data and blank',len(unique_means),'slots, finite, affected by small positive',np.sum(list(unique_means.values()),axis=0))
print('Sensitivity if strictly positive residuals below 0.0001 are excluded. Last affected zero-based index',max(q[2]for q in scenarios),'undefined means',sum(math.isnan(q[3])for q in scenarios),'largest finite shift',max((q for q in scenarios if math.isfinite(q[3])),key=lambda q:abs(q[3])))
print('Binary sign, finite count at exact zero',zero_vs_binary)
print('Zero differences, raw row and column, transformed cell',all_ties)
