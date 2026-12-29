"""Counts and exact inference. No variant reconstruction or sequence analysis."""
from pathlib import Path as P
from collections import Counter,defaultdict
from math import comb
from itertools import groupby
import sys, re, csv, zipfile, fitz
import numpy as np
from scipy.stats import fisher_exact,hypergeom,t
from lxml import html
T=P(sys.argv[1])
doc=fitz.open(T/'NIHMS402795-supplement-2.pdf')
def clean(n):return ' '.join(doc[n-1].get_text().split())
def numeric(w):return int(w.replace(',',''))
def getrows(n,xmax=140):return [w for w in doc[n-1].get_text('words') if w[0]<xmax and re.fullmatch(r'(?:REL|ZDB|CZB)\w+\*?',w[4])]
def midy(w):return (w[1]+w[3])/2
def shade(p):
    fills=[(x['rect'],int(x['fill']==(1.,0.,0.)))for x in doc[p-1].get_drawings()if x['fill'] and x['fill'][0]>.6]
    def sample(x,y):
        hits={v for r,v in fills if (x,y) in r}
        assert len(hits)<=1
        return next(iter(hits),None)
    return sample
def table1():
    out={}
    for d,k,cl in re.findall(r'(?:([\d,]+) )?((?:ZDB|REL|CZB)\w+)\*? (\([^ ]+\)|N/A|UC|C\d|Cit\+|\?)',clean(6)):
        if d:age=numeric(d)
        out[k]=(age,cl)
    assert len(out)==30
    del out['REL606']
    print('T1 evolved labels',Counter(cl for age,cl in out.values()))
    return out
def archive(st):
    z=zipfile.ZipFile(T/'NIHMS402795-supplement-3.zip')
    def tr(n):return html.fromstring(z.read(n)).xpath('//tr')
    a=tr('supplement/summary.html')
    def txt(c):return ' '.join(c.text_content().split())
    labels=[txt(r) for r in a[1][5:34]]
    assert len(set(labels))==29 and set(labels)==set(st)
    mat=[r for r in a if r[0].tag=='td']
    assert all(txt(r[0])==txt(r[-1]) for r in mat)
    assert all([txt(c) for c in a[i]]==[txt(c)for c in a[i%13]]for i in range(len(a)) if i%13<3)
    def tag(r):return (txt(r[0]),txt(r[1]))
    positions=[numeric(txt(r[0])) for r in mat]
    print('T2 events, position-label keys, repeated headers, sample cells',len(mat),len(set(map(tag,mat))),len(a)//13,len(mat)*29)
    changes=[];counts=[];nonexact=0;total=0
    for i,l in enumerate(labels):
        age,g=st[l]
        assert age==float(txt(a[2][i+5]).rstrip('K'))*1000
        cl=txt(a[0][i+5]).replace('clade ','C').replace('2+3','2,C3') or '?'
        if cl!=g.replace('Cit+','C3').strip('()'):changes.append((l,g,cl))
        v=[r for r in mat if r[i+5].get('bgcolor')=='Blue']
        other=tr(next(k for k in z.namelist() if k.startswith('supplement/html/'+l+'|') or (l=='ZDB99' and k.endswith('html/ZDB99genoK.html'))))[2:]
        gd=z.read(next(k for k in z.namelist()if k in ('supplement/gd/'+l,'supplement/gd/'+l+'.gd'))).decode().splitlines()
        events=[q.split() for q in gd if q and not q.startswith('#') and q.split()[0] not in {'RA','MC','JC','UN','CN'}]
        assert len(v)==len(other)==len(events)
        assert Counter(numeric(txt(r[0])) for r in v)==Counter(numeric(txt(r[0]))for r in other)
        nonexact+=sum((Counter(map(tag,v))-Counter(map(tag,other))).values())
        counts.append((age,len(v),i>=26))
        total+=len(v)
    print('T2 matching per-sample totals and positions across HTMLs, GD totals, differing text keys',len(labels),total,nonexact)
    print('T1 vs T2 clade label differences',changes)
    print('T2 total by archive column',*[n for _,n,_ in counts])
    for late in (False,True):
        x,y=np.array([(g/1000,n)for g,n,h in counts if h==late]).T
        b,a0=np.polyfit(x,y,1)
        print('Fig 1 OLS, n, slope per 1000, intercept, R squared',len(y),round(b,5),round(a0,5),round(1-((y-a0-b*x)**2).sum()/((y-y.mean())**2).sum(),6))
    print('Homoplasy counts in Methods add to',9+7+1,'independent tree inputs unavailable')
    for n in [10,11,12,13,14]:
        ballot=shade(n)
        starts=[w for w in doc[n-1].get_text('words')if w[0]<140 and w[4].isdigit()and len(w[4])>=5]
        xs={10:459,11:426,12:414,13:422,14:422}[n]
        checks=Counter()
        for w in starts:
            pos=int(w[4]); y=midy(w)
            v=[ballot(xs+27*j,y)for j in range(5)]
            for j,value in enumerate(v):
                if value is None:
                    # Crosshatching is a pattern fill that get_drawings may omit.
                    cx=xs+27*j
                    tile=doc[n-1].get_pixmap(clip=fitz.Rect(cx-6,y-5,cx+6,y+5))
                    rgb=np.frombuffer(tile.samples,np.uint8).reshape(-1,3)
                    assert ((rgb[:,0]>140)&(rgb[:,1]<80)).sum()>10
                    v[j]=1
            if n>=12:
                words=doc[n-1].get_text('words')
                end,=[int(q[4]) for q in words if 140<q[0]<180 and abs(midy(q)-y)<2 and q[4].isdigit()]
                size,=[int(q[4]) for q in words if 180<q[0]<225 and abs(midy(q)-y)<10 and q[4].isdigit()]
                checks['absolute endpoint spans matching length']+=int(size==abs(end-pos))
            hits=[r for r,j in zip(mat,positions)if j==pos]
            checks['matching pattern' if any([int(c.get('bgcolor')=='Blue')for c in r[25:30]]==v for r in hits) else 'requires reconciliation']+=1
        print('T5-8 page',n,len(starts),'rows',dict(checks))
    return labels
def count_screens(st):
    a=re.findall(r'\b[ABC] ([+–])',clean(8))
    print('T3 calls',Counter(a),'positives per group',*[a[i:i+3].count('+')for i in range(0,len(a),3)])
    blocks=[[],[]]
    for i,(k,sign,det) in enumerate(re.findall(r'((?:ZDB|CZB|REL)\d+) ([+-]) (Yes|No)',clean(9))):
        blocks[i%2].append((k,sign,det))
    rows=blocks[0]+blocks[1]
    assert len(set(k for k,s,d in rows))==60
    for label,r in [('whole table',rows),('33k through 40k',rows[18:])]:
        print('T4',label,len(r),Counter((s,d) for k,s,d in r))
    print('T1/T4 shared identifiers',sum(k in st for k,s,d in rows),'opposite labels',[k for k,s,d in rows if k in st and (s=='+')!=(st[k][1]=='Cit+')])
    print('p. 514 six dates, five counts. Missing triplet could add 0 through 3 to the eight reported positives.')
    print('t approximation, two tails and range for rounding to 3.09',*[round(t.sf(q,9)*2,8) for q in (3.09,3.095,3.085)])
    print('Approximate 95 percent interval on a 1.0 percentage point estimate',np.round(1+np.array([-1,1])*t.ppf(.975,9)/3.09,4))
def ratios():
    r=re.findall(r'(?:ZDB|CZB|REL)\d+ (\d+) (\d+) (\d+) ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) \d× (?:\(\d×\) )?(\d+)',clean(16))
    assert len(r)==9
    j=[];v=[];compatible=[]
    for i,row in enumerate(r):
        a,b,c,d,e,f,g,h=map(float,row)
        if abs(2*c/(a+b)-d)>.00500001:j.append(i+1)
        if abs(e/f-g)>.00500001:v.append(i+1)
        if (e-.05)/(f+.05)>g+.005 or (e+.05)/(f-.05)<g-.005:compatible.append(i+1)
    print('T9 ratios outside rounding. First, second, second allowing rounded inputs',j,v,compatible)
    print('T9 last column in row order',[int(a[-1])for a in r])
    print('T10 marker rows',sum(255<w[0]<300 and w[4].isdigit() for w in doc[16].get_text('words')))
def replay():
    s=' '.join(clean(i) for i in range(18,27))
    pat=r'([\d,]+) ((?:REL|ZDB|CZB)\w+)[*]? (\(.*?\)|UC|C\d|n\.d\.|Ancestor)'
    A={k:(numeric(t),v)for t,k,v in re.findall(pat,s)}
    B=dict(re.findall(r'((?:REL|ZDB|CZB)\w+)\*? (C\d)(?!\w)',clean(27)))
    assert len(A)==270 and len(B)==13 and B.keys()<=A.keys()
    print('T11/T12',Counter(v for t,v in A.values()),Counter(B.values()),'different assignments',[(k,v,A[k])for k,v in B.items() if A[k][1]!=v])
    counts=Counter()
    for n in range(18,27):
        col=shade(n)
        xs=[(w[0]+w[2])/2 for w in doc[n-1].get_text('words') if w[4].isdigit() and 235<w[0]<500 and 139<w[1]<208]
        assert len(xs)==10
        for w in getrows(n,200):
            counts.update(col(x,midy(w))for x in xs)
    assert sum(counts.values())==2700
    print('T11 fills, red 1, gray 0, unexamined None',counts)
    cnt=Counter(g for tt,g in A.values())
    pos=Counter(A[k][1]for k in B)
    print('T11 successes',pos)
    v=np.array([[pos[k],cnt[k]-pos[k]]for k in ('C1','C2','C3')])
    rr=(v[2,0]/v[2].sum())/(v[:2,0].sum()/v[:2].sum())
    print('Fisher, odds ratio and two-sided P. Risk ratio',round(rr,7))
    tab=np.array([v[2],v[0]+v[1]])
    for label,arr in [('C3 vs C1+C2',tab),('C1 vs C2',v[:2]),('ambiguous parent assigned C3',tab+[[1,0],[0,0]]),('ambiguous parent assigned C2',tab+[[0,0],[1,0]])]:
        print(label,arr.tolist(),np.round(fisher_exact(arr),9))
    law=np.array([1.]);obs=0
    print('Stratify by printed generation, assigned n, C3 n, success n, C3 successes')
    for tt in sorted({t for t,g in A.values()}):
        x=[k for k,(t,g) in A.items() if t==tt and g in ('C1','C2','C3')]
        n=len(x);r=sum(A[k][1]=='C3'for k in x);m=sum(k in B for k in x);a=sum(k in B and A[k][1]=='C3'for k in x)
        if n:print(tt,n,r,m,a)
        obs+=a
        if n and m:law=np.convolve(law,hypergeom.pmf(np.arange(m+1),n,r,m))
    assert abs(law.sum()-1)<1e-10
    print('Generation-conditioned upper tail and probability-ordered exact P',round(law[obs:].sum(),10),round(law[law<=law[obs]+1e-14].sum(),10))
    print('Omit one successful C3 parent or comparator',*[round(fisher_exact(arr)[1],8) for arr in (tab-[[1,0],[0,0]],tab-[[0,0],[1,0]])])
    print('Conservative unresolved assignment bound. All 23 joint C2/C3 include 1 success. Put all 22 other parents and all 6 three-way unresolved into C3, put success in C2.')
    print('Sensitivity P',round(fisher_exact(tab+[[0,28],[1,0]])[1],8))
    return A,B
def earlier():
    src=' '.join(fitz.open(T/'older.pdf')[3].get_text().split())
    s=src.split('Ancestor 6 0 10 0 200 0')[1].split('Totals 72')[0]
    r=[numeric(v) for v in s.replace('—','0').split()]
    rows=np.vstack([[0,6,0,10,0,200,0],np.array(r).reshape(-1,7)])
    print('2008 Table 1 shuffled without replacement, expected and observed generation means, exact >= and > tails')
    for j in (1,3,5):
        n=int(rows[:,j].sum());m=int(rows[:,j+1].sum())
        obs=int(rows[:,0]@rows[:,j+1])
        p=Counter({(0,0):1})
        for row in rows.tolist():
            new=Counter()
            for (r0,a),value in p.items():
                for k in range(min(m-r0,row[j])+1):
                    new[(r0+k,a+k*row[0])]+=value*comb(row[j],k)
            p=new
        def tail(x):return sum(v for (r0,a),v in p.items()if r0==m and a>=x)/comb(n,m)
        assert tail(0)==1
        print(n,m,round(rows[:,0]@rows[:,j]/n,3),obs/m,round(tail(obs),8),round(tail(obs+1),8))
def other(A,B):
    r=list(csv.reader((T/'Blount et al Nat 2012 fig 7.csv').read_text('latin1').splitlines()))
    sizes=[]; errors=[]
    for i in range(3,12):
        a,b=numeric(r[i][4]),numeric(r[i][5])
        delta=b-a+1-int(r[i][6].split()[0])
        if delta:errors.append((i+1,delta))
        if i<11:
            k=r[i][3]
            sizes.append(int(r[i][6].split()[0])-int(re.search(k+r'\*? ([\d,]+)',clean(27))[1].replace(',','')))
    print('Fig 7 first block, inclusive span minus printed, CSV row',errors,'CSV minus T12 lengths by row',sizes)
    print('Fig 7 second block records and distinct positions',len(r[15:]),len(set(q[4]for q in r[15:])))
    print('Fig 7 vs T11 parent label or date exceptions',[(i+1,q[1]) for i,q in enumerate(r)if q[1] in B and (numeric(q[0]),q[2])!=A[q[1]]])
    c12=set(re.findall(r'ZDB\w+',clean(27)))-set(B)
    c13=set(re.findall(r'ZDB\w+',clean(28)+clean(29)))-set(B)
    c15={w[4]for w in getrows(31)}
    cf=set(re.findall(r'ZDB\w+',clean(5)))
    print('T12, T13, T15 and SF5 identifiers',len(c12),len(c13),len(c15),len(cf),'T13 outside T12',sorted(c13-c12),'T12 outside T15/SF5',sorted(c12-c15),sorted(c12-cf))
    print('T13 sequenced pair rows, including focal difference')
    for n in (28,29):
        pp=doc[n-1];sample=shade(n)
        total=[w for w in pp.get_text('words') if w[0]<140 and w[4].isdigit()]
        bits=[(sample(490,midy(w)),sample(542,midy(w))) for w in total]
        print(n,len(total),Counter(bits))
    print('T14 reported lengths only',len(re.findall(r'\d+ bp',clean(30))))
    print('T15 generation matches for listed children and parents',sum(k in c15 and A[parent][0]==numeric(t)for k,t,parent in re.findall(r'(ZDB\w+) ([\d,]+) Cit\+ mutant of (ZDB\w+)',clean(31))))
st=table1()
archive(st)
count_screens(st)
ratios()
A,B=replay()
earlier()
other(A,B)
