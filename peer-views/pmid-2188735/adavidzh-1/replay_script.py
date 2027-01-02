from pathlib import Path
import fitz, numpy as np
from math import ceil
def getplot(doc,number,zoom,cut):
    pix=doc[number].get_pixmap(matrix=fitz.Matrix(zoom,zoom),colorspace=fitz.csGRAY)
    return (np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width)<cut)
def locate(mask,zoom,x,w,lo,hi,coverage=.75):
    at,stop=round(lo*zoom),round(hi*zoom)
    frac=mask[at:stop,round((x-w/2)*zoom):round((x+w/2)*zoom)].mean(axis=1)
    idx=np.flatnonzero(frac>=coverage)
    if len(idx)==0:return None
    return (at+idx[0]+.5)/zoom
def fig4(doc,zoom=4,cut=150,coverage=.76):
    mask=getplot(doc,5,zoom,cut)
    top=locate(mask,zoom,198,170,106,111,.55)
    base=locate(mask,zoom,198,170,219,224,.55)
    values=[]
    for j,x in enumerate((118.6,163.3,208.35,253.45)):
        vals=[]
        for k in range(5):
            u=x+k*6.4
            y=locate(mask,zoom,u,4.6,110 if j==0 else (130 if j==1 else 154),223,coverage)
            if y is None:raise ValueError('Bar not located')
            vals.append(max(0,min(80,80*(base-y)/(base-top))))
        values.append(vals)
    return np.array(values)
from itertools import product
from fractions import Fraction
from math import comb
def possibilities(n,v,epsilon):
    choices=[[k for k in range(n+1)if abs(100*k/n-p)<=epsilon] for p in v]
    return [t for t in product(*choices) if sum(t)==n]
def fit(n,v):
    # With the fixed total, choose the feasible counts closest to the five bars.
    # Start with a generous radius and verify the fit also minimizes over the
    # omitted tuples using a lower bound on their distance.
    c=possibilities(n,v,5)
    l=lambda t:sum((100*t[i]/n-v[i])**2 for i in range(5))
    best=min(c,key=l)
    assert l(best)<25  # a missed vector would err by over 5 points on one bar
    return best

import sys
from hashlib import sha256
import openpyxl
from collections import Counter
from xml.etree import ElementTree as ET

def tableprob(x,n,y,m):
    # Two-sided Fisher with the probability-ordering convention.
    total=x+y
    w=[comb(n,k)*comb(m,total-k) for k in range(max(0,total-m),min(n,total)+1)]
    obs=comb(n,x)*comb(m,y)
    return Fraction(sum(q for q in w if q<=obs),sum(w))

def exactstrata(cells):
    # Conditional on margins within each stratum, convolve distributions.
    freq=Counter({0:1})
    for x,n,y,m in cells:
        s=x+y
        new=Counter()
        for j in range(max(0,s-m),min(s,n)+1):
            for k,w in freq.items():
                new[k+j]+=w*comb(n,j)*comb(m,s-j)
        freq=new
    obs=sum(t[0] for t in cells)
    return Fraction(sum(t for t in freq.values() if t<=freq[obs]),sum(freq.values()))

def figcheck(pdf):
    assert sha256(pdf.read_bytes()).hexdigest()=='a31377198d8b7850f117c8a3862f098b826d0551cf9a38b76d8fd063391e75cf'
    doc=fitz.open(pdf)
    assert len(doc)==9
    # Printed Figure 4, journal page 764. Text checked against the image.
    groups=('early','intermediate','late','carcinoma')
    denom=(27,12,14,53)
    main=fig4(doc)
    counts=[fit(n,v) for n,v in zip(denom,main)]
    print('1990 Figure 4. Bars by ascending count from zero to four')
    for name,n,v,c in zip(groups,denom,main,counts):
        print(name,n,'estimated %',*(round(float(f),2) for f in v),'integer fit',c,
              'at least two %',round(100*sum(c[2:])/n,4),'mean markers %.4f'%(sum(j*r for j,r in enumerate(c))/n))
        for eps in (1.6,2,5):
            opts=possibilities(n,v,eps)
            print('  tolerance',eps,'percentage points. Tuples',len(opts),'possible numbers >=2',sorted({sum(x[2:]) for x in opts}))
    print('Threshold sensitivity, rows in stage order')
    for t in range(1,5):
        print('at least',t,*(f'{sum(c[t:])}/{n}' for n,c in zip(denom,counts)))
    print('Figure settings. Pixels per point, dark threshold, numbers with >=2 and max residual in points')
    for scale,cut in product([3,4,5],[115,150,190]):
        v=fig4(doc,scale,cut)
        c=[fit(n,g) for n,g in zip(denom,v)]
        print(scale,cut,[sum(r[2:]) for r in c],round(float(abs(v-100*np.array(c)/np.array(denom)[:,None]).max()),3))
        assert c==counts
    # Integer percentages rounded to nearest, half up.
    def ways(n):
        return [i for i in range(n+1) if 97*n<=200*i<99*n]
    first=next(n for n in range(1,101) if ways(n))
    print('Numerators rounding to 49% with n=14',ways(14),'first possible denominator',first,ways(first))
    print('14 observations, candidate percentages',*[round(100*i/14,3) for i in range(15)])
    assert not ways(14) and first==35
    # Additional conventions. 7/14 = 50% exactly. Even truncation cannot produce 49.
    assert not any(100*i//14==49 for i in range(15))
    print('Only as a sensitivity, one additional negative carcinoma gives 48/54 = %.3f%%'%(100*48/54))
    print('All four in late vs carcinoma. Exploratory specimen Fisher p = %.6f'%float(tableprob(2,14,4,53)))
    print('No independence or random sampling established for Figure 4. This is a descriptive audit.')

def readsheet(path):
    doc=openpyxl.load_workbook(path,read_only=True,data_only=True)
    try:return [tuple(r) for r in doc.worksheets[0].values if r[0] is not None]
    finally:doc.close()

def later(directory):
    print('\n2020. Primary paired panel, first worksheets of Additional files 2 and 3')
    cohort,variants=(readsheet(directory/f'12915_2020_844_MOESM{i}_ESM.xlsx') for i in (2,3))
    assert cohort[0][5]=='Microsatellite Status in cancer' and variants[0][1:3]==('Gene','Mutation')
    subjects={r[0]:r for r in cohort[1:]}
    assert len(subjects)==len(cohort)-1==34
    assert {r[0] for r in variants[1:]}=={i+t for i in subjects for t in ('ad','ca')}
    print(len(variants)-1,'records,',len(subjects),'pairs',dict(Counter(r[5] for r in subjects.values())))
    mss=[i for i,r in subjects.items() if r[5]=='MSS']
    def calls(i,t,keys=(1,2)):
        return {tuple(str(r[j]).strip() for j in keys) for r in variants[1:] if r[0]==i+t}
    def ca(i,keys=(1,2)):return calls(i,'ca',keys)-calls(i,'ad',keys)
    def ad(i):return calls(i,'ad')-calls(i,'ca')
    def group(i,name):
        r=subjects[i]
        return {'excision':r[2],'grade':r[3],'stage':str(r[6]).split(',')[0].split()[0]}[name]
    def surgery(i):return group(i,'excision')=='resection'
    def table(idx,positive):
        return tuple(a for exc in (True,False) for a in (sum(positive(i) for i in idx if surgery(i)==exc),sum(surgery(i)==exc for i in idx)))
    print('MSS only. Pairs classified by presence of any private panel call')
    tally=Counter((int(bool(ca(i))),int(bool(ad(i)))) for i in mss)
    print('(carcinoma,adenoma)',sorted(tally.items()))
    discordant=tally[1,0]+tally[0,1]
    prob=min(1,2*sum(comb(discordant,j) for j in range(1+min(tally[1,0],tally[0,1])))/2**discordant)
    print('Exact paired sign test for symmetry, p %.6f'%prob)
    for cols in ((1,2),(1,3),(1,2,3),(1,)):
        print('Any carcinoma-only call, columns',tuple(j+1 for j in cols),sum(bool(ca(i,cols)) for i in mss),'of',len(mss))
    for ids,name,fn in [
        (mss,'MSS carcinoma-only variant',lambda i: bool(ca(i))),
        (mss,'MSS adenoma-only variant',lambda i: bool(ad(i))),
        (mss,'MSS carcinoma-only gene',lambda i: bool(ca(i,(1,)))),
        (mss,'MSS carcinoma-only variant in KRAS, TP53 or APC',lambda i: any(x[0] in ('APC','TP53','KRAS') for x in ca(i))),
        ([i for i in mss if group(i,'stage')!='pT2'],'MSS excluding pT2',lambda i: bool(ca(i))),
        (list(subjects),'Including the three MSI pairs',lambda i: bool(ca(i)))
    ]:
        a,b,c,d=table(ids,fn)
        print(name,'resection',a,'/',b,'polypectomy',c,'/',d,'exact p %.7f'%float(tableprob(a,b,c,d)))
    has=lambda i:bool(ca(i))
    assert table(mss,has)==(9,10,7,21)
    # The cut by excision method was found during exploration. Descriptive only.
    for groupings in [('grade',),('stage',),('stage','grade')]:
        def key(i):return tuple(group(i,q) for q in groupings)
        cells=[]
        print('Within',groupings,'columns (resection events,total, polypectomy events,total)')
        for val in sorted({key(i) for i in mss}):
            cell=table([i for i in mss if key(i)==val],has)
            print(val,cell)
            cells.append(cell)
        print('Exact conditional probability-ordering p %.7f'%float(exactstrata(cells)))
    print('Case mix illustration at observed within-group fractions, no causal interpretation')
    for w in (0,10/31,.5,1):
        print('fraction resected %.4f observed mix %.2f%%'%(w,100*(w*9/10+(1-w)*7/21)))

def cites(locations):
    print('\nCitations confirmed in reference lists. XML references are not independent study counts.')
    for where in locations:
        tree=ET.parse(where)
        pm=tree.findtext(".//article-id[@pub-id-type='pmid']")
        refs=[r.get('id') for r in tree.findall('.//ref') if any(x.text=='2188735' for x in r.iter())]
        assert refs,pm
        print(pm,*refs)

if __name__=='__main__':
    root,mam,*others=map(Path,sys.argv[1:])
    figcheck(root/'article.pdf')
    print('\nInputs cited in 1990. Only abstracts checked for these two primary papers.')
    for fn in ['vogelstein.xml','allelotype.xml']:
        t=ET.parse(root/fn)
        print(t.findtext('.//MedlineCitation/PMID'),t.findtext('.//ArticleTitle'))
    print('1988: 40 + 19 + 21 + 92 =',40+19+21+92,'specimens. Patients at most',7+33+89)
    print('1989: 56 paired cases. At least 40% informative per arm implies n >=',ceil(.4*56))
    later(mam)
    cites([root/'vog13.xml']+[x/'article.xml' for x in [mam,*others]])
