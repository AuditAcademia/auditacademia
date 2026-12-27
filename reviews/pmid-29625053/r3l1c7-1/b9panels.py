from io import BytesIO
from zipfile import ZipFile
import openpyxl, warnings
import numpy as np
import pandas as pd
import json


def read_panels(root):
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=UserWarning)
        with ZipFile(root/'pdac.zip') as docs:
            file, = [name for name in docs.namelist()if name.endswith('.xlsx')]
            wb = openpyxl.load_workbook(BytesIO(docs.read(file)),data_only=True,read_only=True)
        prior = openpyxl.load_workbook(root/'NIHMS948705-supplement-8.xlsx',data_only=True,read_only=True)
        rows = [r for r in list(prior['Table S1'].values)[4:] if r[0]]
        prior.close()
        header = [r for r in list(wb.worksheets[1].values)[2:]if r[0] and 'HGNC' in str(r[2])]
        totals = list(wb.worksheets[-1].values)
        records = [(r[0],r[8],str(r[15])) for r in wb.worksheets[2].iter_rows(min_row=3,max_col=16,values_only=True)if r[0]]
        wb.close()
    return rows,header,totals,records




def audit(root):
    rows,header,totals,records=read_panels(root)
    panel={r[0] for r in header}
    cancer,linked=[{r[0] for r in header if r[i]}for i in [7,8]]
    drugs={r[0]for r in header if r[4] or r[5]}
    contexts = {r[0] for r in rows if r[1]in {'PAAD','LUAD','PANCAN'}}&panel
    all_genes = {r[0]for r in rows}&panel
    print('Panel, CGC, marked ref 32, drugs',len(panel),len(cancer),len(linked),len(drugs))
    print('Reference 32 in named contexts, any context',len(contexts),len(all_genes),
          'extra in S1',sorted(linked-contexts),'omitted in S1',sorted(contexts-linked))
    print('Extra contexts',sorted((r[0],r[1])for r in rows if r[0]in linked-contexts))
    broad=set()
    for site in ['PAAD','LUAD']:
        table=pd.read_csv(root/(site+'-sig.tsv'),sep='\t',keep_default_na=False,na_values=['NaN'])
        key=set(table.gene[table.q<=.10])
        print(site,'significant and on panel',len(key),len(panel&key))
        broad |= key&panel
    groups={'flag':cancer|linked|broad,'named':cancer|contexts|broad,'all':cancer|all_genes|broad,
            'drop':cancer|broad,'drugs':drugs}
    primary=[r[0]for r in totals[5:20]]
    assert primary==[r[0]for r in totals[28:43]]
    print('Functional difference candidates',sorted(groups['flag']-groups['named']),sorted(groups['named']-groups['flag']))
    functional={'Frame_Shift_Del','Frame_Shift_Ins','In_Frame_Del','In_Frame_Ins',
                'Missense_Mutation','Nonsense_Mutation','Nonstop_Mutation','Splice_Site'}
    mat={}
    for k,genes in groups.items():
        i = 28 if k=='drugs'else 5
        obs = np.asarray([[r[1],r[2]]for r in totals[i:i+15]],dtype=int)
        out = np.asarray([[sum(g in genes and s==sample and (all_classes or cl in functional)
                           for g,cl,s in records) for all_classes in [True,False]]for sample in primary])
        mat[k]=out
        if k in ('flag','drugs'):
            assert (obs==out).all()
        print(k,'size, overlap drugs',len(genes),len(genes&drugs),'row sums',out.sum(0).tolist(),
              'expected',obs.sum(0).tolist(),'exact matches by column',(obs==out).sum(0).tolist(),
              'absolute deviations',abs(obs-out).sum(0).tolist())
    return mat


def check_groupings(mat):
    from itertools import combinations
    from scipy.stats import fisher_exact
    splits = np.asarray(list(combinations(range(15),6)))
    # Group membership read from the six red header columns at left in Fig 2B.
    # Use only aggregate sums of their S5A and S5B columns as constraints.
    possible = np.ones(len(splits),dtype=bool)
    for name,sums in [('flag',[428,105]),('drugs',[844,235])]:
        possible &= (mat[name][splits].sum(axis=1)==np.array(sums)).all(axis=1)
    print('Splits consistent with the four group totals',int(possible.sum()))
    assert possible.sum()==1
    mask=np.isin(np.arange(15),splits[possible][0])
    for name in ['flag','named','all','drop','drugs']:
        for c in [0,1]:
            counts=mat[name][:,c]
            difference=abs(15*counts[mask].sum()-6*counts.sum())
            null=abs(15*counts[splits].sum(1)-6*counts.sum())
            details=[]
            for high in [counts>np.median(counts),counts>=np.median(counts)]:
                lo=int(high[mask].sum())
                hi=int(high[~mask].sum())
                matrix=[[lo,6-lo],[hi,9-hi]]
                details.append([lo,hi,round(float(fisher_exact(matrix)[1]),6)])
            print(name,['all','functional'][c],'median',float(np.median(counts)),'group totals',
                  int(counts[mask].sum()),int(counts[~mask].sum()),'as extreme of 5005',
                  int((null>=difference).sum()),'above, at least median and Fisher p',details)


def compare_labels(p, j):
    # Public, precomputed endpoint categories only. Aggregate, with no clinical outcomes inferred.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",UserWarning)
        labels=pd.read_excel(p/'NIHMS940011-supplement-2.xlsx',sheet_name="Mutations",header=1,keep_default_na=False)
    label_map = {(g,"p."+str(a)):(str(t),str(cl),str(q),str(s)) for g,a,t,cl,q,s in
                 labels.iloc[:,[0,1,4,8,6,7]].itertuples(index=False,name=None)}
    assert len(label_map)==len(labels)==1049
    fh=j/'Mutation.CTAT.3D.Scores.txt'
    result=[]
    with fh.open() as source:
        next(source)
        for line in source:
            g,tr,aa,rest=line.split('\t',3)
            if (g,aa) not in label_map:continue
            values=rest.strip('\n').split('\t')
            # columns 56,57,59 and 60 (zero based) in the source
            result.append((g,aa,*label_map[(g,aa)],*[int(values[i-3])for i in (56,57,59)],values[57]=='yes'))
    df=pd.DataFrame(result,columns=['gene','aa','class','annotation','first','second','fun','cancer','struc','kept'])
    print("Panel",len(df),df.duplicated(['gene','aa']).sum(),dict(sorted(df['class'].value_counts().to_dict().items())),len(df.gene.unique()))
    for d in [df,df[df.kept]]:
        print('included',len(d),d.gene.nunique())
        for key in ['fun','cancer','struc','any','all']:
            f=d[['fun','cancer','struc']].sum(axis=1)
            e=d[(f==3) if key=='all' else (f>=1) if key=='any' else d[key]==1]
            print(key,len(e),dict(sorted(e.annotation.value_counts().to_dict().items())),e[e.annotation=='activating'].gene.nunique())
    assert len(df)==354 and not df.duplicated(['gene','aa']).any()
    print('Unique activating calls, genes',sum(df.annotation=='activating'),df[df.annotation=='activating'].gene.nunique())
    joint=df.loc[df[['fun','cancer','struc']].sum(axis=1)==3]
    print("Three votes, both models activating",sum((joint['first']=='activating')&(joint['second']=='activating')))
    stratified(df)
    return df


def stratified(df):
    from scipy.stats import fisher_exact, hypergeom
    # Group by each published gene name, allowing the overall activation prevalence to differ by gene.
    d=df[df.kept].copy()
    d['votes']=d[['fun','cancer','struc']].sum(axis=1)
    d['positive']=d.annotation=='activating'
    for mode in ['all','omit unresolved']:
        sub=d if mode=='all' else d[~d.annotation.isin(['non-info','inconclusive'])]
        for n in [1,2]:
            a=sub[sub.votes.isin([n,3])]
            a1=a[a.votes==3]
            a2=a[a.votes==n]
            x=int(a1.positive.sum())
            y=int(a2.positive.sum())
            tables=[[x,len(a1)-x],[y,len(a2)-y]]
            weight=np.array([1.])
            informative=0
            expected=0
            overlap=0
            for g,group in a.groupby('gene'):
                N=len(group)
                K=int(group.positive.sum())
                R=int((group.votes==3).sum())
                if 0<R<N:
                    overlap+=1
                    if 0<K<N:informative+=1
                expected+=K*R/N
                weight=np.convolve(weight,hypergeom.pmf(np.arange(R+1),N,K,R))
            assert abs(weight.sum()-1)<1e-8
            # Two tails by probability ordering of the summed statistic
            print(mode,n,tables,"two-sided crude",round(float(fisher_exact(tables)[1]),6),
                  "overlap, informative genes",overlap,informative,'expected',round(expected,4),
                  'stratified upper, two-sided',round(float(weight[x:].sum()),6),
                  round(float(weight[weight<=weight[x]+1e-12].sum()),6))


def phial(root,summary):
    # Static JSON inspection. Do not execute any notebook cell.
    nb=json.loads((root/'ph17-TCGA_Cohort_Combined_-_PA.ipynb').read_text('utf-8'))
    print("Archived final output",nb['cells'][-1]['outputs'][0]['data']['text/plain'])
    samples=pd.read_csv(root/'ph17-sample_summary.txt',sep='\t',keep_default_na=False)
    tissues=pd.read_csv(root/'ph17-tissue_summary.txt',sep='\t',keep_default_na=False).set_index('CODE')
    assert samples.Individual.nunique()==len(samples)==8775
    sn=samples['SNV sample full']
    cn=samples['CNV sample full']
    assert all(sn.str[:12]==samples.Individual) and all(cn.str[:12]==samples.Individual)
    sn_hit=samples['# SNVs PA']>0
    cn_hit=samples['# CNVs PA']>0
    hit=sn_hit | cn_hit
    broader=hit | (samples['# SNVs BR']>0) | (samples['# CNVs BR']>0)
    for stem in ('SNVs','CNVs'):
        assert (samples['# '+stem]==samples['# '+stem+' PA']+samples['# '+stem+' BR']).all()
    assert (hit==(samples['# PA']>0)).all() and (broader==((samples['# PA']+samples['# BR'])>0)).all()
    expected=summary['actionability']['PHIAL']['type_to_N_labelPct_cases']
    assert set(tissues.index)==set(expected)==set(samples.CODE)
    for name,group in samples.groupby('CODE'):
        n,label,reconstructed=expected[name]
        assert len(group)==n==tissues.loc[name,'# Samples']
        outcomes=[]
        for w,col in [(sn_hit&~cn_hit,'SNV only'),(~sn_hit&cn_hit,'CNV only'),(sn_hit&cn_hit,'SNV and CNV')]:
            count=int(w[group.index].sum())
            assert count==tissues.loc[name,'# Samples w/ PA '+col]
            outcomes.append(count)
        total=sum(outcomes)
        assert total==int(hit[group.index].sum())==reconstructed==tissues.loc[name,'# Samples w/ PA']
        assert total*100//n==label
        print(name,n,'SNV/indel only, CNV only, both, union, broad',*outcomes,total,int(broader[group.index].sum()))
    for d in [12,15,16]:
        matched=sn.str[:d]==cn.str[:d]
        print('Barcode matching characters, pairs, PA, either',d,int(matched.sum()),int(hit[matched].sum()),int(broader[matched].sum()))
    print('Primary with metastatic, reverse',int(((sn.str[13:15]=='01')&(cn.str[13:15]=='06')).sum()),
          int(((sn.str[13:15]=='06')&(cn.str[13:15]=='01')).sum()))
    for key,b in [('PA',hit),('PA or BR',broader)]:
        groups=100*b.groupby(samples.CODE).mean()
        print(key,int(b.sum()),'percent, equal type mean, SD',*[round(float(v),6) for v in (100*b.mean(),groups.mean(),groups.std())])
    num=int(hit.sum())
    wide=int(broader.sum())
    for n in [8775,9079,9423,10295,10713]:
        print('Holding counts fixed, divisor',n,'percent',round(num*100/n,4),round(wide*100/n,4))
    for offset in [0,0.5]:
        trials=[n for n in range(1,20001) if int(num*100/n+offset)==52 and int(wide*100/n+offset)==65]
        print("Candidate common divisors",offset,len(trials),min(trials),max(trials))
    labels=summary['mutations']['S5E_annotated_or_blank']
    from scipy.stats import binomtest
    v=labels['Likely Neutral']
    ci=binomtest(v['other'],sum(v.values())).proportion_ci()
    print('Among likely neutral only',v['other'],sum(v.values()),'illustrative independent exact interval',
          round(float(ci.low),6),round(float(ci.high),6))


def extend(root, journal, summary):
    phial(root,summary)
    compare_labels(root, journal)
    check_groupings(audit(root))
