"""Audit of Lawrence et al., Nature 2013. Run with python -I audit.py lawrence13 hodis.xlsx
No internet, external MATLAB execution, patient identifiers or sequence output.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from io import BytesIO
from zipfile import ZipFile
from collections import defaultdict
import subprocess
import re
import numpy as np
import xlrd
import fitz
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import false_discovery_control

from gp8data import load
from gp8neighbors import neighbors, backgrounds, tails
from gp8scores import scale, run, adjust
from gp8exact import confirm


def figure(root, sheet):
    d = fitz.open(root/'article.pdf')
    page = d[1]
    # Coordinates in PDF points from top left. Frame ticks span 10^-2 to 10^3.
    marks = page.get_drawings()
    frame = [o['rect'] for o in marks if o['type']=='f' and
             round(o['rect'].width,1)==473.2 and round(o['rect'].height,1)==134.2]
    assert len(frame)==1
    f = frame[0]
    print('Figure 1 frame',tuple(round(x,3) for x in f))
    def center(rect):
        return ((rect.x0+rect.x1)/2,(rect.y0+rect.y1)/2)
    def rate(y):
        return 10**(5*(f.y1-y)/f.height-2)
    dots = []
    bars = []
    for item in marks:
        r = item['rect']
        x,y = center(r)
        if not (f.x0<=x<=f.x1 and f.y0<y<f.y1):
            continue
        dim = round(r.width,1),round(r.height,1)
        if dim==(1.5,1.5) and item['type']=='fs':
            dots.append((x,y))
        if dim==(10.5,0.) and item['type']=='s':
            bars.append((x,y))
    bars.sort()
    xbars = np.array([x for x,_ in bars])
    plotted = defaultdict(list)
    for x,y in dots:
        i = np.argmin(abs(x-xbars))
        plotted[i].append(rate(y))
    source = defaultdict(list)
    for i in range(1,sheet.nrows):
        source[sheet.cell_value(i,0)].append(sheet.cell_value(i,3)/30)
    # Order given by the printed axis. Check independently against all group counts.
    labels = ['Rhabdoid tumor','Ewing Sarcoma','Thyroid','Acute myeloid leukemia',
              'Medulloblastoma','Carcinoid','Neuroblastoma','Prostate',
              'Chronic lymphocytic leukemia','Low-grade glioma','Breast','Pancreas',
              'Multiple myeloma','Kidney clear cell','Kidney papillary cell','Ovarian',
              'Glioblastoma multiforme','Cervical','Diffuse large B-cell lymphoma',
              'Head and neck','Colorectal','Esophageal adenocarcinoma','Stomach',
              'Bladder','Lung adenocarcinoma','Lung squamous cell carcinoma','Melanoma']
    assert len(bars)==len(labels)==len(source)==27
    errors = []
    print('Cancer type, all rows, dots, table median, bar per Mb, within-positive ratio')
    for i,name in enumerate(labels):
        pos = np.sort([v for v in source[name] if v>0])
        group = np.sort(plotted[i])
        assert len(group)==len(pos)
        errors.extend(abs(pos/group-1))
        print(name,len(source[name]),len(group),'%.5g %.5g %.5g'%(
            np.median(source[name]),rate(bars[i][1]),max(pos)/min(pos)))
    med = np.array([np.median(source[k]) for k in labels])
    est = np.array([rate(y)for _,y in bars])
    print('All dots, non-plottable zeros',len(dots),sheet.nrows-1-len(dots))
    print('Max relative difference using sorted points within each labelled group %.7f'%max(errors))
    print('Max relative median difference %.7f'%max(abs(med/est-1)))
    print('Span of medians, source and plotted %.5g %.5g'%(med.max()/med.min(),est.max()/est.min()))
    print('Most extreme positive individual ratio',max(max(x) for x in source.values())/
          min(y for x in source.values() for y in x if y>0))
    assert max(errors)<.006 and max(abs(med/est-1))<.005


def historical(root,wb,example):
    def key(s):
        return '-'.join(str(s).replace('_','-').split('-')[1:3])
    with ZipFile(root/'LUSC.MutSigCV.input.data.v1.0.zip') as f:
        names = f.open('LUSC.coverage.txt').readline().decode().strip().split('\t')[3:]
        cols = ['Hugo_Symbol','is_coding','is_silent','categ','Tumor_Sample_Barcode','Start_position']
        rows = pd.read_csv(f.open('LUSC.maf'),sep='\t',usecols=cols,keep_default_na=False)
    coding = rows[(rows.is_coding==1)&(rows.is_silent==0)]
    for gene in ['OR2G6','CUL3','HLA-A','RB1']:
        part = coding.loc[coding.Hugo_Symbol==gene]
        grouped = list(part.groupby('Tumor_Sample_Barcode'))
        print(gene,'rows, subjects, multi-hit sets (categories, bp apart)',len(part),len(grouped),
              [(sorted(xs.categ),int(xs.Start_position.max()-xs.Start_position.min()))
               for _,xs in grouped if len(xs)>1])
    names = {key(s)for s in names}
    present = {key(s)for s in rows.Tumor_Sample_Barcode}
    s2 = wb.sheet_by_name('Table S2')
    lung = {key(s2.cell_value(i,1)):(i+1,s2.cell_value(i,2),s2.cell_value(i,3))
            for i in range(1,s2.nrows)if s2.cell_value(i,0)=='Lung squamous cell carcinoma'}
    print('Lung rows in S2, matched to coverage, matched to calls',len(lung),len(names & lung.keys()),len(present & lung.keys()))
    print('S2 extra row, assay and coding count',[lung[s]for s in lung.keys()-names])
    print('Among coverage matches, S2 genome and exome labels',sum(lung[s][1]=='genome' for s in names),sum(lung[s][1]=='exome' for s in names))
    print('Coverage-only S2 row, assay and coding count',[lung[s]for s in names-present])
    with ZipFile(root/'tcga-lusc.zip') as f:
        table = load_workbook(BytesIO(f.read('data.file.S7.1.p16.alterations.xlsx')),read_only=True,data_only=True)
        subjects = [key(r[0])for r in table.worksheets[0].iter_rows(min_row=2,values_only=True)if r[0]]
        table.close()
    print('TCGA 2012 S7.1 participant keys, unique, overlapping',len(subjects),len(set(subjects)),len(set(subjects)&names))
    s7b = wb.sheet_by_name('Table S7b')
    paper = {s7b.cell_value(i,1) for i in range(10,50) if s7b.cell_value(i,9)<=.1}
    print('S7b standard hits',sorted(paper))
    orig = set(example.index[example.q<=.1])
    assert orig==paper and len(orig)==s7b.cell_value(8,9)
    for sheet,col in [('Table S7a','p'),('Table S7b','q')]:
        h = wb.sheet_by_name(sheet)
        published = pd.Series({h.cell_value(i,1):h.cell_value(i,9) for i in range(10,50)})
        val = example[col].loc[published.index]
        rounded = val.map(lambda n:float(format(n,'.2g')))
        print(sheet,'example matching to two significant figures',int((rounded==published).sum()),'of',len(val),
              'unmatched',','.join(published.index[rounded!=published]))
        if col=='q':
            print('Three relevant indicators',[(s,published[s],val[s])for s in ['RB1','OR2G6','CUL3']])
    print('S7b row 9, MutSig1.0, three MuSiC test totals',s7b.row_values(8)[3:7])
    gd = pd.read_csv(root/'gdac-sig_genes.tsv',sep='\t',index_col=0,keep_default_na=False,na_values=['NaN'])
    people = pd.read_csv(root/'gdac-patients.counts_and_rates.tsv',sep='\t',index_col=0,keep_default_na=False)
    people.index = people.index.map(key)
    print('GDAC 2015 v0.9 people, unique, overlapping, genes',len(people),len(set(people.index)),
          len(set(people.index)&names),len(gd))
    print('GDAC coding count on coverage-only row',people.loc[list(names-present),'n_coding'].tolist())
    print('Sums of nonsilent calls, flank calls and max neighbors, example',
          example.n_nonsilent.sum(),example.n_noncoding.sum(),example.nnei.max(),
          'GDAC',gd.nnon.sum(),gd.nflank.sum(),gd.nnei.max())
    later = set(gd.index[gd.q<=.1])
    print('Later calls, in common, 2013 only, GDAC only',len(later),len(orig&later),sorted(orig-later),sorted(later-orig))
    for g in sorted(orig^later):
        print(g,'example q %.7g, GDAC q %.7g'%(example.q[g],gd.q[g]))
    for label,table in [('example',example),('GDAC',gd)]:
        q = false_discovery_control(table.p.to_numpy())
        print(label,'BH from available precision, disagreements at .1',
              ((q<=.1)!=(table.q.to_numpy()<=.1)).sum())
    return orig


def melanoma(wb,other):
    import hashlib
    import warnings
    assert hashlib.sha256(other.read_bytes()).hexdigest()=='a6dbef08f6f3b579c996836eab1c7ab4c2b1c9a4d29a3b63f283ae5348d77ce4'
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unknown extension is not supported.*')
        book=load_workbook(other,read_only=True,data_only=True)
        sample=[str(r[0]) for r in book['TABLE S1A'].iter_rows(min_row=6,values_only=True)if r[0]]
        book.close()
    labels={wb.cell_value(i,1):wb.cell_value(i,2)for i in range(1,wb.nrows)
            if wb.cell_value(i,0)=='Melanoma'}
    def key(n):
        # Starting with the same numbered series, harmonise the tumour prefix
        # on three sources, assay tokens, separators and baseline suffix.
        t=re.sub('^MEL-(?=JWCI|MA-|UKRV)','',n.upper())
        return re.sub('[^A-Z0-9]','',t.replace('WGS','').replace('_PRE',''))
    prev=set(map(key,sample))
    now=set(map(key,labels))
    print('S0 affiliations plus datasets as though disjoint',sum([1647,956,299,81,63,23,9,5,5]))
    print('Hodis S1A and Lawrence S2 melanoma. Unique keys, intersections as printed, upper case, harmonised',
          len(prev),len(now),len(set(sample)&labels.keys()),len(set(map(str.upper,sample))&set(map(str.upper,labels))),len(prev&now))
    assert len(prev)==len(now)==len(prev&now)==121
    print('Of matched S2 entries, labelled genome',sum(v=='genome' for v in labels.values()))


def extra(cov, T, y, counts, bases, neighbors0, obs, scales, runs):
    # Distinguish moving all equal distances from moving one undefined neighborhood.
    from gp8scores import project, tail
    from gp8neighbors import backgrounds
    import numpy as np
    g = cov.index.get_loc('NOTCH2NL')
    weights,exposure = scales
    assert cov.iloc[g].isna().all()
    ref = runs[0][:,0].copy()
    reversed0 = neighbors0.copy()
    reversed0[g]=np.arange(len(cov)-1,len(cov)-51,-1)
    reverse = backgrounds(reversed0,counts,bases)
    print('Only NOTCH2NL. Forward and reverse background',obs[g].tolist(),reverse[g].tolist())
    for name,fit in [('forward',obs[g]),('reverse',reverse[g]),
                    ('self only',[0,counts[g,1:].sum(),bases[g,1:].sum()])]:
        m,s,o,*rest=project(T[g],y[g],fit[1],fit[2],weights,exposure,0)
        p,_=tail(m,s,o/1.25,1000)
        ref[g]=p
        q=adjust(ref)
        print(name,'p %.8g, q %.8g, calls %d'%(p,q[g],sum(q<=.1)))
    rng = np.random.default_rng(23770567)
    trial = 5000
    # Relabel center as row 0 for simulated orders, remaining rows once each.
    picks = np.vstack([rng.choice(len(cov)-1,size=50,replace=False) for i in range(trial)])
    picks += picks>=g
    spare = np.tile(np.r_[counts[g],bases[g]],(trial,1))
    # Append the real rows. Each simulated center addresses only real rows.
    layouts = np.vstack([picks+trial,neighbors0+trial])
    fit = backgrounds(layouts,np.vstack([spare[:,:3],counts]),np.vstack([spare[:,3:],bases]))[:trial]
    unique,ind = np.unique(fit,axis=0,return_inverse=True)
    ind=ind.ravel()
    ta = np.repeat(T[g:g+1],len(unique),axis=0)
    ya = np.repeat(y[g:g+1],len(unique),axis=0)
    ps = run(np.arange(len(unique)),ta,ya,unique,weights,exposure,0,1000)[:,0][ind]
    # Solve BH rejection boundary with one arbitrary inserted p. The maximum
    # passing rank when the inserted value is zero is the highest possible.
    ref[g]=0.
    k = np.count_nonzero(adjust(ref)<=.1)
    print('Random tie orders, one gene only. total, unique backgrounds, calls',
          trial,len(unique),sum(ps<=.1*k/len(cov)),
          'raw-p boundary %.8g'%(.1*k/len(cov)))
    # Keep rate estimates fixed, and remove one of the two adjacent observed
    # events in this subject for a conditional score-only diagnostic.
    for name in ['OR2G6','CUL3']:
        i = cov.index.get_loc(name)
        idx, = np.flatnonzero(y[i].sum(axis=0)>1)
        for c in np.flatnonzero(y[i,:,idx]):
            obs1 = y[i].copy()
            obs1[c,idx] -= 1
            line = []
            for mode in (0,1,2):
                m,s,o,*rest = project(T[i],obs1,obs[i,1],obs[i,2],weights,exposure,mode)
                pv = runs[mode][:,0].copy()
                pv[i] = tail(m,s,o/1.25,1000)[0]
                line.append('%.6g'%adjust(pv)[i])
            print('Conditional omit one observed category',c+1,name,'three q values',' '.join(line))


def paired(cov, T, y, Nall, nall, obs, runs):
    # One targeted perturbation. No silent or noncoding background count
    # changes. Refresh the category and subject margins and all gene tests.
    i = cov.index.get_loc('OR2G6')
    s, = np.flatnonzero(y[i].sum(0)>1)
    assert y[i,3,s]==y[i,6,s]==1 and y[i,:,s].sum()==2
    original = runs[0]
    for c in [3,6]:
        reduced = y.copy()
        totals = nall.copy()
        reduced[i,c,s] -= 1
        totals[c,s] -= 1
        vals = run(np.arange(len(cov)),T,reduced,obs,*scale(Nall,totals),0,1000)
        q = adjust(vals[:,0])
        print('Complete refit omitting one category',c+1,'OR2G6 call. Scores %.8g -> %.8g, p %.8g -> %.8g, q %.8g -> %.8g'%(
              original[i,2],vals[i,2],original[i,0],vals[i,0],adjust(original[:,0])[i],q[i]))
        print('Passing list',','.join(sorted(cov.index[q<=.1])))
    # Test every OR2G6 row once, keeping category and subject rates fixed.
    # The two deletions from the multi-hit sample also receive full refits above.
    g = cov.index.get_loc('OR2G6')
    rows = np.argwhere(y[g])
    assert y[g].sum()==len(rows)==18
    f = obs[g]
    from gp8scores import project,tail
    effects = []
    ref = original[:,0].copy()
    for c,s in rows:
        tmp = y[g].copy()
        tmp[c,s] -= 1
        m,t,u,*_ = project(T[g],tmp,f[1],f[2],*scale(Nall,nall),0)
        ref[g]=tail(m,t,u/1.25,1000)[0]
        effects.append((c+1,u,adjust(ref)[g]))
    print('One-row omissions for OR2G6 at fixed margins, ordered by adjusted result')
    print('category, score before effect-size adjustment, q')
    for c,score,q in sorted(effects,key=lambda x:x[2]):
        print(c,'%.7g %.7g'%(score,q))
    print('Passing at .10',sum(q<=.10 for c,score,q in effects))


def main(root):
    book = root/'NIHMS471461-supplement-3.xls'
    wb = xlrd.open_workbook(book,on_demand=True)
    print('FIGURE AND INPUT CHECKS')
    figure(root,wb.sheet_by_name('Table S2'))
    melanoma(wb.sheet_by_name('Table S2'),Path(sys.argv[2]))
    data=load(root)
    cov,expected,T,y,bases,counts,Nall,nall=data
    list11 = historical(root,wb,expected)
    order = neighbors(cov)
    assert all(len(set(row))==50 and i not in row for i,row in enumerate(order))
    obs = backgrounds(order,counts,bases)
    alt = backgrounds(order,counts,bases,True)
    gt = expected[['nnei','x','X']].to_numpy()
    print('Exactly matched archived neighbor, event and opportunity counts',int(np.all(obs==gt,axis=1).sum()))
    assert np.array_equal(obs,gt)
    bad = cov.isna().all(axis=1)
    print('No feature available, with at least one neighbor',bad.sum(),(bad&(obs[:,0]>0)).sum())
    print('First choices for NOTCH2NL, original and reversed',
          list(cov.index[order[cov.index.get_loc('NOTCH2NL'),:5]]),list(cov.index[-5:][::-1]))
    print('Inclusive upper tail changed fits, median sizes',
          np.count_nonzero((alt!=obs).any(1)),np.median(obs[:,0]),np.median(alt[:,0]))
    print('Changed members among 11',sorted(set(cov.index[(obs!=alt).any(1)])&list11))
    i=cov.index.get_loc('FBXW7')
    h=order[i,obs[i,0]]
    args = [int(v) for g in (h,i) for v in (counts[g,1:].sum(),bases[g,1:].sum())]
    f,pmf=tails(*args)
    print('FBXW7, original/alternate fits, first stop, neighbor then center',obs[i].tolist(),alt[i].tolist(),cov.index[h],args,
          'Q %.8g, inclusive %.8g'%(2*min(f,1-f),min(1.,2*min(f,1-f+pmf))))
    scales = scale(Nall,nall)
    print('RECONSTRUCTED SIGNIFICANCE LISTS')
    watch = ['OR2G6','CUL3','RB1','HLA-A','FBXW7','PIK3CA','NOTCH1','NOTCH2NL']
    idx = np.arange(len(cov))
    def compare(label,fit,mode,bins=1000,A=T,B=y,scale_pair=scales):
        r = run(idx,A,B,fit,*scale_pair,mode,bins)
        q = adjust(r[:,0])
        assert np.allclose(q,false_discovery_control(r[:,0]),rtol=1.e-10,atol=1.e-12)
        assert np.max(r[:,-1])<1.e-10
        assert np.max(abs(r[:,0]-r[:,1]))<1.e-9
        passing = set(cov.index[q<=.1])
        print(label, 'bins',bins,'passes',len(passing),'added',sorted(passing-list11),'lost',sorted(list11-passing))
        print(' '.join('%s=%.7g'%(name,q[cov.index.get_loc(name)])for name in watch))
        if label=='Single':
            assert passing==list11
            print('All leading-category events by gene-person, first position is')
            print('ID 7 alone, ID 7 with another, other with ID 7 second, top numeric rank (all)')
            print(r[:,4:8].sum(axis=0).astype(int).tolist())
            print('Top rank is not ID 7',int(r[:,3].sum()),'of',A.shape[0]*A.shape[2])
            dx = abs(r[:,0]-expected.p.to_numpy())
            print('Absolute p difference median %.7g max %.7g'%(np.median(dx),dx.max()))
            print('Number within 1e-6, 1e-5, 1e-4, 1e-3 of archived',
                  [int((dx<=tol).sum()) for tol in (1.e-6,1.e-5,1.e-4,1.e-3)])
        return r
    runs = [compare(l,obs,m) for m,l in enumerate(['Single','Leading ID','Leading rank'])]
    confirm(watch,data,obs,runs)
    compare('Either retained position ID 7',obs,3)
    compare('No boost',obs,4)
    compare('Inclusive upper tail alone',alt,0)
    compare('Inclusive and leading ID',alt,1)
    extra(cov,T,y,counts,bases,order,obs,scales,runs)
    paired(cov,T,y,Nall,nall,obs,runs)
    for m,l in enumerate(['Single','Leading ID','Leading rank']):
        compare(l,obs,m,4000)
    print('RETAIN COVERAGE ONLY, ASSUMING ZERO CALLS')
    _,_,T2,y2,bases2,counts2,cover2,calls2=load(root,drop_empty=False)
    compare('All coverage columns',backgrounds(order,counts2,bases2),0,1000,T2,y2,scale(cover2,calls2))
    print('WORKBOOK AND METHOD CHECKS')
    print(subprocess.check_output([sys.executable,'-I','-X','utf8',str(Path(__file__).with_name(
          'gp8workbook.py')),str(book)],encoding='utf-8').strip())


if __name__=='__main__':
    main(Path(sys.argv[1]))
