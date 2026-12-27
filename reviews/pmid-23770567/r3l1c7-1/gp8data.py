"""Read only aggregate count inputs from the Broad example and GenePattern output.
No external code is run and no participant labels or sequences are emitted.
"""
import csv
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile
from collections import Counter

import numpy as np
import pandas as pd


def load(root, drop_empty=True):
    truth = pd.read_csv(root/'gp-2019-data.tsv',sep='\t',index_col=0,keep_default_na=False,na_values=['NaN'])
    with ZipFile(root/'LUSC.MutSigCV.input.data.v1.0.zip') as files:
        cov = pd.read_csv(files.open('gene.covariates.txt'),sep='\t',index_col=0,
                          keep_default_na=False,na_values=['NaN'])
        muts = pd.read_csv(files.open('LUSC.maf'),sep='\t',keep_default_na=False,
                           usecols=['Hugo_Symbol','is_coding','is_silent','categ','Tumor_Sample_Barcode'])
        file = files.open('LUSC.coverage.txt')
        header = file.readline().decode().strip().split('\t')
        names = header[3:]
        table = pd.read_csv(file,sep='\t',names=header,
                            dtype={k:np.int32 for k in names},keep_default_na=False)
    print('Source inputs. Genes, mutation rows, coverage rows, coverage subjects',
          len(cov),len(muts),len(table),len(names))
    assert len(set(names))==len(names) and truth.index.is_unique and cov.index.is_unique
    assert set(truth.index)==set(cov.index)
    expected = truth.loc[cov.index]
    print('Gene covariates equal by symbol',
          np.allclose(cov.to_numpy(),expected[cov.columns].to_numpy(),equal_nan=True))
    ids = muts.Tumor_Sample_Barcode.str.replace('-Tumor$','',regex=True).str.replace('-','_',regex=False)
    print('Distinct subjects in call file, missing from coverage, missing from calls',
          len(set(ids)),len(set(ids)-set(names)),len(set(names)-set(ids)))
    assert set(ids)<=set(names) and set(muts.Hugo_Symbol)<=set(cov.index)
    setids = set(ids)
    order = [nm for nm in names if not drop_empty or nm in setids]
    print('Coverage by zone over the 178 columns')
    print('Zone counts',table.zone.value_counts().to_dict())
    print('All-sample, matched-only and archived sums, using the seventh coverage category as total')
    G = len(cov)
    P = len(order)
    idx = cov.index.get_indexer(muts.Hugo_Symbol)
    cat = muts.categ.to_numpy()-1
    who = pd.Index(order).get_indexer(ids)
    kind = np.where(muts.is_coding, np.where(muts.is_silent,1,0),2)
    assert min(idx)>=0 and min(cat)==0 and max(cat)==6 and min(who)>=0
    Nall = np.zeros((7,P),dtype=np.int64)
    nall = np.zeros_like(Nall)
    np.add.at(nall,(cat,who),1)
    npages = np.zeros((G,7,P),np.int32)
    nobs = np.zeros((G,7,P),np.int16)
    counts = np.zeros((G,3),np.int64)
    bases = np.zeros_like(counts)
    np.add.at(counts,(idx,kind),1)
    sel = kind==0
    np.add.at(nobs,(idx[sel],cat[sel],who[sel]),1)
    extra = list(set(names)-set(ids))
    for j,zone in enumerate(['nonsilent','silent','flank']):
        label = 'noncoding' if j==2 else zone
        tab = table[table.zone==zone]
        if not len(tab) and zone=='flank':
            tab = table[table.zone=='noncoding']
        assert len(tab)==7*G
        for i in range(7):
            part = tab[tab.categ==i+1].set_index('gene').loc[cov.index]
            block = part[order].to_numpy()
            Nall[i] += block.sum(axis=0,dtype=np.int64)
            if j==0:
                npages[:,i] = block
            if i==6:
                bases[:,j] = block.sum(axis=1,dtype=np.int64)
                full = part[names].to_numpy().sum(axis=1,dtype=np.int64)
                reference = expected['N_'+label].to_numpy()
                print(label,full.sum(dtype=np.int64),bases[:,j].sum(),int(reference.sum()),
                      'match by gene full, selected',
                      (full==reference).sum(),(bases[:,j]==reference).sum(),
                      'omitted coverage',int(part[extra].to_numpy().sum()))
        print(label,'gene level mutation totals matching',
              (expected['n_'+label].to_numpy()==counts[:,j]).sum(),'of',G)
    print('Sample count used',P,'positive mutation counts with zero assigned coverage',
          int(((npages==0)&(nobs>0)).sum()))
    return cov,expected,npages,nobs,bases,counts,Nall,nall


if __name__=='__main__':
    import sys
    load(Path(sys.argv[1]))
