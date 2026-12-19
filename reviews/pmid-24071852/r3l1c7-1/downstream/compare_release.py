"""Numerical comparison on public GDC files only. No sample identifiers exported."""
import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd
import numpy as np

# Files listed at https://gdc.cancer.gov/about-data/publications/pancan-aneuploidy
files = {
    'input.seg': ('00a32f7a-c85f-4f86-850d-be53973cbc4d',
                  'dd27bcf0068a537ec052653d4a856a85e5e47b2471196e846dee138758be4504'),
    'isar.seg': ('74abec30-668d-45ef-b1e3-ff49e8f132c7',
                 '43b50b510a8f0fe5d67f3b2df9912dcc46236d0cde94306500b6635e37c3f0ed'),
    'absolute.tsv': ('4f277128-f793-4354-a13d-30cc7fe9f6b5',
                     'f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd')
}

def load(src,name):
    path=src/name
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):
            h.update(chunk)
    if h.hexdigest()!=files[name][1]:
        raise ValueError('Wrong file version: '+name)
    return pd.read_csv(path,sep='\t',float_precision='round_trip')

def count(mask):
    return int(np.count_nonzero(mask))

def compare(src):
    raw=load(src,'input.seg')
    out=load(src,'isar.seg')
    calls=load(src,'absolute.tsv')
    keys=['Sample','Chromosome','Start','End','Num_Probes']
    # Numeric coordinates/probe counts (including decimal zeros). No truncation of sample ID.
    for table in (raw,out):
        assert not table.isna().any().any()
        for k in keys[1:]:
            assert (table[k]%1==0).all()
            table[k]=table[k].astype('int64')
    x=out.merge(raw,on=keys,how='left',validate='1:1',suffixes=('_out','_in'))
    assert x.Segment_Mean_in.notna().all()
    x=x.merge(calls[['sample','purity','ploidy']],how='left',left_on='Sample',right_on='sample',validate='m:1')
    used=(x.purity>0)&(x.ploidy>0)
    missing=x[~used]
    v=x[used]
    assert v.purity.max()<=1
    a=v.purity.to_numpy()
    t=v.ploidy.to_numpy()
    R=np.exp2(v.Segment_Mean_in.to_numpy())
    out_log=v.Segment_Mean_out.to_numpy()
    observed=np.exp2(out_log)
    D=a*t+2*(1-a)
    required=(D*R-2*(1-a))/(a*t)
    printed=R/a-2*(1-a)/(a*t)
    # The empirical floor was inferred by inspecting discrepancies, not specified in 2013.
    floor=0.00005
    def err(formula):
        return np.abs(np.log2(np.maximum(floor,formula))-out_log)
    correct_error=err(required)
    print_error=err(printed)
    tol=1e-7
    informative=(a!=1)&(t!=2)&(required>floor)
    results=dict(original_segments=len(raw),release_segments=len(x),release_samples=x.Sample.nunique(),
                 usable_segments=len(v),usable_samples=v.Sample.nunique(),
                 missing_segments=len(missing),missing_samples=missing.Sample.nunique(),
                 without_key=int(missing['sample'].isna().sum()),
                 missing_unchanged=count(missing.Segment_Mean_in==missing.Segment_Mean_out),
                 inferred_floor=floor,at_floor=count(required<=floor),nonpositive=count(required<=0),
                 log2_tolerance=tol,required_matches=count(correct_error<tol),printed_matches=count(print_error<tol),
                 printed_common_floor=count((required<=floor)&(printed<=floor)),
                 coincident_above_floor=count(((a==1)|(t==2))&(required>floor)),
                 informative=count(informative),informative_samples=v.Sample[informative].nunique(),
                 required_informative=count(informative&(correct_error<tol)),
                 printed_informative=count(informative&(print_error<tol)),
                 all_correct_log2_error_under_1e_9=bool(np.max(correct_error)<1e-9),
                 raw_formula_above_floor=count((required>floor)&(correct_error<tol)))
    # Compare directions against the observed file in linear units. These are hypothetical
    # contrasts, without GISTIC, event calling, thresholds from the study or biological labels.
    for gap in (.01,.10,.30):
        def total(mask):
            return {'segments':count(mask),'samples':v.Sample[mask].nunique()}
        results['margin_%.2f'%gap]=dict(
            released_lower_printed_higher=total((observed<1-gap)&(printed>1+gap)),
            released_higher_printed_lower=total((observed>1+gap)&(printed<1-gap)))
    assert results['required_matches']==len(v)
    assert results['printed_matches']==results['printed_common_floor']+results['coincident_above_floor']
    assert results['printed_informative']==0
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('result',type=Path)
    args=p.parse_args()
    s=json.dumps(compare(args.source),indent=2,default=int)
    print(s)
    args.result.write_text(s+'\n',encoding='utf8',newline='\n')
