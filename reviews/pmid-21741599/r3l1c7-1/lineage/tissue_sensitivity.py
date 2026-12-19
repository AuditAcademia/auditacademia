"""Exploratory tissue-composition sensitivity using public GSE46517.

Python 3.10 or newer with numpy, pandas, requests, scipy and statsmodels.
Run python tissue_sensitivity.py. Cached GEO inputs go in tmp/ next to this file.
Otherwise the script downloads two public files. Only aggregate results are exported.
This tests a related dataset. The precise historical sample list is unknown.
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import scipy
from scipy.stats import spearmanr
import statsmodels
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parent
GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/'
MATRIX = 'series/GSE46nnn/GSE46517/matrix/GSE46517_series_matrix.txt.gz'
ANNOT = 'platforms/GPLnnn/GPL96/annot/GPL96.annot.gz'
GENES = {'ACP5', 'FSCN1', 'HOXA1', 'HSF1', 'NDC80', 'VSIG4'}
KEYS = {'tissue type': 'tissue', '% inflammatory cells': 'inflam',
        '% melanoma cells': 'mel', 'patient id': 'patient', 'organ': 'organ'}


def public_file(relative_url):
    file = ROOT / 'tmp' / relative_url.rsplit('/', 1)[1]
    if not file.exists():
        response = requests.get(GEO + relative_url, timeout=90)
        response.raise_for_status()
        content = gzip.decompress(response.content)
        file.parent.mkdir(exist_ok=True)
        file.write_bytes(response.content)
    else:
        content = gzip.decompress(file.read_bytes())
    print(GEO + relative_url, 'uncompressed SHA256', hashlib.sha256(content).hexdigest())
    return io.StringIO(content.decode('latin1'))


def load_data():
    # Retain all probes mapped to a single target symbol in GPL96.
    annot = csv.reader(public_file(ANNOT), delimiter='\t', quoting=csv.QUOTE_NONE)
    hdr = next(row for row in annot if row and row[0] == 'ID')
    gi = hdr.index('Gene symbol')
    probes = {r[0]: r[gi] for r in annot if len(r) > gi and r[gi] in GENES}
    assert set(probes.values()) == GENES and len(probes) == 8
    vals, samples, meta = {}, [], []
    for row in csv.reader(public_file(MATRIX), delimiter='\t'):
        if not row:
            continue
        k, *xs = row
        if k == '!Series_platform_id':
            assert xs == ['GPL96']
        elif k == '!Sample_geo_accession':
            samples = xs
            meta = [dict() for _ in xs]
        elif k == '!Sample_characteristics_ch1':
            for rec, s in zip(meta, xs, strict=True):
                key, _, value = s.partition(': ')
                if key in KEYS:
                    rec[KEYS[key]] = value
        elif k == '!Sample_supplementary_file':
            for rec, s in zip(meta, xs, strict=True):
                rec['cel'] = s.lower().endswith('.cel.gz')
        elif k == 'ID_REF':
            assert samples == xs
        elif k in probes:
            raw = np.asarray(xs, dtype=float)
            assert np.all(np.isfinite(raw)) and raw.min() > 0
            # Values in the series matrix are on a positive, non-log scale.
            vals[k] = np.log2(raw)
    assert len(samples) == len(set(samples)) == 121 and set(vals) == set(probes)
    df = pd.DataFrame(meta, index=samples).join(pd.DataFrame(vals, index=samples))
    df = df[df.tissue.isin(['Primary Melanoma', 'Metastatic Melanoma'])].copy()
    df['met'] = (df.tissue == 'Metastatic Melanoma').astype(int)
    df['unit'] = ('reported_id_' + df.patient).fillna(df.index.to_series())
    df[['mel', 'inflam']] = df[['mel', 'inflam']].astype(float)
    assert df.groupby('met').size().tolist() == [31, 73]
    assert df.groupby('met').patient.count().tolist() == [0, 52]
    assert df.patient.nunique() == 40
    assert df['cel'].equals(df[['mel', 'inflam']].notna().all(axis=1))
    assert df.groupby('unit').met.nunique().max() == 1
    return df, probes


def collapse(df):
    # Average log2 expression and percentages within reported patient IDs.
    # Without an ID the unit remains a specimen. Never infer IDs from titles.
    return df.groupby('unit').mean(numeric_only=True).reset_index(drop=True)


def fit_probe(data, outcome, covariates):
    # HC3 intervals use a residual t reference. These are nominal, exploratory bounds.
    x = sm.add_constant(data[['met', *covariates]], has_constant='add')
    fit = sm.OLS(data[outcome], x).fit(cov_type='HC3', use_t=True)
    beta = fit.params['met']
    lo, hi = fit.conf_int().loc['met']
    return {'log2_diff': beta, 'ratio': 2**beta, 'lo95': 2**lo, 'hi95': 2**hi,
            'inflam_log2_per_10pp': fit.params.get('inflam', np.nan) * 10,
            'mel_log2_per_10pp': fit.params.get('mel', np.nan) * 10}


def main():
    print('numpy', np.__version__, 'pandas', pd.__version__, 'scipy', scipy.__version__,
          'statsmodels', statsmodels.__version__)
    df, probes = load_data()
    complete = df.dropna(subset=['inflam', 'mel'])
    skin = complete[(complete.met == 0) | (complete.organ == 'skin')]
    known = complete[complete.met == 1].patient.value_counts()
    print('Annotated metastases, specimens per known ID:', known.value_counts().to_dict())
    print('Annotated metastatic sites:', complete[complete.met == 1].organ.value_counts().to_dict())
    print('Primary samples and unannotated metastases lack IDs.')
    print('Median and range, specimen counts before collapsing and units after:')
    print(complete.groupby('met')[['mel', 'inflam']].agg(['count', 'median', 'min', 'max']))
    by_id = collapse(complete)
    print(by_id.groupby('met')[['mel', 'inflam']].agg(['count', 'median', 'min', 'max']))
    for m, part in by_id.groupby('met'):
        print('Melanoma and inflammatory percentage correlation, met =', m,
              part['mel'].corr(part['inflam']))
    subsets = {'all_specimens': df, 'annotated_specimens': complete,
               'annotated_collapsed': by_id, 'skin_met_collapsed': collapse(skin)}
    results, associations = [], []
    for label, data in subsets.items():
        counts = data.groupby('met').size().tolist()
        adjustments = [[], ['inflam'], ['mel'], ['inflam', 'mel']] if 'collapsed' in label else [[]]
        for probe, gene in sorted(probes.items(), key=lambda x: (x[1], x[0])):
            for adjust in adjustments:
                results.append({'gene': gene, 'probe': probe, 'subset': label,
                                'n_primary': counts[0], 'n_met': counts[1],
                                'adjustment': '+'.join(adjust) or 'none',
                                **fit_probe(data, probe, adjust)})
            if 'collapsed' in label:
                for m, sub in data.groupby('met'):
                    associations.append({'gene': gene, 'probe': probe, 'subset': label,
                                         'tissue': 'metastatic' if m else 'primary', 'n': len(sub),
                                         'rho_inflam': spearmanr(sub[probe], sub.inflam).statistic,
                                         'rho_melanoma': spearmanr(sub[probe], sub.mel).statistic})
    res = pd.DataFrame(results)
    # Suppress intervals where repeat specimens would count as independent units.
    res.loc[res.subset.str.endswith('_specimens'), ['lo95', 'hi95']] = np.nan
    res.to_csv(ROOT / 'tissue_contrasts.csv', index=False, float_format='%.7g', lineterminator='\n')
    pd.DataFrame(associations).to_csv(ROOT / 'tissue_rank_checks.csv', index=False,
                                     float_format='%.7g', lineterminator='\n')
    print(res[res.gene.isin(['ACP5', 'VSIG4'])].round(4).to_string(index=False))
    print('Ratios compare metastases with primaries. Nominal intervals are exploratory,')
    print('conditional on independence of unlinked primary specimens and reported IDs.')


if __name__ == '__main__':
    main()
