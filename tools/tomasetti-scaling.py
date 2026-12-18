"""Compare proposed power laws on the same Table S1 rows. Python 3.10+, offline.

Run python -I tools/tomasetti-scaling.py input.tsv results after running the
first review's reproduce.py with those same arguments. Input and corrections
are documented in reviews/pmid-25554788/r3l1c7-1/README.md.
"""
import csv
import hashlib
import io
import math
import sys
from pathlib import Path
from statistics import linear_regression


def read(path, expected, sep=','):
    raw = path.read_bytes()
    checksum = hashlib.sha256(raw).hexdigest()
    print(path.name, 'SHA256', checksum)
    if checksum != expected:
        raise ValueError('Use the pinned table and LF output of reproduce.py')
    return list(csv.DictReader(io.StringIO(raw.decode('utf-8')), delimiter=sep))


def compare(rows, name):
    # Regress each candidate log risk on log of the *printed* division count.
    # A constant of proportionality would shift only the fitted intercept.
    positive = [r for r in rows if r[3] > 0]
    for response in ['log10_p', 'log10_cumulative_hazard']:
        use = [r for r in positive if response == 'log10_p' or r[0] < 1]
        x = [math.log10(n) for p,n,s,d in use]
        y = [math.log10(p if response == 'log10_p' else -math.log1p(-p))
             for p,n,s,d in use]
        s_log = [math.log10(s) for p,n,s,d in use]
        d_log = [math.log10(d) for p,n,s,d in use]
        def slope(v):
            return linear_regression(x, v).slope
        model = [slope([s+k*d for s,d in zip(s_log,d_log)]) for k in (1, 2, 3)]
        for k,b in enumerate(model,1):
            if not math.isclose(b, slope(s_log)+k*slope(d_log), abs_tol=1e-12):
                raise ArithmeticError('Slope decomposition failed')
        yield [name,response,len(use),*(f'{b:.10f}' for b in
               [slope(y),slope(s_log),slope(d_log),*model])]


def main(source, output):
    raw = read(source, 'fbcd0cc033f364656a494d03ca35f56c8e20ee98cb650a04e8049f58455e98b5','\t')
    pooled = read(output/'pooled_25.csv', 'acd8763bc0c2527244418907534f22a412c0076228336fc97fbfbf17d0629a6d')
    diff = read(output/'pooling_diff.csv', '313f4dc99914d0d3f8c42000fd34929cad1595da77245f37b56b897aece98544')
    # Printed Table S1 takes precedence over the public transcription.
    original = {i:(float(r['Lifetime_cancer_incidence']),
                   {30:585000000,31:58500000}.get(i,int(r['LSCD'])),
                   864000 if i==9 else int(r['Total_Stem_Cells']),
                   float(r['Stem_cell_divisions_per_lifetime']))
                for i,r in enumerate(raw,1)}
    grouped = {int(r['id']):(float(r['p']),int(r['N']),*original[int(r['id'])][2:])
               for r in pooled}
    for pair in diff:
        a,b = int(pair['id_A']),int(pair['id_B'])
        if original[a][1:] != original[b][1:] or grouped[a] != (float(pair['p_v4']),*original[a][1:]):
            raise ValueError('Check the common N, s and d in the pooled pair')
        print(pair['population'],pair['p_v4'],pair['N_A'],pair['N_B'],pair['N_A_minus_N_B'])
    target = output/'scaling.csv'
    with target.open('w',encoding='ascii',newline='') as stream:
        out = csv.writer(stream,lineterminator='\n')
        out.writerow(['design','response','n','observed_slope','s_component','d_component',
                      's_d_slope','s_d2_slope','s_d3_slope'])
        for name,data in [('original',original),('pooled',grouped)]:
            for label,exclude in [('',set()),('_bone_total_only',{21,22,23,24}),
                                  ('_bone_sites_only',{20})]:
                out.writerows(compare([v for i,v in data.items() if i not in exclude],name+label))
    print('scaling.csv SHA256',hashlib.sha256(target.read_bytes()).hexdigest())


if __name__ == '__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
