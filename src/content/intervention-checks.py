"""Audit Academia | Three intervention comparisons | Python 3.10+, numpy, scipy, openpyxl.

Run this script with Parreno Supplementary Table 6 as its only argument.
The remaining inputs are transcribed aggregate results. No individual clinical
outcomes or paired karyotypes are available. All contrasts are descriptive
unless a sampling model is given explicitly. Outputs are printed as JSON.
"""
import hashlib
import itertools
import json
import numpy as np
from pathlib import Path
import statistics as stats
import sys
import openpyxl
from scipy.stats import mannwhitneyu, ttest_ind_from_stats, fisher_exact, binomtest

def tissue_areas(path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == '6c18d66a1a9b3d98c936beb585ceed5a943c9f00639a02f8b530c952961d7571'
    sheet = openpyxl.load_workbook(path, data_only=True, read_only=True)['Fig1e']
    data = list(sheet.values)
    assert len(data) == 34
    cols = [list(col) for col in list(zip(*data[4:]))[1:]]
    assert len(cols) == 4 and all(len(c) == 30 for c in cols)
    def compare(x, y):
        # R default two-sided Wilcoxon rank sum uses a normal approximation
        # with tie and continuity corrections when values are tied.
        tied = len(set(x+y)) < len(x+y)
        method = 'asymptotic' if tied else 'exact'
        u, p = mannwhitneyu(x, y, method=method, use_continuity=True, alternative='two-sided')
        wins = sum(a > b for a in y for b in x)
        ties = sum(a == b for a in y for b in x)
        assert 2*u == 2*(len(x)*len(y)-wins)-ties
        return dict(method=method, u=float(u), p=float(p), pairs=len(x)*len(y),
                    larger=wins, ties=ties, median_ratio=stats.median(y)/stats.median(x))
    comparisons = [compare(cols[i], cols[j]) for i,j in [(0,1),(0,2),(0,3),(2,3)]]
    assert [format(x['p'],'.0e') for x in comparisons] == ['4e-07','3e-11','2e-15','3e-04']
    assert cols[2][0] == cols[2][1] == 163926.911
    return dict(sheet=sheet.title, labels=data[3][1:], medians=list(map(stats.median,cols)),
                order=['control_constant','control_day9','control_day11','day9_day11'],
                comparisons=comparisons, omit_one_equal_area=compare(cols[0],cols[2][1:]))

def possibilities(fusions,satellites,aneuploidy):
    # Extended Data 2d. Columns are counts of nuclei with 0, 1 or 2 events.
    # Unobserved pairing across the three margins can change the variance.
    # Enumerate every arrangement up to permutations of indistinguishable rows.
    assert sum(fusions)==sum(satellites)==sum(aneuploidy)
    start=tuple(sorted(i for i,n in enumerate(fusions) for _ in range(n)))
    def add(values,counts):
        # State = (# single, # double, sorted combined events so far).
        states={(0,0,())}
        for value in values:
            states={(s+(v==1),d+(v==2),tuple(sorted(arr+(value+v,))))
                    for s,d,arr in states for v in (0,1,2)
                    if s+(v==1)<=counts[1] and d+(v==2)<=counts[2]}
        return {arr for s,d,arr in states if (s,d)==counts[1:]}
    return {b for a in add(start,satellites) for b in add(a,aneuploidy)}

def sensitivity(control,treated):
    # Every feasible variance under the printed row totals. Treating nuclei
    # as independent is illustrative. The legend reports two biological
    # replicates per arm. The within-replicate assignments are unavailable.
    def summaries(arrays):
        return sorted({(stats.mean(a),stats.stdev(a),len(a)) for a in arrays})
    a,b=summaries(control),summaries(treated)
    pairs=list(itertools.product(a,b))
    out={}
    for key,equal in [('welch',False),('pooled',True)]:
        p=ttest_ind_from_stats(*map(np.array,zip(*(l+r for l,r in pairs))),equal_var=equal).pvalue
        out[key]=dict(min=float(min(p)),max=float(max(p)),
                      printed_p_possible=any(round(float(x),3)==0.306 for x in p))
    return out

def chromosome_panel():
    a=possibilities((15,14,3),(32,0,0),(28,4,0))
    b=possibilities((36,14,4),(52,2,0),(49,3,2))
    assert {(len(x),sum(x))for x in a}=={(32,24)}
    assert {(len(x),sum(x))for x in b}=={(54,31)}
    # If one nucleus was excluded from the test, remove each possible total.
    dropped={x[:i]+x[i+1:] for x in b for i in range(len(x))}
    return dict(n_control=32,n_transient_rows=54,n_transient_caption=53,
                control_mean=24/32,transient_mean=31/54,
                using_rows=sensitivity(a,b),omit_any_one=sensitivity(a,dropped))

def other_checks():
    # Tabin Fig. 5. Positive means and numbers of underlying clones, a to h.
    groups=[(910,2),(780,2),(720,1),(1030,3),(1070,3),(590,3),(730,5),(800,5)]
    # All eight corresponding comparison means are zero.
    multi_clone_rows=[x for x,n in groups if n>1]
    # Pollock, abstract. Exact intervals assume independent specimens.
    groups2=[(63,77),(4,5),(41,60)]
    rates=[dict(positive=x,n=n,rate=x/n,interval=list(binomtest(x,n).proportion_ci()))
           for x,n in groups2]
    # BRIM-3 2017 final analysis, Results, without censoring at crossover.
    gaps=[round(x-y,1) for x,y in zip([55.7,30.2,20.8,17.0],[46.0,24.5,18.9,15.6])]
    # Parreno Fig. 1g,h. Compare entries across panels only after checking units.
    multiplicity=[1833,161,37,13,5,1,0,0,0,0,0,0]
    return dict(tabin=dict(median=stats.median(x for x,n in groups),
                           after_excluding_single_clone=stats.median(multi_clone_rows),
                           positive_clone_bounds=[len(groups),sum(n for x,n in groups)]),
                pollock=rates,nevi_minus_metastases_pp=100*(63/77-41/60),
                fisher_if_independent=float(fisher_exact([[63,14],[41,19]]).pvalue),
                brim3=dict(gaps_pp=gaps,control_crossover=84/338,
                           median_gaps_months=[round(13.6-x,1)for x in (10.3,9.7)]),
                parreno=dict(low_fraction=36627/(36627+2835),distinct=sum(multiplicity),
                             singleton_fraction=multiplicity[0]/sum(multiplicity),
                             shared=sum(multiplicity[1:]),universal=multiplicity[-1],
                             calls=sum(i*n for i,n in enumerate(multiplicity,1)),
                             TT2_training=144+201))

if __name__ == '__main__':
    print(json.dumps(dict(areas=tissue_areas(Path(sys.argv[1])),
                          karyotypes=chromosome_panel(),**other_checks()),indent=2))
