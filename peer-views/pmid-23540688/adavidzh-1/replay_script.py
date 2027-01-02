"""Check the table counts and the sensitivity calculations. Python 3.10+.
All inputs are printed below. Reads no data files and makes no network requests.
See README.md for sources, denominators and the limits of each comparison.
"""
from math import exp, expm1, fsum, lgamma, log, log1p
import json
from collections import Counter

def tail(n, p, k):
    """Pr[Bin(n,p) >= k]. Sum the right tail directly, avoiding cancellation."""
    if k <= 0:
        return 1.
    if k > n or p == 0:
        return 0.
    if p == 1:
        return 1.
    assert 0 < p < 1
    logp, logq = log(p), log1p(-p)
    lgn = lgamma(n+1)
    return min(1., fsum(exp(lgn-lgamma(i+1)-lgamma(n-i+1) + i*logp+(n-i)*logq)
                        for i in range(k,n+1)))

def critical(n, p, alpha):
    low, high = 0, n+1
    while high-low > 1:
        mid = (low+high)//2
        if tail(n,p,mid) <= alpha:
            high = mid
        else:
            low = mid
    assert tail(n,p,high) <= alpha < tail(n,p,high-1)
    return high


# One string per row of Cell Table 2, in print order. Only a/b/c/d are counted.
# The stars mark extension to a new setting and are orthogonal to these letters.
markers = [
    "aaaaaaaaaaa", "aaaa", "b", "aaa", "bb", "ccb", "bbb", "ba", "bbb", "a",
    "aaabbbbbbbbdd", "b", "b", "bbbcbb", "bbbb", "bb", "bbbbbb", "bbb",
    "aaaaaa", "abbbbaad", "dddddbddd", "d", "dbbdd", "aa", "babbb",
    "a", "aa", "bbb", "aaa"
]
unknown = {
    11: ["ELMO1","DOCK2"],
    20: ["MED12"],
    21: ["SF3B1","U2AF1","SFRS1","SFRS7","SF3A1","SRSF2","U2AF2","PRPF40B"],
    22: ["DIS3"],
    23: ["SPOP","FAM46C","XBP1"]
}

def ratio(x, n):
    return dict(numerator=x, denominator=n, percent=100*x/n)

def compute():
    codes=Counter("".join(markers))
    assert codes == dict(a=41,b=55,c=3,d=15)
    assert all(row.count("d") == len(unknown.get(i, [])) for i,row in enumerate(markers,1))
    table=dict(counts=dict(codes), unknown_fraction=ratio(codes["d"],sum(codes.values())),
               marker_rows=markers, d_entries_by_row=unknown)
    # Table 2 row 21. These are selected annotations, with no sampling model.
    group=markers[20]
    rest=''.join(markers[:20]+markers[21:])
    assert (group.count('d'),len(group),rest.count('d'),len(rest)) == (8,9,7,105)
    table.update(splicing_unknown=ratio(group.count('d'),len(group)),
                 other_unknown=ratio(rest.count('d'),len(rest)),
                 splicing_share_of_unknown=ratio(group.count('d'),codes['d']))
    # SF3B1. Quesada reports a percent. Other counts are per cohort, never pooled.
    splicing=dict(quesada_reported_percent=9.7,wang_cll=ratio(14,91),
                  landau_cll=ratio(19,149),kong_cutaneous_r625=ratio(2,231))
    # Wang et al. 2011, Results. The initial 11 are part of the pooled 26.
    skin=dict(initial=ratio(9,11),pooled=ratio(19,26),cell_lines=ratio(14,26),
              minimum_count_above_75_percent=26*3//4+1)
    # MOSCATO 01. Denominators for objective response and PFS differ.
    clinical=dict(enrolled=1035,biopsied=948,profiled=843,actionable=ratio(411,843),
                  matched_per_profile=ratio(199,843),matched_per_actionable=ratio(199,411),
                  responses_per_profile=ratio(22,843),responses_in_evaluable=ratio(22,194),
                  pfs_ratio_over_1_3_in_evaluable=ratio(63,193))
    # Lawrence et al. 2014, power analysis. r is excess frequency, m is miss rate.
    alpha=0.1/20000
    r,m=.02,.10
    power=[]
    for n,rate in [(950,2),(2500,10)]:
        for f in [1.,3.9]:
            p0=-expm1(1125*log1p(-rate*f/1e6))
            k=critical(n,p0,alpha)
            p1=p0+r*(1-m)
            power.append(dict(pairs=n,mutations_per_mb=rate,factor=f,p0=p0,p1=p1,
                alpha=alpha,minimum_hits=k,tail_under_null=tail(n,p0,k),
                power_for_2pp_excess=tail(n,p1,k),
                power_if_observed_total_2pct=tail(n,.02,k) if p0<.02 else None))
    assert [row['minimum_hits'] for row in power]==[12,25,55,156]
    assert [round(row['power_for_2pp_excess']*100,1) for row in power]==[97.0,56.0,98.9,39.1]
    # Sensitivity to underestimating a neutral gene probability. Per-gene, no selection.
    n,p0=2500,power[2]['p0']
    k=critical(n,p0,1e-6)
    assert k==57 and tail(n,p0,k)<1e-6
    noise=[dict(neutral_probability_multiplier=t,minimum_hits=k,
                probability_of_p_below_1e_6=tail(n,t*p0,k)) for t in (1,1.01,1.1,1.25,1.5,2)]
    # Illustrative inputs, separate from any clinical estimates.
    toy=[dict(independent_cells=10**9,joint_per_cell_probability=q,
              probability_at_least_one=-expm1(10**9*log1p(-q))) for q in (1e-12,1e-6)]
    return dict(cell_table_2=table,sf3b1=splicing,wang_2011_skin_samples=skin,
                tcga_2012_potential_target=ratio(114,178),moscato_01=clinical,
                lawrence_2013_count_reduction=ratio(450-11,450),
                lawrence_2014_sensitivity=power,neutral_background_test=noise,
                illustrative_resistance_example=toy)

if __name__ == "__main__":
    print(json.dumps(compute(),indent=2,allow_nan=False))
