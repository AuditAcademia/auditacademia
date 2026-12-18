"""Offline numerical checks for PNAS 112, 118-123 (PMID 25535351).
Python 3.10+, standard library, no external inputs. See README for transcription
and figure measurement details. --json prints the detailed results.
"""
from math import exp, log, sqrt, fsum
from statistics import NormalDist, linear_regression
import json
import sys

# Each triplet is (estimate, lower endpoint, upper endpoint).
# Jha et al. Table 2, women then men, 99% CI, lung cancer mortality.
JHA = [(17.8, 11.4, 27.8), (14.6, 9.1, 23.4)]
# Dowty et al. Table 2, men then women, 95% CI, incident CRC in MLH1 carriers.
DOWTY = {
    "CRC <=40": [(183, 102, 328), (45.4, 19.4, 106)],
    "CRC 50": [(84.3, 30.9, 230), (74.1, 29.3, 187)],
    "CRC >=60": [(7.8, 1.5, 41.5), (37, 12.7, 108)],
}
# Freedman et al. Table 3, adenocarcinoma (cases, person-years).
# Never any tobacco, former <=1 and >1 pack/day, current <=1 and >1.
AARP = {
    "men": [(63,498237), (301,586015), (686,560112), (268,139634), (238,102223)],
    "women": [(102,597856), (205,357043), (221,161319), (294,162866), (166,59048)],
}
# PNAS p. 119, tumor mutations / age contrasts, 95% limits.
LUNG, COLON = (3.23, 2.58, 4.05), (7.81, 6.89, 8.78)
# Native image rows on p. 121, origin at upper left. Zero tick first.
# Tick and mark locations are measured inputs. No predicted y values used.
PANELS = {
    "Fig 3": (LUNG, 20, [377.03385,293.73901,209.96718,126.67212],
              [363.5226,333.6015,298.8627,261.5788,221.8161,180.8605],309.55923),
    "Fig 4": (COLON, 200, [354.54746,295.80502,237.07674,177.80545,119.08049,60.34908],
              [352.1861,336.6870,304.4658,255.1283,187.9766,103.5172],321.00831),
}
Z = NormalDist()
Z95 = Z.inv_cdf(.975)
MODES = ["normal_at_point", "normal_at_midpoint", "log_quantiles"]


def average(pair):
    return [round((a+b)/2, 8) for a,b in zip(*pair)]


def crude(rows, start):
    c0, py0 = rows[0]
    c, py = map(sum, zip(*rows[start:]))
    ratio = (c/py)/(c0/py0)
    half = Z95*sqrt(1/c + 1/c0)
    return dict(exposed=[c,py], never=[c0,py0], contrast=[ratio,ratio*exp(-half),ratio*exp(half)])


def h(n):
    return 1 + fsum(1/j for j in range(1,n))


def graph(panel):
    xs, step, ticks, marks, red = panel
    m, b = linear_regression(ticks, range(0,step*len(ticks),step))
    points = []
    for n, row in enumerate(marks,1):
        pred = [x**h(n) for x in xs]
        points.append(dict(n=n, exponent=h(n), prediction=pred, measured=b+m*row,
                           error_px=abs(row-(pred[0]-b)/m)))
    assert max(p["error_px"] for p in points) < .5
    return dict(slope=m, intercept=b, measured_red=m*red+b, points=points)


def mixed(x, target, growth=True):
    r2, r4 = x**2, x**(h(4) if growth else 4)
    w = (target-r2)/(r4-r2)
    fitted = (1-w)*r2 + w*r4
    assert 0 < w < 1 and abs(fitted-target) < 1e-10
    return dict(two=1-w, three=0, four=w, fitted=fitted)


def mean_count_bounds(x, target):
    # At one age with fixed point inputs and P=1. Extreme points of the
    # feasible weight set have at most two nonzero terms (two equalities).
    # Here no single integer hits the target. Enumerate all straddling pairs.
    r = {n:x**h(n) for n in range(1,7)}
    means = []
    for i in r:
        for j in r:
            if r[i] < target < r[j]:
                w = (target-r[i])/(r[j]-r[i])
                means.append(((1-w)*i+w*j, i, j, w))
    assert len(means) == 8
    low, high = min(means), max(means)
    # A line through the two supporting points certifies each bound for
    # all mixtures by lying below (above) every count at its response.
    for (value,i,j,_),sign in [(low,1), (high,-1)]:
        for n,v in r.items():
            line = value+(v-target)*(j-i)/(r[j]-r[i])
            assert sign*(n-line) >= -1e-12
    return dict(minimum=low, maximum=high)


def age_profile(x, weight_at_40):
    # I_4/I_2 scales with t^2 in the independent rare-event model only.
    def value(age):
        odds = weight_at_40/(1-weight_at_40)*(age/40)**2
        w = odds/(1+odds)
        return (1-w)*x**2 + w*x**4, 2*w*(1-w)*(x**4-x**2)
    rows = []
    for t in (20,40,60,80):
        ratio, deriv = value(t)
        eps = 1e-5
        numeric = (value(t*exp(eps))[0]-value(t*exp(-eps))[0])/(2*eps)
        assert deriv > 0 and abs(numeric-deriv) < 1e-7
        rows.append([t,ratio,deriv])
    return rows


def log_scales(triple, z):
    mid, low, high = triple
    return log(mid/low)/z, log(high/mid)/z


def distances(proxy, inputs, grid):
    """CDF gaps at predicted quantiles. Monotonicity bounds D above by max gap + 1/grid."""
    lo, hi = log_scales(proxy, Z95)
    mu = log(proxy[0])
    results = {name: {mode: [] for mode in MODES} for name,_,_ in inputs}
    quantiles = []
    for i in range(1, grid):
        q = i/grid
        z = Z.inv_cdf(q)
        quantiles.append((q,mu + (lo if z < 0 else hi)*z))
    for n in range(1,7):
        power = h(n)
        values = [(q, power*v, exp(power*v)) for q,v in quantiles]
        for name, (point, lower, upper), confidence in inputs:
            z = Z.inv_cdf((1+confidence)/2)
            sd = (upper-lower)/(2*z)
            m = (lower+upper)/2
            left, right = log_scales((point,lower,upper),z)
            lp = log(point)
            out = results[name]
            for mode, center in zip(MODES[:2], [point,m]):
                # Include the gap at zero, since a fitted normal can go negative.
                gap = max(abs(Z.cdf((p-center)/sd)-q) for q,_,p in values)
                out[mode].append(max(gap,Z.cdf(-center/sd)))
            out[MODES[2]].append(max(abs(Z.cdf((v-lp)/(left if v<lp else right))-q)
                                     for q,v,_ in values))
    for scores in results.values():
        for ds in scores.values():
            a,b = sorted(ds)[:2]
            assert b-a > 1/grid
    return results


def run(grid=20000):
    if not __debug__:
        raise RuntimeError("Leave assertions enabled.")
    lung = average(JHA)
    crc = {k:average(v) for k,v in DOWTY.items()}
    assert lung == [16.2,10.25,25.6] and crc["CRC <=40"] == [114.2,60.7,217]
    rates = {f"{group} {sex}":crude(rows,start) for sex,rows in AARP.items()
             for group,start in [("ever",1), ("current",3)]}
    lung_cases = [("PNAS lung",lung,.99)] + [(k,r["contrast"],.95) for k,r in rates.items()]
    colon_cases = [(k,v,.95) for k,v in crc.items()]
    fits = distances(LUNG,lung_cases,grid) | distances(COLON,colon_cases,grid)
    winners = {name:[1+scores[m].index(min(scores[m])) for m in MODES]
               for name,scores in fits.items()}
    assert winners["PNAS lung"] == winners["CRC <=40"] == [3,3,3]
    assert winners["ever men"] == winners["ever women"] == [2,2,2]
    figures = {k:graph(p) for k,p in PANELS.items()}
    f3 = figures["Fig 3"]
    offset = abs((33.7-f3["intercept"])/f3["slope"]-PANELS["Fig 3"][3][3])
    cube = [x**3 for x in LUNG]
    assert [round(v,k) for v,k in zip(cube,[1,2,2])] == [33.7,17.17,66.43]
    x,T = LUNG[0],lung[0]
    mi = mixed(x,T,False)
    ages = age_profile(x,mi["four"])
    assert abs(ages[1][1]-T) < 1e-10
    proxy = [(50*early+10*late)/60 for early,late in [(3.23,3.23),(1,14.38)]]
    assert all(abs(p-3.23)<1e-12 for p in proxy)
    assert COLON[1]**h(3) > crc["CRC <=40"][0]
    # SEER 1975-2010 Table 15.12, all races and both sexes, 2003-2009.
    stage = [15,22,57,6]
    assert sum(stage)==100
    return dict(lung=lung, MLH1=crc, external=rates, graphs=figures, cube=cube,
                printed_four_distance_px=offset, grid=grid, D=fits, best_n=winners,
                modes=MODES, growth_lung=mixed(x,T), growth_CRC=mixed(COLON[0],114.2),
                independent_lung=mi, age_ratio_derivative=ages,
                mean_bounds_lung=mean_count_bounds(x,T),
                mean_bounds_CRC=mean_count_bounds(COLON[0],114.2),
                effective_power=log(T)/log(x), promotion=[T/x**h(n) for n in range(1,7)],
                CRC_three_low=COLON[1]**h(3), conditional_min_D=.5-.025,
                stage=stage, regional_plus_distant=sum(stage[1:3]),
                among_staged=sum(stage[1:3])/(100-stage[3]),
                doll_mortality=[68.8/16.9,415.2/16.9], histories=proxy,
                ratios_of_medians=[5.72/1.54,11.76/1.33,10.46/1.36])


if __name__ == "__main__":
    d = run()
    if "--json" in sys.argv:
        print(json.dumps(d,indent=2))
        raise SystemExit
    for key in ("lung","MLH1","doll_mortality","regional_plus_distant","among_staged",
                "cube","printed_four_distance_px","growth_lung","growth_CRC",
                "independent_lung","mean_bounds_lung","mean_bounds_CRC",
                "age_ratio_derivative","promotion","effective_power",
                "CRC_three_low","conditional_min_D","histories","ratios_of_medians"):
        print(key,d[key])
    for group, rows in d["external"].items():
        print(group, rows)
    for key, result in d["graphs"].items():
        print(key,"red %.4f" % result["measured_red"])
        print("n     modeled     low      high     chart    abs_px")
        for p in result["points"]:
            print("%d %11.4f %8.3f %9.3f %9.4f %7.4f" %
                  (p["n"], *p["prediction"], p["measured"], p["error_px"]))
    print("D lower approximations, grid error <= %.6f before display rounding" % (1/d["grid"]))
    for name, scores in d["D"].items():
        print(name,"best n", d["best_n"][name])
        for k,values in scores.items():
            print(" ",k," ".join("%.5f"%v for v in values))
