"""Offline checks for PMID 28336671. No files or network needed. Python 3.10+.
Run with --json to get counts for all the hypothetical allocations and the figures.
"""
from collections import Counter
from datetime import date
from math import fsum, log10, sqrt
import json
import sys

# Count the dots in the archived image (see manifest). Read people across, then down.
# Standardize each person's letters into E,H,R order. Each panel has four rows of five.
PANELS = {
    "A": "EER EER ERR EEE EER   EEE ERR EER EER EER   ERR EEE EER EEE ERR   EER EER EER RRR RRR",
    "B": "EEE EER EEE EER ERR   EER EEE ERR EEE EER   ERR EEE EEE EER EEE   EEE ERR ERR RRR RRR",
    "C": "EHR ERR EER ERR EER   ERR EER ERR HHR RRR   RRR RRR RRR RRR RRR   RRR RRR RRR RRR RRR",
    "D": "HHR HRR RRR RRR RRR   RRR RRR RRR RRR RRR   RRR RRR RRR RRR RRR   RRR RRR RRR RRR RRR",
}


def counts(people):
    assert all(len(p) == 3 and set(p) <= set("EHR") for p in people)
    dots = Counter("".join(people))
    return dict(patterns=dict(sorted(Counter(people).items())),
                EHR=[dots[k] for k in "EHR"], with_E=sum("E" in p for p in people))


def redistribute(n):
    # Assign one E to the first n, then a second, then a third where required.
    # At n > 85, no second event is needed, leaving room for H in the final 15.
    people = []
    for i in range(100):
        e = sum(i < n and i+j*n < 87 for j in range(3))
        h = int(i >= 85)
        people.append("E"*e + "H"*h + "R"*(3-e-h))
    result = counts(people)
    assert result["EHR"] == [87,15,198] and result["with_E"] == n
    assert [i for i,p in enumerate(people,1) if "H" in p] == list(range(86,101))
    return result


def coefficient(xs, ys):
    def centered(a):
        m = fsum(a) / len(a)
        return [x-m for x in a]
    def dot(a,b):
        return fsum(x*y for x,y in zip(a,b,strict=True))
    x, y = centered(xs), centered(ys)
    return dot(x,y)/sqrt(dot(x,x)*dot(y,y))


def scaling():
    # x is odd about 0 and z is even, centered and orthogonal to x.
    def unit(a):
        norm = sqrt(fsum(x*x for x in a))
        return [x/norm for x in a]
    x = unit(list(range(-8,9)))
    z = unit([i*i-24 for i in range(-8,9)])
    log_s = [10+4*t for t in x]
    p = [10**(-5+2*(0.8*a+0.6*b)) for a,b in zip(x,z)]
    results = []
    for j in range(69):
        rates = [v * 10**(2*j/68) for v in p]
        assert all(0 < v <= 1 for v in rates)
        results.append(coefficient(log_s, [log10(v) for v in rates]))
    assert all(abs(r-0.8) < 1e-13 for r in results)
    return [round(r,12) for r in results]


def run():
    if not __debug__:
        raise RuntimeError("Use regular Python without -O to keep checks on.")
    panels = {k:counts(v.split()) for k,v in PANELS.items()}
    assert [v["EHR"] for v in panels.values()] == [[36,0,24],[39,0,21],[11,3,46],[0,3,57]]
    assert panels["B"]["patterns"]["EEE"] == 8
    allocations = [redistribute(n) for n in range((87+2)//3, min(100,87)+1)]
    # Independent feasibility check. Split people into those with H and the rest.
    possible = set()
    for h in range(16):
        for others in range(86):
            if h+others <= 87 <= 2*h+3*others:
                possible.add(h+others)
    assert sorted(possible) == [v["with_E"] for v in allocations] == list(range(29,88))
    scenarios = []
    for a in range(19):
        for b in range(19-a):
            c = 18-a-b
            r = counts(["ERR"]*a + ["EER"]*b + ["EEE"]*c + ["RRR"]*2)
            assert r["EHR"][2] == 6+2*a+b and r["with_E"] == 18
            scenarios.append([a,b,c,6+2*a+b])
    assert len(scenarios) == 190 and sum(r==24 for a,b,c,r in scenarios) == 10
    assert sorted({r for a,b,c,r in scenarios}) == list(range(6,43))
    # Figure 1: bin lower edges from .63 through .84 inclusive, read from the image.
    bins = [1,0,0,1,0,1,2,1,1,2,3,1,0,3,4,2,2,2,5,7,6,2]
    assert sum(bins) == 46 and sum(bins[7:]) == 41 and bins[19] == 7
    dates = (date(2017,5,25) - date(2017,3,24)).days
    return dict(figure_1_counts_from_063=bins, figure_2=panels,
                rounded_UK_R=100-29-5, unresolved_quarter_R=(100-29-5)*.75,
                pancreatic=dict(at_H_upper=100-18-5, text=[67,84], caption=[82,94], gap=82-77),
                days_to_ASCO_Post=dates, allocations=allocations,
                planet_B_ERR_EER_EEE_Rcount=scenarios, iid_q=.1**(1/3),
                iid_preventable=1-.4**3, pooled_unequal_E=72/78,
                tripled_added_driver_shares=[n/(n+1) for n in [0,2,9]],
                synthetic_r=scaling())


if __name__ == "__main__":
    d = run()
    if sys.argv[1:] == ["--json"]:
        print(json.dumps(d, indent=2))
        raise SystemExit
    b = d["figure_1_counts_from_063"]
    print("Fig 1 counted bars:", sum(b), "from bin 0.70 up:", sum(b[7:]), "%.2f%%" % (100*sum(b[7:])/sum(b)))
    print("Fig 2    E  H  R   R/60     E present out of 20")
    for k,v in d["figure_2"].items():
        print("%5s   %2d %2d %2d  %5.2f%%    %2d" % (k,*v["EHR"],v["EHR"][2]/.6,v["with_E"]))
    print("Days between Science and The ASCO Post:",d["days_to_ASCO_Post"])
    print("Pancreas:", d["pancreatic"])
    print("Rounded UK remainder:",d["rounded_UK_R"],"leaving 1/4 unresolved:",d["unresolved_quarter_R"])
    print("Feasible allocations:",len(d["allocations"]))
    for a in d["allocations"]:
        if a["with_E"] in (29,42,87):
            print(a)
    sc = d["planet_B_ERR_EER_EEE_Rcount"]
    print("Planet B triples:",len(sc),"with 24 R:",sum(row[-1]==24 for row in sc),
          "R count range:",min(row[-1] for row in sc),max(row[-1] for row in sc))
    print("Independent origins: q at 90%% = %.6f, preventable at q=0.4 = %.1f%%" %
          (d["iid_q"],100*d["iid_preventable"]))
    print("Unequal counts, pooled E = %.2f%%" % (100*d["pooled_unequal_E"]))
    print("Tripled burden, shares of drivers added:",d["tripled_added_driver_shares"])
    print("Synthetic groups:",len(d["synthetic_r"]),"r range:",min(d["synthetic_r"]),max(d["synthetic_r"]))
