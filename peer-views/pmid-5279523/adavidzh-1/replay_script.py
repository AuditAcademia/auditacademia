"""Recalculate from Tables 1, 3 and 4 and extracted coordinates. Python 3.10+, offline."""
import csv
import hashlib
import json
from itertools import combinations
from collections import Counter
from math import comb, exp, log, sqrt
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
# Case order, p.821. Omit record numbers and all other patient characteristics.
B = [8,3,11,2,60,22,4,18,30,3,6,7,9,4,13,18,24,44,5,12,3,12,15]
U = [48,22,33,38,47,50,32,28,31,29,21,46,36,73,29,15,52,24,8,19,36,34,27,10,8]
EYE = [None,None,None,1,1,None,3,2,None,2,1,2,3,5,None,4,None,1,None,1,None,1,1]
A = len(U)/sum(t*t for t in U)


def after(data, month):
    return sum(t > month for t in data)


def write_csv(name, rows):
    with (HERE/name).open('w', encoding='ascii', newline='') as out:
        csv.writer(out, lineterminator='\n').writerows(rows)


def ages():
    assert len(B) == len(EYE) == 23 and len(U) == 25
    assert sum(B) == 333 and sum(U) == 796 and sum(x*x for x in U) == 30938
    write_csv('cases.csv', [('table_row','group','months','one_eye_count_if_recorded')] +
              [(i+1,'B' if i < len(B) else 'U',t,EYE[i] if i < len(B) else None)
               for i,t in enumerate(B+U)])
    print('Hospital bilateral %', 100*len(B)/len(B+U))
    for x in B,U:
        print(len(x), sum(x), mean(x), median(x), sorted(x))
        print('after 24,30,50 months', [after(x,t) for t in [24,30,50]])
    rows = [('month','B_after','U_after','B_fraction','U_fraction','solid_base10',
             'solid_ln','caption_base10','caption_ln','candidate_base10','U_mle','B_mle')]
    for t in range(max(B+U)+1):
        b,u = after(B,t), after(U,t)
        vals = (b/len(B), u/len(U), 10**(-t/30), exp(-t/30), 10**(-4e-5*t*t),
                exp(-4e-5*t*t), 10**(-4e-4*t*t), exp(-A*t*t), exp(-t/mean(B)))
        rows.append((t,b,u,*(f'{s:.10f}' for s in vals)))
    write_csv('Knudson_Survival.csv', rows)
    print(rows[0], rows[31], rows[51])
    print('U fitted ln, log10 coefficients', A, A/log(10))
    print('Printed U base-10 median in months', sqrt(log(2)/(4e-5*log(10))))
    # Each row contributes once. Descend in subset size to avoid counting a row twice.
    n, k, total = len(B+U), len(B), sum(B+U)
    ways = [Counter() for _ in range(k+1)]
    ways[0][0] = 1
    for age in B+U:
        for j in range(k,0,-1):
            for s,count in ways[j-1].items():
                ways[j][s+age] += count
    den = sum(ways[k].values())
    extreme = sum(c for s,c in ways[k].items() if abs(n*s-k*total) >= abs(n*sum(B)-k*total))
    assert den == comb(n,k)
    print('U minus B, permutation numerator, denominator, p', mean(U)-mean(B), extreme, den, extreme/den)


def calibrated(frame, point, dx=0, dy=0):
    # Solve for age and -log10 S in the two basis vectors of the frame.
    x,y = frame['origin']
    a,b = frame['right'][0]-x, frame['right'][1]-y
    c,d = frame['bottom'][0]-x, frame['bottom'][1]-y
    u,v = point[0]-x+dx, point[1]-y+dy
    return 60*(u*d-v*c)/(a*d-b*c), 2*(a*v-b*u)/(a*d-b*c)


def value(points, t):
    for (x,y),(u,v) in zip(points,points[1:]):
        if x <= t <= u:
            return 10**(-y-(t-x)*(v-y)/(u-x))
    raise ValueError('Outside the sampled range')


def bezier(points):
    lo,hi = 0.,1.
    for _ in range(60):
        t = (lo+hi)/2
        q = points
        while len(q)>1:
            q = [[(1-t)*a+t*b for a,b in zip(p,r)] for p,r in zip(q,q[1:])]
        if q[0][0] < 50:
            lo = t
        else:
            hi = t
    return 10**(-q[0][1])


def figures():
    raw = (HERE/'marks.json').read_bytes().replace(b'\r\n',b'\n')
    print('marks.json SHA256 (LF)', hashlib.sha256(raw).hexdigest())
    rows = [('source','group','x','y','measured_month','measured_fraction','matched_month','table_fraction')]
    for name,f in json.loads(raw).items():
        def series(key, dx=0, dy=0):
            return [calibrated(f, p, dx, dy) for p in f[key]]
        print(name, 'solid S(30)', value(series('solid'),30))
        if name == 'scan':
            dash = series('dashes')
            coeff = [y/x**2 for x,y in dash]
            print('dashes, endpoints',len(dash),dash[0],dash[-1])
            print('median implied coefficient, all / omit endpoints', median(coeff),median(coeff[1:-1]))
            print('dashed S(50)',value(dash,50))
            shifted = [value(series('dashes',i,j),50) for i in [-5,5] for j in [-5,5]]
            print('translate marks +/-5 px on each axis',min(shifted),max(shifted))
        else:
            print('dashed S(50)',bezier(series('cubic')))
        for k,data in [('B',B),('U',U)]:
            expected = set(data)-{max(data)}
            # Match in order without reusing an age. A square in the book is
            # more than 0.5 month to the right, so naive rounding duplicates 7.
            coords = series(k)
            def loss(ages):
                return sum((m-t)**2 for m,(t,_) in zip(ages,coords))
            found = min(combinations(sorted(expected),len(coords)),key=loss)
            print('largest month residual',max(abs(m-t) for m,(t,_) in zip(found,coords)))
            for (x,y),(t,d),m in zip(f[k],coords,found):
                rows.append([name,k,x,y,t,10**-d,m,after(data,m)/len(data)])
                if m>=46 and k=='U':
                    print('U',round(t,3),round(10**-d,5))
            print(k,'expected, measured, missing, extra',len(expected),len(found),expected-set(found),set(found)-expected)
            assert len(found)==len(set(found)) and set(found)==expected-({47} if k=='U' else set())
    write_csv('markers.csv',rows)


def carriers():
    table = [(.368,.477,.155),(.135,.464,.399),(.050,.347,.603),(.018,.233,.749),(.007,.148,.845)]
    for m,printed in enumerate(table,1):
        z = exp(-m/2)
        none, one, both = z*z, 2*z*(1-z), (1-z)**2
        print('m, Table 3 printed, recomputed',m,printed,(none,one,both))
        assert abs(none+one+both-1)<1e-12
        if m==3:
            print('single tumor, multiple in only one eye, unilateral given affected',
                  m*none, one-m*none, one/(1-none))
    print('one-eye frequencies',Counter(EYE))
    print('first somatic, germline (selection 0.5), second per allele-year',
          .60*5e-5/6, .5*.40*5e-5/(2*(1-exp(-3))), 3/4e6/4)
    print('Rushlow initial MYCN-high subgroup %',100*15/1068)


if __name__ == '__main__':
    ages()
    figures()
    carriers()
