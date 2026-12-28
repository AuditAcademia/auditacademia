"""Independent checks of repeated acquisition days and source-data overlaps."""
from pathlib import Path
from itertools import combinations
import sys
import numpy as np
import openpyxl
from scipy.stats import f, ttest_ind, studentized_range, t

root = Path(sys.argv[1])


def book(n):
    return openpyxl.load_workbook(next(root.glob(f'*MOESM{n}_*')), data_only=True)


def contrast(a, b, name):
    # Rows are mice, columns are days. A positive difference means longer latency in a.
    print(name)
    n, m = len(a), len(b)
    assert a.shape[1] == b.shape[1] == 4
    d = a.mean(0) - b.mean(0)
    print('daily gaps (s)', d.round(3))
    w = np.vstack([a-a.mean(0), b-b.mean(0)])
    df = n+m-2
    f_group = 4*d.mean()**2 / ((1/n+1/m) * (w**2).sum()/(4*df))
    print('ordinary group F(1,%d)' % (4*df), round(f_group, 6), 'P', '%.9g' % f.sf(f_group, 1, 4*df))
    u, v = a.mean(1), b.mean(1)
    test = ttest_ind(u, v)
    ci = test.confidence_interval()
    print('per mouse (equal variance)', len(u), len(v), 'mean A, B, A-B, 95% CI, P, Welch P',
          np.round([u.mean(), v.mean(), d.mean(), ci.low, ci.high, test.pvalue, ttest_ind(u,v,equal_var=False).pvalue], 7))
    vals = np.r_[u, v]
    ix = np.array(list(combinations(range(n+m), min(n,m))))
    sums = vals[ix].sum(1)
    perm = sums/min(n,m) - (vals.sum()-sums)/max(n,m)
    print('two-sided absolute permutation tail', int((abs(perm) >= abs(d.mean())-1e-9).sum()), '/', len(ix))
    # Different estimand, change rather than average performance.
    den = ((w-w.mean(1, keepdims=True))**2).sum()/(3*df)
    fi = ((d-d.mean())**2).sum()/(3*(1/n+1/m)*den)
    print('group x day (sphericity assumed)', round(f.sf(fi,3,3*df), 7))
    for weights in ([-1,0,0,1], [-.3,-.1,.1,.3]):
        x, y = a@weights, b@weights
        print('day contrast', weights, 'difference, nominal two-sided P',
              round(x.mean()-y.mean(), 4), round(ttest_ind(x,y).pvalue, 7))
    loo = [ttest_ind(np.delete(u,i),v).pvalue for i in range(n)]
    loo += [ttest_ind(u,np.delete(v,i)).pvalue for i in range(m)]
    print('omit any one animal P range', np.round([min(loo),max(loo)], 7))


s = book(21)['Ext. Fig. 10e']
assert 'individual mice' in s['B17'].value
def block(s, area):
    return np.array([[v.value for v in row] for row in s[area]], dtype=float).T
wt, mutant, treated = [block(s,x) for x in ['C9:H12','I9:S12','T9:X12']]
same = block(book(12)['Fig. 4h'],'C9:S12')
print('Max absolute change in the 68 shared measurements in 4h and ED10e', abs(same-np.vstack([wt,mutant])).max())
age = book(9)['Fig. 1h']
contrast(treated, mutant, 'ED10e treated mutant vs untreated mutant')
contrast(mutant, wt, 'ED10e untreated mutant vs WT')
contrast(treated, wt, 'ED10e treated mutant vs WT')
contrast(block(age,'N14:X17'), block(age,'C14:M17'), '1h treated aged vs vehicle aged')
groups = [x.mean(1) for x in (wt,mutant,treated)]
df = sum(len(g)-1 for g in groups)
mse = sum(((g-g.mean())**2).sum() for g in groups)/df
diff = groups[2].mean()-groups[1].mean()
se = np.sqrt(mse*(1/5+1/11))
print('ED10e treated vs untreated, common mouse variance across three groups, unadjusted and Tukey P',
      round(2*t.sf(abs(diff)/se,df),7),round(studentized_range.sf(np.sqrt(2)*abs(diff)/se,3,df),7))
b = book(16)
a, g = b['Ext. Fig. 4a'], b['Ext. Fig. 4g']
k = block(a, 'C15:N15').ravel()
z = block(b['Ext. Fig. 4h'],'D14:O14').ravel()
print('ED4a and ED4g paired slots by row')
for r1,r2 in [(14,12),(15,13)]:
    pairs = [(a.cell(r1,c).value,g.cell(r2,c).value)for c in range(3,15)]
    print('numeric matches',sum(isinstance(x,(float,int)) and x==y for x,y in pairs),'others',[(x,y) for x,y in pairs if x!=y])
print('ED4h Isg15 normalized matches',sum(float('%.3g'%v)==u for v,u in zip(z/z[:4].mean(),k)))
