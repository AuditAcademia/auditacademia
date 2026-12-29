"""Audit the preprint's precise q values. No TCGA data or dNdScv execution.
Usage: python rank_checks.py 132324-2.xlsx
Python 3.10+ and openpyxl.
"""
from decimal import Decimal as D
from pathlib import Path
import hashlib, sys
from collections import Counter
import openpyxl

book = Path(sys.argv[1])
assert hashlib.sha256(book.read_bytes()).hexdigest() == 'dd3d00f08e13457a1af54ee6cee06c7cc24307bafadcf0b46d54e0891de91dae'
sheet = list(openpyxl.load_workbook(book, read_only=True).active.values)
tests = sheet[0][3:-1]
names = [r[0] for r in sheet[1:]]
assert len(tests)==30 and len(set(names))==221 and sheet[0][-1]=='Combined'
N = 20090
M = N*len(tests)
local = {(r[0], k): D(str(y)) for r in sheet[1:] for k, y in zip(tests, r[3:-1])}
rank = {(g,k): sum(local[h,k]<=y for h in names) for (g,k),y in local.items()}
low = [cell for cell,y in local.items() if 0<y<D('.1')]
tiny = [cell for cell in low if local[cell]<D('1e-7')]
assert len(low)==373 and len(tiny)==57

# 2017 source returns 1-pchisq(...). For these small positive probabilities
# the subtracted double is in [0.5,1] with spacing 2^-53. For a BH plateau
# ending at rank r, q*r/n must be one of the attainable probabilities.
def units(cell, n=N, more=0):
    return local[cell]*(rank[cell]+more)*2**53/n
def passes(value):
    return abs(value-round(value)) <= D('1e-14')*value
scores = {n:sum(passes(units(cell,n)) for cell in tiny) for n in range(19500,20501)}
print('Most matches among 57 small cells:', sorted(scores.items(),key=lambda z:-z[1])[:4])
assert scores[N]==57 and max(s for n,s in scores.items() if n!=N)==2
bad = [cell for cell in low if not passes(units(cell))]
assert Counter(k for g,k in bad)=={'ESCA':5,'PAAD':2}
print('Visible end ranks inconsistent with the 2017 calculation under complete reporting')
for cell in sorted(bad,key=lambda c:(c[1],rank[c])):
    print(*cell, 'q',local[cell], 'rank',rank[cell], 'units',units(cell), 'at rank+1',units(cell,more=1))
    assert passes(units(cell,more=1))
# The same +1 shift can be applied consistently to an entire suffix of these columns.
for cell in low:
    k = cell[1]
    shift = int((k=='ESCA' and rank[cell]>=4) or (k=='PAAD' and rank[cell]>=8))
    assert passes(units(cell,more=shift))
print('All 373 positive q<0.1 pass after one possible rank shift in each of two columns.')

# Diagnostic only. Pretend the reported local plateau endpoints are complete
# and assign each plateau's largest possible p to each visible member.
# Leave the unreported hypotheses at 1. BH is not invertible in general.
# The Combined column is used ONLY after constructing this proxy.
guess = {cell:min(D(1),y*rank[cell]/N) for cell,y in local.items()}
order = sorted(guess,key=guess.get)
adjusted = {}
running = D(1)
for i in range(len(order),0,-1):
    cell = order[i-1]
    running = min(running, M*guess[cell]/i)
    adjusted[cell] = running
proxy = {g:min(adjusted[g,k] for k in tests) for g in names}
printed = {r[0]:D(str(r[-1])) for r in sheet[1:]}
a = {g for g in names if proxy[g]<D('.05')}
b = {g for g in names if printed[g]<D('.05')}
assert len(a)==178 and len(b)==179 and not a-b and b-a=={'FAM104A'}
print('Proxy, printed, only in proxy, only in print:',len(a),len(b),sorted(a-b),sorted(b-a))
# If both local and joint BH values are active at these ranks for the same
# cell, the ratio gives the implied global rank. The ratios are a diagnostic.
for g,k in [('KRT5','HNSC'),('EPS8','BLCA'),('FAM104A','BRCA'),('OR11H1','PANCANCER')]:
    cell=g,k
    implied = 30*rank[cell]*local[cell]/printed[g]
    print(g,k,'local rank',rank[cell],'proxy joint rank',order.index(cell)+1,
          'implied joint rank',implied,'proxy q',proxy[g],'printed q',printed[g])
    assert passes(implied)
# A deletion-only test, holding all retained p values fixed.
first = min(printed[g] for g in names if g not in b)
print('Deleting 49 full gene rows can give no adjusted value below',
      first*(N-49)/N, 'among the 42 printed nonqualifiers.')
assert first*(N-49)/N > D('.05')

# Test one possible completion of the two ranks suggested by local values
# alone. Dummy tied entries represent slots, not identified genes.
guess2 = guess.copy()
for k in ('ESCA','PAAD'):
    cutoff = min(local[c] for c in bad if c[1]==k)
    for g in names:
        cell = g,k
        if local[cell]>=cutoff:
            guess2[cell]=min(D(1),local[cell]*(rank[cell]+1)/N)
        if local[cell]==cutoff:
            guess2['unreported',k]=guess2[cell]
order2 = sorted(guess2,key=guess2.get)
adj2 = {}
running = D(1)
for i in range(len(order2),0,-1):
    cell = order2[i-1]
    running = min(running,M*guess2[cell]/i)
    adj2[cell] = running
q2 = {g:min(adj2[g,k] for k in tests) for g in names}
c = {g for g in names if q2[g]<D('.05')}
print('Two-slot diagnostic, visible names only:',len(c),'differences',sorted(c^b),
      'FAM104A',q2['FAM104A'],'exact to 1e-12 among qualifiers',
      sum(abs(q2[g]-printed[g])<D('1e-12') for g in b))
