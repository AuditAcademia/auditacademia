"""Check all four S4 brackets from vertical marker positions, one value per mouse.
Usage: python s4.py [supplement.pdf]. Uses the standard library for statistics.
"""
from itertools import combinations, product
from math import comb
from pathlib import Path
import csv, hashlib, sys

root = Path(__file__).resolve().parent
if len(sys.argv) > 1:
    import fitz
    f = Path(sys.argv[1])
    assert hashlib.sha256(f.read_bytes()).hexdigest() == '3f7e27f888b408deb70eca313e44979ba46fd4f8feaa191bd96430b896178bde'
    with fitz.open(f) as doc:
        plot = doc[4].get_pixmap(matrix=fitz.Matrix(6,6), clip=fitz.Rect(73,149,300,243))
        assert (plot.width,plot.height)==(1362,564)
        # Check that each coordinate touches a dark marker. Assignment to
        # group and reading the centers are manual, not an automatic segmentation.
        for row in csv.DictReader((root/'s4-centres.csv').read_text().splitlines()):
            for i in range(1,5):
                x,y = int(row['x'+str(i)]),int(row['y'+str(i)])
                assert min(plot.pixel(x+dx,y+dy)[0] for dx in range(-10,11)
                           for dy in range(-10,11)) < 60

# With four nonzero matched differences the most extreme signed rank sum
# occurs only for four signs in agreement, regardless of their magnitudes.
signs = [sum(i*s for i,s in enumerate(z,1)) for z in product((-1,1),repeat=4)]
p_pair = sum(abs(s)==10 for s in signs)/len(signs)
# With four of eight independent mice in each arm, every possible assignment
# has equal probability under the null. Absolute centered rank sum is maximal
# when all four members rank above or below all four in the other arm.
ranks = [sum(c)-18 for c in combinations(range(1,9),4)]
p_ind = sum(abs(s)==8 for s in ranks)/len(ranks)
assert len(ranks)==comb(8,4)==70 and p_ind==2/70 and p_pair==2/16
rows=list(csv.DictReader((root/'s4-centres.csv').read_text().splitlines()))
assert len(rows)==8
print('Two-sided exact P at complete separation, paired:',p_pair,'independent:',p_ind)
for i in range(0,8,2):
    a,b = rows[i:i+2]
    assert (a['group'],b['group'])==('LPS','saline')
    for k in ('schedule','amount','printed'):
        assert a[k]==b[k]
    gap=min(int(b['y'+str(j)]) for j in range(1,5))-max(int(a['y'+str(j)]) for j in range(1,5))
    # Up is larger. The groups remain separated at +/- 2 pixels per point.
    assert gap>4
    threshold={'**':.01,'***':.001}[a['printed']]
    assert min(p_ind,p_pair)/2>threshold  # even allowing a one-sided analysis
    print(a['schedule'],a['amount'],a['printed'],'separation in pixels',gap)
# With equal P for all four tests, Holm yields four times the raw P.
print('Holm across four S4 brackets, paired:',4*p_pair,'independent:',4*p_ind)
