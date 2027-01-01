"""Independent checks of the numeric outputs and supplemental image comparison.
python verify.py article.pdf supplement.pdf   (also works with no PDFs for numeric checks)
"""
from pathlib import Path
from hashlib import sha256
import csv, sys, math
from itertools import combinations
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests

root = Path(__file__).resolve().parent
def read(name):
    with (root / name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))
def close(a,b):
    np.testing.assert_allclose(np.array(a,float),np.array(b,float),rtol=2e-6,atol=2e-6)
points = read('points.csv')
comp = read('comparisons.csv')
axes = {'2B':([380,436,492,548,604,660],range(80,29,-10)),
        '2E':([1144.5,1199.5,1254,1309,1364,1419],range(80,29,-10)),
        '4A':([62.5,182.5,303,423.5],range(55,39,-5)),
        '4C':([681.5,758.5,835.5,912.5,989.5,1067],range(80,29,-10))}
groups={}
for p in points:
    if p['used']!='True':
        continue
    v=np.polyval(np.polyfit(*axes[p['panel']],1),float(p['y']))
    assert abs(v-float(p['approx_um'])) < .06
    groups.setdefault((p['panel'],p['group']),[]).append(float(p['approx_um']))
assert len(groups)==23 and all(len(x)==5 for x in groups.values())
def u(a,b):
    return sum(1 if x>y else .5 if x==y else 0 for x in a for y in b)
pvals=[]
for row in comp:
    x,y=[groups[row['panel'],row[k]] for k in ['first','second']]
    test=stats.permutation_test((x,y),u,permutation_type='independent',n_resamples=np.inf,
                             vectorized=False,alternative='two-sided')
    close([test.statistic,test.pvalue],[row['U'],row['exact_p']])
    pvals.append(test.pvalue)
for method,partitions in [('holm',[(0,8),(8,12)]),('holm',[(0,4),(4,8),(8,10),(10,12)]),
                          ('holm',[(0,12)]),('fdr_bh',[(0,12)])]:
    col = 'BH_all' if method=='fdr_bh' else {1:'holm_all',2:'holm_figure_exact_p',4:'holm_panel'}[len(partitions)]
    for i,j in partitions:
        close(multipletests(pvals[i:j],method=method)[1],[q[col] for q in comp[i:j]])
for data in read('overall.csv'):
    hist=np.array([1],dtype=np.int64)
    target=0
    for j in range(5,9):
        a,b=[np.array(groups[data['panel'],arm+str(j)]) for arm in 'LS']
        target+=int(2*u(a,b))
        z=np.r_[a,b]
        scores=[int(2*u(z[list(idx)],np.delete(z,list(idx)))) for idx in combinations(range(10),5)]
        hist=np.convolve(hist,np.bincount(scores,minlength=51))
    assert int(hist.sum())==int(data['assignments'])
    assert int(hist[target:].sum()*2)==int(data['extreme'])
print('Verified 115 plotted markers, 12 exact tests, all panel, figure and joint corrections and 2 stratified results.')
if len(sys.argv)==1:
    sys.exit()
import fitz, cv2, io
from PIL import Image
for file,digest in zip(sys.argv[1:],['914696db967855ab4b6049a2b49ca0f3a71f9bab343138a7bc6c48229d35920f',
                                    '3f7e27f888b408deb70eca313e44979ba46fd4f8feaa191bd96430b896178bde'],strict=True):
    assert sha256(Path(file).read_bytes()).hexdigest()==digest
def raster(doc,page):
    img=doc.extract_image(doc[page-1].get_images()[0][0])
    return np.array(Image.open(io.BytesIO(img['image'])).convert('RGB'))[:,:,1].copy()
with fitz.open(sys.argv[1]) as d:
    for page,native in [(4,(1461,1640)),(6,(1236,1961))]:
        a=raster(d,page)
        assert a.shape==native
        for p in points:
            if p['panel'][0] != {4:'2',6:'4'}[page]:
                continue
            if p['used']!='True':
                continue
            x,y=round(float(p['x'])),round(float(p['y']))
            tile=a[y-16:y+17,x-16:x+17]
            assert tile.min()<50
with fitz.open(sys.argv[2]) as d:
    a,b=raster(d,5),raster(d,6)
    ca=[(x,y) for y in (275,431) for x in (1120,1326,1544,1750)]+[(1222,585),(1644,585)]
    cb=[(x,y) for y in (147,272) for x in (849,1014,1179)]
    patches=[z[y-54:y+37,x-80:x+80] for z,centers in [(a,ca),(b,cb)] for x,y in centers]
    def score(i,j):
        return cv2.minMaxLoc(cv2.matchTemplate(patches[i],patches[j][10:-10,10:-10],cv2.TM_CCOEFF_NORMED))[1]
    top=sorted([(score(i,j),i,j) for i,j in combinations(range(16),2)],reverse=True)
    assert top[0][1:]==(0,7)
    print('Highest two correlations in',len(top),'pairs:',top[:2])
assert math.comb(8,4)==70 and math.comb(10,5)==252
