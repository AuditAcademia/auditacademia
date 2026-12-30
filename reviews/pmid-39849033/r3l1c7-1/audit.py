"""Independent reconstruction. Usage: python audit.py article.pdf supplement.xlsx
Only aggregate summaries are printed. No patient or pair identifiers are inferred.
"""
from pathlib import Path
from hashlib import sha256
import sys, io, itertools, math
import fitz
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from ortools.sat.python import cp_model
import statsmodels.api as sm
from openpyxl import load_workbook

pdf, book = map(Path, sys.argv[1:])
for p in (pdf, book):
    print('SHA256', sha256(p.read_bytes()).hexdigest())
assert sha256(book.read_bytes()).hexdigest() == '5995e306b40d1823cb385cc675fbba8685f18ed2d3b45b2ec30261ca78d70d78'
wb = load_workbook(book, read_only=True, data_only=False)
assert wb.sheetnames == ['Sheet1']
rows = list(wb.active.values)
assert len(rows)==356 and all(len(r)==27 and None not in r for r in rows)
assert [r[-1] for r in rows[1:]] == list(range(1,356))
blocks = [[r[1:-1] for r in rows[1+i:37+i]] for i in range(0,180,36)]
assert all(b==blocks[0] for b in blocks) and len(set(blocks[0]))==36
assert len(set(r[1:-1] for r in rows[181:]))==175
d = pd.DataFrame(rows[1:], columns=[h.strip() for h in rows[0]])
assert (d.Group.to_list()==[0]*180+[1]*175)
assert len(d.drop_duplicates(subset=d.columns[1:26]))==211
print('Control blocks',len(blocks),'identical profiles per block',len(blocks[0]),'ACS profiles',175)
u, a = d.iloc[:36], d.iloc[180:]
once = pd.concat([u,a])
for tag,x in [('all rows',d),('all profiles once',once)]:
    print(tag,'N, mean age, SD, gender=1 fraction',len(x),x.Age.mean(),x.Age.std(),x.gender.mean())

# Native PDF pixels, zero based. Approximate origin and slopes read from Figure 2 ticks.
doc=fitz.open(pdf)
def bitmap(page):
    ref=max(doc[page-1].get_images(), key=lambda t:t[2]*t[3])[0]
    return Image.open(io.BytesIO(doc.extract_image(ref)['image']))

gray=np.asarray(bitmap(7).convert('L'))
assert gray.shape==(530,2008)
def inks(x):
    panels=[(134+5.01*x.Age,69-2.278*x.EATD),
            (739+2.62*x.EATV,51-2.37*x.EATD),
            (1412+25.67*(x.BMI-15),413-1.755*x.EATV)]
    return np.array([gray[np.rint(v).astype(int),np.rint(h).astype(int)] for h,v in panels]).max(axis=0)

for threshold in [80,100,110,120,130,140,160]:
    print('Fig 2 gray cutoff, positive control and ACS profiles',threshold,
          (inks(u)<=threshold).sum(),(inks(a)<=threshold).sum())
for threshold in [100,110,130,140,160]:
    for group in [u,a]:
        assert np.array_equal(inks(group)<=threshold,inks(group)<=120)
visible=inks(u)<=120
cases=a.iloc[inks(a)<=120]
assert visible.sum()==33 and len(cases)==96

# Reconstruct one candidate set of control profile counts. Use Fig 2 membership,
# six Table 3 counts, BMI moments and broad order-statistic brackets only.
# A quartile between order stats k and k+1 has at least k <= Q and
# no more than k strictly below Q. Allow half of a printed 0.01 unit.
model=cp_model.CpModel()
w=[model.NewIntVar(1,5,'weight'+str(i)) if ok else model.NewIntVar(0,0,'absent'+str(i))
   for i,ok in enumerate(visible)]
def bounds(values,lo,hi):
    model.AddLinearConstraint(sum(int(v)*n for v,n in zip(values,w)),
                              math.ceil(lo-1e-7),math.floor(hi+1e-7))
bounds(np.ones(36),96,96)
for col,count in [(5,51),(6,14),(7,5),(8,34),(9,44),(11,39)]:
    bounds(u.iloc[:,col],count,count)
dev=np.rint(100*(u.BMI-24.4))
bounds(dev,-48,48)
bounds(dev**2,95*212.5**2,95*213.5**2+96*.5**2)
qt={2:[108,114.46,124.30],4:[54,61,70],12:[114,127,142.25],13:[71,75,88],
    14:[5.6,5.8,6.18],15:[4.65,5.02,5.46],16:[.9,1.18,1.59],17:[.96,1.2,1.34],
    22:[.42,.8,1.8],23:[1.38,1.51,2],24:[2.65,3.51,4.32]}
for j,t in qt.items():
    for k,target in zip([24,48,72],t):
        bounds(u.iloc[:,j]<=target+.0051,k,96)
        bounds(u.iloc[:,j]<target-.0051,0,k)
solver=cp_model.CpSolver()
solver.parameters.num_search_workers=1
assert solver.Solve(model)==cp_model.OPTIMAL
weights=np.array([solver.Value(v) for v in w])
model.AddForbiddenAssignments(w,[weights.tolist()])
assert solver.Solve(model)==cp_model.INFEASIBLE
print('Frequency histogram for control weights 0 through 5',np.bincount(weights))
controls=u.iloc[np.repeat(np.arange(len(u)),weights)]
matched=pd.concat([controls,cases])
unique=pd.concat([u.iloc[visible],cases])
print('Mean age, SD, male count and BMI for reconstructed sample',
      matched.Age.mean(),matched.Age.std(),matched.gender.sum(),matched.BMI.mean())
print('Control and case diabetes 1 counts',controls['Diabetes mellitus'].sum(),cases['Diabetes mellitus'].sum())
print('Control and case mean density, SD',controls.EATD.mean(),controls.EATD.std(),cases.EATD.mean(),cases.EATD.std())
print('Postmatch and single-copy group sizes',len(matched),len(unique))
cols=[1,4,5,6,7,8,9,10,11]
for data,target in [(d,[-.643,-.519,.037,-.302,-.175,-.342,.020,-.055,-.161]),
                    (matched,[.009,.015,-.147,.030,-.045,-.170,.105,-.086,.021])]:
    x=data[data.Group==0].iloc[:,cols]
    y=data[data.Group==1].iloc[:,cols]
    smd=(x.mean()-y.mean())/np.sqrt((x.var()+y.var())/2)
    print('SMD control minus case',smd.round(3).tolist())
    assert smd.round(3).tolist()==target
# Existence check only. Sorting both groups gives a feasible one-to-one assignment.
design=sm.add_constant(d.iloc[:,cols])
logit=design@sm.Logit(d.Group,design).fit(disp=0).params
print('Largest logit separation in sorted pairing',
      np.abs(np.sort(logit.loc[cases.index])-np.sort(logit.loc[controls.index])).max())

for j,k in [(3,4),(3,2),(2,1)]:
    x,y=matched.iloc[:,j],matched.iloc[:,k]
    print(x.name,y.name,'Pearson then Spearman',stats.pearsonr(x,y),stats.spearmanr(x,y))
print('Table 3 checks. Reconstructed controls minus ACS, equal-variance t and two-sided rank |z| without continuity correction')
for j in [1,2,3,4,*range(12,26)]:
    x,y=controls.iloc[:,j],cases.iloc[:,j]
    t=stats.ttest_ind(x,y)
    mw=stats.mannwhitneyu(x,y,method='asymptotic',use_continuity=False)
    print(x.name,'t, p, abs(z), p',np.round([t.statistic,t.pvalue,stats.norm.isf(mw.pvalue/2),mw.pvalue],7))
print('Density t from printed means and SDs',(-111.6+95.9)/np.sqrt((11.48**2+11.12**2)/96))
for column in ['EATD','ApoA','ApoB']:
    test=stats.ttest_ind(u[column],a[column])
    rank=stats.mannwhitneyu(u[column],a[column],method='asymptotic',use_continuity=False)
    print('Original 36 vs 175',column,'t, p, absolute z, p',test.statistic,test.pvalue,stats.norm.isf(rank.pvalue/2),rank.pvalue)
print('Table 4 volume p from B / SE',2*stats.norm.sf(.637/.228))
print('Controls and cases coded 1 before matching',d.groupby('Group')['Diabetes mellitus'].sum().to_list())
print('Published EATV and TG maximum possible AUC if specificity literal',1-54*86/9216,1-58*84/9216)
print('EATV upper bound from abs(Z) rounded to 3 decimals with no ties and 0.5 allowance',
      .5+(3.9525*np.sqrt(96*96*193/12)+.5)/(96*96))
for j,k in zip([3,2,16,4],[-111.5,127.21,1.75,61.5]):
    x,y=cases.iloc[:,j],controls.iloc[:,j]
    assert (x==k).sum()+(y==k).sum()==0
    print(x.name,k,'TP FP TN FN',sum(x>k),sum(y>k),sum(y<k),sum(x<k))

# Compare paired markers on the same rows. DeLong placement variance here assumes
# independent rows within each group. This is a sensitivity exercise only.
def analysis(tag,data):
    yes,no=data[data.Group==1],data[data.Group==0]
    def score(col):
        x=yes[col].to_numpy()[:,None]
        y=no[col].to_numpy()[None,:]
        h=(1+np.sign(x-y))/2
        assert abs(h.sum()-stats.mannwhitneyu(x.ravel(),y.ravel()).statistic)<1e-6
        return h
    print(tag,'median volume and mean density for cases then controls',
          [(g.EATV.median(),g.EATD.mean()) for g in (yes,no)])
    h=[score(n) for n in ['EATD','EATV','Triglyceride','Age']]
    delta=h[0]-h[1]
    se=math.sqrt(delta.mean(0).var(ddof=1)/len(no)+delta.mean(1).var(ddof=1)/len(yes))
    print(tag,'AUCs density volume TG age',np.round([t.mean() for t in h],7),
          'difference and illustrative 95% interval',np.round(delta.mean()+se*np.array([0,-1.96,1.96]),6))
    for js in [[2],[3],[2,3,4,16]]:
        x=data.iloc[:,js]
        m=sm.Logit(data.Group,sm.add_constant((x-x.mean())/x.std()))
        fit=m.fit(disp=False)
        print(tag,js,'OR per sample SD, 95% CI and p',
              np.c_[np.exp(fit.params.iloc[1:]),np.exp(fit.conf_int().iloc[1:]),fit.pvalues.iloc[1:]].round(7).tolist())
        if tag=='weighted' and len(js)==4:
            groups=pd.factorize(pd.MultiIndex.from_frame(data.iloc[:,1:26]))[0]
            robust=m.fit(disp=False,cov_type='cluster',cov_kwds={'groups':groups})
            print('Repeated-profile sandwich p-values',robust.pvalues.iloc[1:].round(7).tolist())
for tag,data in [('weighted',matched),('matched-once',unique),('full',d),('full-once',once)]:
    analysis(tag,data)

# Figure 3. Integrate visible traces against the axis frame. The top and bottom
# borders can obscure the curves. Interpolate interior gaps, extend end levels.
im=np.asarray(bitmap(8).convert('RGB')).astype(float)
assert im.shape==(1813,2008,3)
r,g,b=im.transpose(2,0,1)
masks={'volume':(b-r>65)&(b-g>30)&(g-r>10),'density':(g-r>60)&(g-b>40),
       'TG':(r-g>50)&(b-g>48),'age':(r-b>25)&(g-b>25)&(r-g<24)}
def area(mask,x0=179,x1=1798,y0=1631,y1=9):
    xs=np.arange(x0,x1+1)
    y=np.array([np.median(p) if len(p:=np.flatnonzero(mask[y1:y0+1,x])) else np.nan for x in xs])
    good=np.isfinite(y)
    line=1-np.interp(xs,xs[good],y[good])/(y0-y1)
    return (line[1:]+line[:-1]).mean()/2
for name,mask in masks.items():
    print('Figure 3 approximation plus two 3-pixel frame shifts',name,
          [round(area(mask,179+i,1798+i,1631+i,9+i),5) for i in (0,-3,3)])
