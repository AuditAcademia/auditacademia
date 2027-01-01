"""python check.py SOURCE_DIR. Run scan.py first. Original PDF drawings read with PyMuPDF 1.25.1."""
import sys,math,itertools,csv,base64,hashlib,io
from pathlib import Path
import fitz,openpyxl
import numpy as np
from scipy import stats
from decimal import Decimal as D,ROUND_HALF_UP
from scan import write,col,read
from collections import Counter
out=Path(__file__).resolve().parent
src=Path(sys.argv[1])
book=next(src.rglob('41467_2022_29905_MOESM4_ESM.xlsx'))
def checked(p,h):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return fitz.open(p)
paper=checked(book.parent/'article.pdf','93065587b208484166740b4b7b4d8a5484fc628f5280588e6cca2fc597547e58')
supp=checked(book.parent/'41467_2022_29905_MOESM1_ESM.pdf','67f5cc9f645fc053620d7a6dca40ab3d233e22288e0124c585ec32f3419e1964')
assert hashlib.sha256(book.read_bytes()).hexdigest()=='56d02b7a93de20c5a3c5dbc94aad0251f76f6e2f9a5491ae8dffe622b5fba75d'
s={title:{a:float(v) for a,v in raw.items()} for title,raw,meta in read(book)}
def block(sh,row,column,nr,nc):
    return np.array([[s[sh].get((r,c),np.nan) for c in range(column,column+nc)] for r in range(row,row+nr)])
def groups(x):return np.split(x,[6,11,16],axis=1)
def clean(x):return x[np.isfinite(x)]
names=['Control','4-CBA','RT','Both']
v=block('Fig.6',52,2,10,22)
b=block('Fig.S7',21,2,8,22)
mass=list(map(clean,block('Fig.6',64,2,6,4).T))
vdays=block('Fig.6',52,1,10,1).ravel().astype(int)
bdays=block('Fig.S7',21,1,8,1).ravel().astype(int)
tests=[['panel','input','contrast','n1','n2','first_mean','second_mean','two_sided_equal_variance_P','Welch_P','four_arm_pooled_Bonferroni_x6','four_arm_pooled_Sidak_x6']]
def welch(a,b):
    x=a.var(ddof=1)/len(a);y=b.var(ddof=1)/len(b)
    return 2*stats.t.sf(abs(a.mean()-b.mean())/(x+y)**.5,(x+y)**2/(x*x/(len(a)-1)+y*y/(len(b)-1)))
def test(panel,desc,x,labels=names):
    df=sum(map(len,x))-len(x);pool=sum(np.sum((z-z.mean())**2) for z in x)/df
    for i,j in itertools.combinations(range(len(x)),2):
        a,c=x[i],x[j];t=abs(a.mean()-c.mean())/math.sqrt(pool*(1/len(a)+1/len(c)))
        p=2*stats.t.sf(t,df)
        tests.append([panel,desc,labels[i]+' vs '+labels[j],len(a),len(c),a.mean(),c.mean(),2*stats.t.sf(abs(a.mean()-c.mean())/np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(c)-1)*c.var(ddof=1))/(len(a)+len(c)-2)*(1/len(a)+1/len(c))),len(a)+len(c)-2),welch(a,c),min(1,6*p) if len(x)==4 else '',-math.expm1(6*math.log1p(-p)) if len(x)==4 and p<1 else ''])
for i,d in enumerate(vdays):test('6n',d,[q[i] for q in groups(v)])
test('6o','weight',mass)
for day,row in zip(bdays,b):test('S7j',day,[q[0] for q in groups(row[None,:])])
for sh,panel,start in [('Fig.6','6q',8),('Fig.S7','S7f',14),('Fig.S7','S7h',20)]:
    test(panel,'fields only',block(sh,64 if sh=='Fig.6' else 2,start,6,4).T)
for r in tests:
    if r[0]=='6n' and r[1]==42:print('endpoint',r[2],r[7])
pair=[['arm','volume_cell','mass_cell','S7j_cell','mm3','g','body_g','g_per_ml_assuming_order','min_any_mass','max_any_mass']]
perm=[['group','n','rho_list_order','two_sided_permutation_P_list_order','permutations','density_min','density_max','min_CV','order_CV','max_CV','total_mass_g_per_ml','body_day42_mean_g','source_volume_range','source_mass_range_g']]
for i,(a,c,t) in enumerate(zip(groups(v),mass,groups(b))):
    x=a[-1];n=len(x);perms=np.array(list(itertools.permutations(c)))
    density=1000*perms/x;cv=density.std(1,ddof=1)/density.mean(1)
    rho=1-6*((stats.rankdata(perms,axis=1)-stats.rankdata(x))**2).sum(1)/(n*(n*n-1))
    for j,(u,m,g) in enumerate(zip(x,c,t[-1])):
        id=col([2,8,13,18][i]+j)
        pair.append([names[i],id+'61',col(i+2)+str(64+j),id+'28',u,m,g,1000*m/u,1000*c.min()/u,1000*c.max()/u])
    perm.append([names[i],n,rho[0],(abs(rho)>=abs(rho[0])-1e-10).mean(),len(perms),density.min(),density.max(),min(cv),cv[0],max(cv),1000*c.sum()/x.sum(),t[-1].mean(),np.ptp(x),np.ptp(c)])
    print('pairing',names[i],np.round(perm[-1][2:12],5))
write('order_sensitivity',perm);write('conditional_pairings',pair)
# Group-by-time comparison at visible PDF paths. No re-fit to plotted values.
graph=[['panel','arm','x','n','mean','SD','SEM','PDF_mean','PDF_half_bar','mean_PDF_minus_table','bar_minus_SD','bar_minus_SEM','abs_mean_error_points','abs_SD_error_points','abs_mean_error_px_300dpi','abs_cap_error_max_px_300dpi','PDF_x_pt','PDF_y_pt']]
markers={k:[] for k in ['6n','S2c','3l','S7j','S5a']}
def marker(panel,arm,x,y,sd=None):markers[panel].append((arm,x,y,sd))
def record(panel,i,day,z,X,Y,sc,base,bar):
    m=z.mean();sd=z.std(ddof=1);se=sd/len(z)**.5;ym=(base-Y)/sc
    a=abs(ym-m)*sc;d=bar/sc if bar is not None else None
    graph.append([panel,names[i],day,len(z),m,sd,se,ym,d,ym-m,d-sd if d!=None else '',d-se if d!=None else '',a,abs(bar-sd*sc) if d!=None else '',a*300/72,(a+abs(bar-sd*sc))*300/72 if d!=None else '',X,Y])
    marker(panel,i,X,base-m*sc,sd*sc)
infer=[['arm','day','lowest_possible_unlisted_value','highest_possible_unlisted_value','plot_mean','plot_SD','nearest_same_arm_duplication_max_error','nearest_any_same_day_duplication_max_error']]
for panel,p,vs,days,sc,base in [('6n',paper[10],v,vdays,84.388/2000,626.168),('S7j',supp[10],b,bdays,90.30/30,515.46)]:
    draw=p.get_drawings()
    if panel=='6n':
        curves=sorted([e for e in draw if abs(e['rect'].x0-92.966)<.1 and abs(e['rect'].y1-626.168)<.15 and len(e['items'])==12],key=lambda e:e['rect'].y0)
    else:curves=[draw[k] for k in (109,88,67,40)]
    assert len(curves)==4
    for i,(z,line) in enumerate(zip(groups(vs),curves)):
        pts=[o[-1] for o in line['items'][-len(days):]]
        if panel=='S7j':pts.insert(0,line['items'][0][1])
        assert len(pts)==len(days)
        for j,(X,Y) in enumerate(pts):
            bars=[e['rect'] for e in draw if e['type']=='s' and e['color']==line['color'] and abs(e['rect'].x0-X)<.05 and e['rect'].width<.05 and abs((e['rect'].y0+e['rect'].y1)/2-Y)<.051 and e['rect'].height>.05]
            assert len(bars)<=1
            bar=bars[0].height/2 if bars else None
            record(panel,i,days[j],z[j],X,Y,sc,base,bar)
            if panel=='6n' and z.shape[1]==5:
                y=(base-Y)/sc;a=z[j]
                def dif(q):
                    sd=np.sqrt((4*a.var(ddof=1)+(5/6)*(q-a.mean())**2)/5)
                    return np.maximum(abs((a.sum()+q)/6-y),abs(sd-bar/sc)) if bar else abs((a.sum()+q)/6-y)
                candidates=6*(y+np.linspace(-2,2,4001))-a.sum()
                opt=candidates[dif(candidates)<=2.00000001]
                infer.append([names[i],days[j],opt.min(),opt.max(),y,bar/sc if bar else None,min(dif(a)),min(dif(v[j]))])
        rr=graph[-len(days):];ds=[r for r in rr if r[8]!=None]
        print(panel,names[i],'max_mean, nbar, max_bar_err, max cap px @300dpi',*[round(float(h),5) for h in [max(abs(r[9]) for r in rr),len(ds),max([abs(r[10]) for r in ds],default=0),max([r[15] for r in ds],default=0)]])
write('figures',graph);write('extra_value_check',infer)
# S2c. 2 series, 17 separately encoded markers. Dose zero outside log scale. Highest blue dot not resolvable on its own.
d=supp[3].get_drawings()
s2=[['group','nM','n','mean_OD','SD_OD','SEM_OD','mean_minmax_percent','SD_group_scale','SEM_group_scale','mean_individual_minmax','SD_individual_minmax','relative_to_zero_only','marker_percent','marker_minus_minmax','error_px_at_300dpi','x_error_points']]
vals=block('Fig.S2',14,1,10,7)
def minmax(x):return (x-x.min(axis=0))/np.ptp(x,axis=0)*100
trials={'raw_OD':[],'group_minmax':[],'per_column_minmax':[]}
for i,aa in enumerate(np.split(vals[:,1:],2,axis=1)):
    mean=aa.mean(1);m=minmax(mean);each=minmax(aa);scaled=(aa-mean.min())*100/np.ptp(mean)
    for k,a in zip(trials,[aa,scaled,each]):trials[k].append(a)
    for j,od in enumerate(aa):
        dose=vals[j,0];y=None;ex=None
        if j:
            pred=331.32+29.18*(math.log10(dose)-2)
            marker('S2c',i,pred,161.08-.5112*m[j],.5112*scaled[j].std(ddof=1))
            if not(i==1 and j==9):
                rect=d[[278,270][i]+j-1]['rect'];y=(161.08-(rect.y0+rect.y1)*.5)/.5112
                ex=(rect.x1+rect.x0)*.5-pred
        s2.append([['EV','OE'][i],dose,3,mean[j],od.std(ddof=1),od.std(ddof=1)/3**.5,m[j],scaled[j].std(ddof=1),scaled[j].std(ddof=1)/3**.5,each[j].mean(),each[j].std(ddof=1),100*mean[j]/mean[0],y,y-m[j] if y!=None else '',abs(y-m[j])*.5112*300/72 if y!=None else '',ex])
for k,a in trials.items():
    for j,dose in enumerate(vals[:,0]):
        if k=='per_column_minmax' and j in [0,9]:continue
        test('S2c',k+' '+str(dose),[a[0][j],a[1][j]],['EV','OE'])
print('S2c max y, pixel, x',max(abs(r[-3]) for r in s2[1:] if r[-3]!=''),max(r[-2] for r in s2[1:] if r[-2]!=''),max(abs(r[-1]) for r in s2[1:] if r[-1]!=None))
write('S2c',s2);write('contrasts',tests)
