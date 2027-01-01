"""python validation.py SOURCE_DIR. Generate predictions without using the measured SD to fit values."""
from trace import *
from scipy.stats import ttest_ind
val=[['arm','day','mean_only_candidate','predicted_group_mean','PDF_mean','predicted_SD','PDF_SD','SD_error','best_mean_RMSE','runnerup_mean_RMSE','ordered_factors','leave_visit_out_predicted_mean','leave_visit_out_predicted_SD','distinct_best_ties_on_remaining_5_dates']]
for i in [1,2]:
    z=groups(v)[i][-6:]
    p=np.array([r[4:6] for r in infer[1:] if r[0]==names[i]][-6:],dtype=float)
    def refit(keep):
        u=6*p[keep,0]-z[keep].sum(1)
        f=factors[:,keep]
        starts=f@u/(f*f).sum(1)
        paths=starts[:,None]*factors
        m=(paths+z.sum(1))/6
        err=np.sqrt(np.mean((m[:,keep]-p[keep,0])**2,axis=1))
        k=err.argmin()
        return m[k],sdadd(z,paths[k]),paths[k],k,np.sort(err)[:2],sum(abs(err-err[k])<1e-9)
    m,sd,a,k,error,_=refit(np.ones(6,dtype=bool))
    print(names[i],'mean-only fit',paths[k],error, 'worst SD error',abs(sd-p[:,1]).max())
    for j,day in enumerate(vdays[-6:]):
        m2,s2,x2,k2,er2,ties=refit(np.arange(6)!=j)
        # Missing first or last points leave at least one step free. Do not select a prediction in a tie.
        val.append([names[i],day,a[j],m[j],p[j,0],sd[j],p[j,1],sd[j]-p[j,1],*error,','.join(map(str,paths[k])),m2[j] if ties==1 else '',s2[j] if ties==1 else '',ties])
assert max(abs(r[7]) for r in val[1:])<2
write('predict_bars',val)
# Direct plot-only test. If 5 values have same mean and SD as the 6-source group, an extra value is not identified.
# Compare each plotted arm with its own 5- or 6-member table and hold out ALL SDs in the path search.
print('Exploratory endpoint tests. The second set uses modeled values and is excluded from the study results.')
for n in [5,6]:
    zz=[u[-1] for u in groups(v)]
    if n==6:
        for i in [1,2]:zz[i]=np.r_[zz[i],val[i*6][2]]
    for i,j in [(0,1),(0,2),(2,3)]:
        print(len(zz[i]),len(zz[j]),i,j,ttest_ind(zz[i],zz[j]).pvalue)
# Targeted tests across every sheet. Score only positive neighbors, using raw float cached values.
finger=[['source','sheet','direction','defined_pairs','same_6n_grid_pairs','ratios_17_12_or_167_118','plus_10_78','adjacent_6_identical_nonzero_deltas_diverse_inputs','adjacent_6_identical_nonunit_ratios_diverse_inputs']]
detail=[['source','sheet','direction','first_pair','last_pair','type','value']]
for rec in csv.DictReader((out/'manifest.tsv').open(),delimiter='\t'):
    p=book if rec['source']=='29905.4' else src/rec['file']
    assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256']
    for name,raw,_ in read(p):
        z={k:float(t) for k,t in raw.items()}
        if rec['source']=='39401.4' and name=='Figure 4':
            q=np.array([[z[i,j] for j in range(3,7)] for i in range(98,104)])
            print('Yan 4i triplets at reported precision',q,'p',ttest_ind(q[3:,2],q[3:,3]).pvalue)
            write('yan4i',[['row','C','D','E','F']]+[[98+i,*t] for i,t in enumerate(q)])
        for dr,dc,way in [(1,0,'down'),(0,1,'right')]:
            adj={k:(x,z[k[0]+dr,k[1]+dc]) for k,x in z.items() if x>0 and z.get((k[0]+dr,k[1]+dc),0)>0}
            ratios=[y/x for x,y in adj.values()]
            nratio=ndelta=0
            for (i,j),(a,c) in adj.items():
                pairs=[adj.get((i+dc*q,j+dr*q)) for q in range(6)]
                if None in pairs or min(len(set(v)) for v in zip(*pairs))<4:continue
                for test0,value,kind in [(all(abs(y-x-(c-a))<1e-7 for x,y in pairs) and abs(c-a)>1e-7,c-a,'delta'),(all(abs(y/x-c/a)<.0000005 for x,y in pairs) and abs(c/a-1)>.000001 and c/a>.000001,c/a,'ratio')]:
                    if not test0:continue
                    if kind=='ratio':nratio+=1
                    else:ndelta+=1
                    tag=lambda h:col(j+dr*h)+str(i+dc*h)+'-'+col(j+dr*h+dc)+str(i+dc*h+dr)
                    detail.append([rec['source'],name,way,tag(0),tag(5),kind,value])
            finger.append([rec['source'],name,way,len(adj),sum(round(r,6) in K for r in ratios),sum(round(r,6) in (1.416667,1.415254) for r in ratios),sum(abs(y-x-10.78)<1e-7 for x,y in adj.values()),ndelta,nratio])
write('specific_screen',finger);write('six_windows',detail)
for k in sorted(set(r[0] for r in finger[1:])):print(k,np.array([r[3:] for r in finger[1:] if r[0]==k]).sum(0))
print('totals related',np.array([r[3:] for r in finger[1:] if r[0]!='29905.4']).sum(0))
