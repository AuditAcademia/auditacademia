"""Run with mortality.zip population.zip DatasetS1.xlsx. Processes public source files locally."""
from pathlib import Path
import csv, json, sys, zipfile, io
from math import exp,log
from openpyxl import load_workbook
import numpy as np
from scipy.optimize import brentq,least_squares
from scipy.special import logsumexp

def rows(path):
    with zipfile.ZipFile(path) as z, z.open(z.namelist()[0]) as f:
        stream=io.TextIOWrapper(f,encoding='latin-1')
        header=next(stream).strip().split(',')
        for line in stream:
            if not line.startswith('4310,,,'): continue
            a=dict(zip(header,next(csv.reader([line]))))
            if a['Year'] in ('1950','1951') and a['Sex'] in ('1','2'):
                # Both formats use the same bins from 25 onward (WHO Annex 1).
                assert a['Frmat']==('02' if 'Pop1' in a and a['Year']=='1951' else '01')
                yield a

def ages(row,name):
    assert not row[name+'24'] and not row[name+'25']
    return [int(row[name+str(i)]) for i in range(11,24)]

def coef(t,y,weights=None):
    x=np.log(t)
    x=x-np.average(x,weights=weights)
    return np.average(x*np.log(y),weights=weights)/np.average(x*x,weights=weights)

def log_poisson(t,d,p,at):
    # At fixed slope, total expected deaths match observed deaths.
    x=np.log(t)
    def err(b):
        return np.average(x,weights=p*t**b)-np.average(x,weights=d)
    slope=brentq(err,-30,30)
    return slope,log(d.sum())-logsumexp(np.log(p)+slope*x)+slope*log(at)

def variations(t,D,P):
    d,p=D.sum(0),P.sum(0)
    r=d/p
    x=np.round(np.log10(t),2)
    y=np.round(np.log10(1e6*r),2)
    values=dict(pooled=coef(t,r),year1950=coef(t,D[0]/P[0]),year1951=coef(t,D[1]/P[1]),
                mean_annual=coef(t,(D/P).mean(0)),rounded=coef(t,np.round(r*1e6)),
                two_decimals=coef(10**x,10**y),age_minus_half=coef(t-.5,r),age_plus_half=coef(t+.5,r),
                population=coef(t,r,p),deaths=coef(t,r,d),poisson=log_poisson(t,d,p,85)[0])
    for i in range(10):
        keep=np.arange(10)!=i
        values['omit_'+str(t[i])]=coef(t[keep],r[keep])
    return values

def curves(t,y,test):
    ly=np.log(y)
    def straight(f,b=None):
        if b is None:
            x=f(t)-f(t).mean()
            b=(x@ly)/(x@x)
        return (ly-b*f(t)).mean()+b*f(test)
    yield 'six',straight(np.log,6)
    yield 'power',straight(np.log)
    yield 'exponential',straight(lambda z:z)
    yield 'IM-I',straight(lambda z:z,.044)
    def fit(model,starts,bounds):
        # Profile out the intercept for all three nonlinear log-rate curves.
        def centered(z):
            residual=model(t,*z)-ly
            return residual-residual.mean()
        solutions=[least_squares(centered,s,bounds=bounds,ftol=1e-12,xtol=1e-12,gtol=1e-12,max_nfev=2000)
                   for s in starts]
        win=min(solutions,key=lambda m:m.cost)
        assert win.success
        z=win.x
        return model(test,*z)+(ly-model(t,*z)).mean()
    def immune(a,tau):
        return -np.log(np.expm1(np.exp(.044*(tau-a))))
    yield 'IM-II',fit(immune,[[20],[60],[95]],([-100],[150]))
    def ad(a,lnB,k):
        return np.log(-np.expm1(-np.exp(lnB)*np.expm1(k*a)))
    yield 'AD57',fit(ad,[[-5,.08],[-10,.15],[-20,.3]],([-60,.00001],[5,.7]))
    def frailty(a,b,L):
        return b*np.log(a)-np.logaddexp(0,(b+1)*np.log(a/L))
    yield 'frailty',fit(frailty,[[4,50],[7,80],[10,150]],([.01,1],[40,10000]))

def who(mort,pop):
    marks=json.loads(Path(__file__).with_name('marks.json').read_text())
    P={(a['Year'],a['Sex']):ages(a,'Pop') for a in rows(pop)}
    assert len(P)==4
    D={}
    for row in rows(mort):
        assert row['List']=='07A'
        key=(row['Cause'],row['Year'],row['Sex'])
        assert key not in D
        D[key]=row
    years=('1950','1951')
    out={}
    differences={}
    age=np.arange(27.5,85,5)
    for panel in marks:
        label=panel['label']
        code=panel['who']
        if not code: continue
        same=code not in ('A047','A053')
        sex='1' if label.endswith(' M') else '2'
        dd=np.array([ages(D[code,z,sex],'Deaths') for z in years])
        pp=np.array([P[z,sex] for z in years])
        d,p=dd.sum(0),pp.sum(0)
        rate=d/p
        keep=rate[:10]>0
        assert keep.sum()==(9 if label=='Prostate M' else 10) and min(rate[10:])>0
        t,y=age[:10][keep],rate[:10][keep]
        slope=coef(t,y)
        def extrap(start):
            use=t>=start
            return np.exp(np.log(y[use]).mean()+coef(t[use],y[use])*(log(85)-np.log(t[use]).mean()))
        poisson,log85=log_poisson(age[:10],d[:10],p[:10],85)
        ext=rate[:12]>0
        out[label]=dict(code=code,match=bool(same),b=slope,b84=coef(age[ext],rate[:12][ext]),
                        poisson=poisson,late=rate[-1]/rate[-2],at85=rate[-1]/extrap(25),
                        from35=rate[-1]/extrap(35),from45=rate[-1]/extrap(45),poisson85=rate[-1]/exp(log85))
        if same:
            differences[label]={k:v-np.log(rate[10:12]) for k,v in curves(t,y,age[10:])}
        if label=='Rectum M':
            var=variations(t,dd[:,:10],pp[:,:10])
            assert len(var)==21
    assert len(differences)==10
    # A diagnostic only. Pooling sex groups changes the population under study.
    both_d=sum(np.array(ages(D['A048',z,s],'Deaths')) for z,s in P)
    both_p=sum(np.array(pp) for pp in P.values())
    both_b=coef(age[:10],both_d[:10]/both_p[:10])
    table={}
    for name in next(iter(differences.values())):
        def score(restrict):
            err=np.concatenate([models[name] for label,models in differences.items()
                                if not restrict or next(a['table'] for a in marks if a['label']==label)])
            assert len(err)==(10 if restrict else 20)
            return [np.mean(err**2)**.5,np.exp(np.median(abs(err)))]
        table[name]=[round(float(k),6) for k in score(False)+score(True)]
    threshold={sex:all(int(D['A058',z,sex]['Deaths1'])>1000 for z in years) for sex in ('1','2')}
    return dict(panels=out,sensitivity=var,scores=table,leukaemia_eligible=threshold,
                both_sexes=both_b)

def palmer(sheet):
    w=load_workbook(sheet,data_only=True,read_only=True)
    data=list(w['Cancers'].iter_rows(min_row=1,max_row=102,values_only=True))
    assert data[0][7]=='IM-II:R^2' and data[0][12]=='PLM:R^2'
    rows=data[1:]
    assert len(rows)==101 and len({r[0] for r in rows})==101
    immune={r[0] for r in rows if r[7]>.95}
    power={r[0] for r in rows if r[12]>.95}
    crc=next(r for r in rows if r[0]=='Colon and Rectum')
    w.close()
    return dict(n=len(rows),immune=len(immune),power=len(power),both=len(immune&power),
                neither=len(rows)-len(immune|power),crc=[crc[7],crc[12],crc[9]],
                effective_powers=[log(114.2)/log(7.81),log(16.2)/log(3.23)])

if __name__=='__main__':
    mort,pop,sheet=sys.argv[1:4]
    answers=dict(history=who(mort,pop),palmer=palmer(sheet))
    if '--json' in sys.argv:
        print(json.dumps(answers,allow_nan=False))
    else:
        for k,v in answers['history']['panels'].items():
            print(k,v['code'],*(round(v[j],5) for j in ('b','b84','poisson','late','at85','from35','from45','poisson85')))
        for k in ['sensitivity','scores','leukaemia_eligible','both_sexes']:
            print(k,answers['history'][k])
        print('Palmer',answers['palmer'])
