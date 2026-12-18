"""Supplementary exploratory fits. Offline NumPy and SciPy, no external code or data."""
import csv
import hashlib
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.special import gammainc
from scipy.stats import weibull_min, gamma, lognorm, chi2

here = Path(__file__).resolve().parent
raw = (here/'cases.csv').read_bytes().replace(b'\r\n',b'\n')
print('cases.csv SHA256 (LF)',hashlib.sha256(raw).hexdigest())
rows = list(csv.DictReader(raw.decode('ascii').splitlines()))
B,U = [np.array([int(r['months']) for r in rows if r['group']==k]) for k in 'BU']
cut = chi2.ppf(.95,1)/2
rng = np.random.default_rng(5279523)


def interval(ll, peak):
    def target(t):
        return ll(t)-ll(peak)+cut
    return [brentq(target,.1,peak),brentq(target,peak,15)]


def aicc(ll,n,k):
    return 2*k-2*ll+2*k*(k+1)/(n-k-1)


def ks(x, family, k):
    # Refit the scale to each sample, including each simulated row.
    n = x.shape[-1]
    z = np.sort(x,axis=-1)
    if family == 'G':
        p = gammainc(k,k*z/z.mean(axis=-1,keepdims=True))
    else:
        p = -np.expm1(-z**k/(z**k).mean(axis=-1,keepdims=True))
    return np.maximum((np.arange(1,n+1)/n-p).max(axis=-1),
                      (p-np.arange(n)/n).max(axis=-1))


def simulate(x, family, k):
    observed = ks(x,family,k)
    tail = 0
    for _ in range(50):
        draw = rng.gamma if family == 'G' else rng.weibull
        samples = draw(k,size=(2000,len(x)))
        tail += np.count_nonzero(ks(samples,family,k)>=observed)
    return [observed,tail,(1+tail)/100001]


def group_fit(x,family,k,scale):
    # Probability of observing a completed month. Stable log difference.
    dist = family(k, scale=scale)
    s1, s2 = dist.logsf(x), dist.logsf(x+1)
    return (s1+np.log(-np.expm1(s2-s1))).sum()


def fits(x,name):
    n = len(x)
    def profile(k):
        return weibull_min.logpdf(x,k,scale=np.mean(x**k)**(1/k)).sum()
    kw = minimize_scalar(lambda k:-profile(k),bounds=(.1,10),method='bounded',
                         options={'xatol':1e-10}).x
    print(name,'Weibull profile',kw,interval(profile,kw))
    kg = gamma.fit(x,floc=0)[0]
    for fam,k,free in [('W',1,0),('W',2,0),('G',2,0),('G',3,0),('G',4,0),
                       ('W',kw,1),('G',kg,1),('L',np.log(x).std(),1)]:
        dist,scale = {'W':(weibull_min,(x**k).mean()**(1/k)),
                      'G':(gamma,x.mean()/k),'L':(lognorm,np.exp(np.log(x).mean()))}[fam]
        ll = dist.logpdf(x,k,scale=scale).sum()
        test = simulate(x,fam,k) if not free and k!=3 else ['','','']
        completed = ''
        if not free:
            r = minimize_scalar(lambda v:-group_fit(x,dist,k,v),bounds=(1.,150.),method='bounded')
            assert r.success
            completed = aicc(-r.fun,n,1)
        result = [name,fam,k,scale,free+1,ll,aicc(ll,n,free+1),*test,completed]
        yield result


with (here/'fits.csv').open('w',encoding='ascii',newline='') as stream:
    out = csv.writer(stream,lineterminator='\n')
    out.writerow(['group','family','shape','scale','parameters','logL','AICc','KS','tail_count','p_sim','AICc_completed'])
    for group,times in [('B',B),('U',U)]:
        out.writerows(fits(times,group))


def mixture(p):
    fixed = -np.log(B.mean())-U/B.mean()
    def objective(par):
        k,b = np.exp(par)
        lp = np.log(k/b)+(k-1)*np.log(U/b)-(U/b)**k
        return -(np.logaddexp(np.log(p)+fixed,np.log1p(-p)+lp) if p else lp).sum()
    results = [minimize(objective,np.log(start),method='Nelder-Mead',
                        bounds=np.log([[.25,12],[2,150]]),
                        options=dict(xatol=1e-9,fatol=1e-10))
               for start in [[1,15],[2,35],[4,50],[6,30]]]
    best = min(results,key=lambda r:r.fun)
    assert best.success
    print('share, remaining shape and scale, logL',p,*np.exp(best.x),-best.fun)


for p in [0,.1,.15,.2,.25]:
    mixture(p)

eyes = [int(r['one_eye_count_if_recorded']) for r in rows if r['one_eye_count_if_recorded']]
for counts in [eyes,eyes+[1]*28+[2]*14+[3]*7+[4]*3]:
    def positive(m):
        return sum(counts)*np.log(m/2) - len(counts)*np.log(np.expm1(m/2))
    peak = brentq(lambda m:m/2/(-np.expm1(-m/2))-np.mean(counts),.01,15.)
    print('eyes, m, profile interval',len(counts),peak,interval(positive,peak))

H = 100
for a in [len(U)/(U**2).sum(),.0004*np.log(10)]:
    rate = 2*a*H
    def check(t):
        def integrand(u):
            return rate*np.exp(-rate*(t-u))*(1-(1-u/H)*np.exp(-a*u*u))
        cdf = quad(integrand,0,t,epsabs=1e-13,epsrel=1e-13)[0]
        return abs(cdf+np.expm1(-a*t*t))
    error = max(map(check,np.arange(0,H+.5,.5)))
    assert error < 1e-12
    print('a, mean wait, max CDF error',a,1/rate,error)
