"""Tomasetti & Vogelstein (2015), independent numerical replication. Python 3.10+, offline."""
import argparse
import csv
import hashlib
import io
import itertools
import math
from decimal import Decimal
from pathlib import Path
from math import log10 as log, sqrt, fsum, isclose

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('table', type=Path, help='pinned public transcription of Table S1, see README')
parser.add_argument('output', type=Path, help='directory for generated CSVs and run.txt')
args = parser.parse_args()
OUT = args.output
OUT.mkdir(exist_ok=True)
logbook = []


def say(*args):
    line = ' '.join(map(str, args)).rstrip()
    print(line)
    logbook.append(line)


def table_rows(path):
    # File order is part of this check. Never silently apply corrections to another edition.
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    say('SHA256', 'public TSV', sha)
    if sha != "fbcd0cc033f364656a494d03ca35f56c8e20ee98cb650a04e8049f58455e98b5":
        raise ValueError('Expected the exact bytes of the pinned TSV linked in README.')
    data = list(csv.DictReader(io.StringIO(raw.decode('utf8')), delimiter='\t'))
    # Only the columns used here were reconciled. Printed Table S1 controls.
    for i,row in enumerate(data,1):
        yield dict(id=i,entry={1:'Acute myeloid leukemia',24:'Osteosarcoma of pelvis'}.get(
                        i,row['Cancer_type'].replace('_',' ')),
                   p=row['Lifetime_cancer_incidence'],
                   s='864000' if i==9 else row['Total_Stem_Cells'],
                   d=row['Stem_cell_divisions_per_lifetime'],
                   N={30:'585000000',31:'58500000'}.get(i,row['LSCD']))





def save(name, header, rows):
    with (OUT/(name + '.csv')).open('w', encoding='utf-8', newline='') as f:
        wr = csv.writer(f, lineterminator='\n')
        wr.writerow(header.split())
        wr.writerows(rows)


def avg(a):
    return fsum(a) / len(a)


def midranks(v):
    return {i: 0.5 + sum(z < y for z in v.values()) + 0.5 * sum(z == y for z in v.values())
            for i, y in v.items()}


def wfit(x, y, w=None):
    """Fit y on x with an intercept. Dictionary keys preserve S1 row identity."""
    if w is None:
        w = {i: 1 for i in y}
    total = fsum(w[i] for i in y)
    mx, my = [fsum(w[i]*v[i] for i in y)/total for v in (x, y)]

    def product(u, v, a, b):
        return fsum(w[i]*(u[i]-a)*(v[i]-b) for i in y)

    xx, xy, yy = product(x,x,mx,mx), product(x,y,mx,my), product(y,y,my,my)
    b = xy/xx
    a = my-b*mx
    e = {i: y[i]-a-b*x[i] for i in y}
    sse = fsum(w[i]*e[i]**2 for i in y)
    hat = {i: w[i]*(1/total+(x[i]-mx)**2/xx) for i in y}
    r = xy/sqrt(xx*yy)
    R2 = 1-sse/yy
    assert abs(R2-r*r) < 1e-12
    se = sqrt(sse/(len(y)-2)/xx)
    return dict(a=a,b=b,r=r,R2=R2,se=se,hat=hat,e=e,sse=sse,mx=mx,xx=xx)


def tail(t, df):
    """Two-sided t probability I_x(df/2,1/2). Integrate the binomial series."""
    x = df/(df+t*t)
    if x == 1:
        return 1.0
    a = df/2
    norm = math.exp(a*math.log(x)+math.lgamma(a+0.5)-math.lgamma(a)-math.lgamma(0.5))
    series, q = [1/a], 1.0
    for j in range(1, 50000):
        q *= x*(j-0.5)/j
        series.append(q/(a+j))
        if series[-1] < 1e-18*(1-x):
            return norm*fsum(series)
    raise ArithmeticError('t probability did not converge')


def critical(df):
    lo, hi = 1.0, 10.0
    for _ in range(55):
        mid = (lo+hi)/2
        if tail(mid,df) > .05:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def ci(b,se,df):
    delta = critical(df)*se
    return b-delta, b+delta


def cuts(v):
    """All cuts by within-group SSE, independent of iterative starting values."""
    a = sorted(v.values())
    ans = []
    for k in range(1,len(a)):
        if a[k-1] == a[k]:
            continue
        u, h = a[:k], a[k:]
        m, n = avg(u), avg(h)
        loss = fsum((t-m)**2 for t in u) + fsum((t-n)**2 for t in h)
        ans.append((loss,k,len(h),m,n,(m+n)/2))
    return sorted(ans)


def high(v):
    boundary = cuts(v)[0][-1]
    return {i for i in v if v[i] > boundary}


def ward(v, power):
    """Lance-Williams update from |difference| (D) or squared distance (D2)."""
    clusters = {i: {i} for i in v}
    def key(a,b):
        return min(a,b), max(a,b)
    dist = {key(i,j):abs(v[i]-v[j])**power for i,j in itertools.combinations(v,2)}
    while len(clusters)>2:
        a,b = min(itertools.combinations(sorted(clusters),2),key=lambda ab: dist[ab])
        left, right = clusters.pop(a), clusters.pop(b)
        na, nb = len(left),len(right)
        for c, group in clusters.items():
            nc = len(group)
            dist[key(a,c)] = ((na+nc)*dist[key(a,c)]+(nb+nc)*dist[key(b,c)]
                               -nc*dist[key(a,b)])/(na+nb+nc)
        clusters[a] = left|right
    return max(clusters.values(), key=lambda g: avg([v[i] for i in g]))


def ids(v):
    return ' '.join(map(str,sorted(v)))


def omit(v, rows):
    return {i:z for i,z in v.items() if i not in rows}


def logs(v):
    return {i:log(z) for i,z in v.items()}


def ers(prob, counts):
    return {i:log(prob[i])*log(counts[i]) for i in prob}


def label(i,g):
    return 'D' if i in g else 'R'


rows = list(table_rows(args.table))
# Tomasetti & Vogelstein, arXiv:1501.05035v4, Point 1. N comes from the matched S1 pairs.
pairs = [dict(population=pop, first_id=i, second_id=i+1, p_v4=risk)
         for pop,i,risk in [('Head and neck squamous cell carcinoma',12,'0.0145'),
                            ('Hepatocellular carcinoma',14,'0.00774'),
                            ('Lung adenocarcinoma',16,'0.0276')]]
assert len(rows) == 31 and [int(t['id']) for t in rows] == list(range(1,32))
name = {int(t['id']):t['entry'] for t in rows}
p,N,s,d = [{int(t['id']):float(t[k]) for t in rows} for k in ('p','N','s','d')]
assert all(0 < p[i] <= 1 and min(s[i],N[i])>0 and d[i]>=0 for i in p)
Ncalc = {i:float(Decimal(t['s'])*(2+Decimal(t['d']))-2) for i,t in enumerate(rows,1)}
pop = omit(p,{5,6,8})
names = dict(name)
diff = []
for item in pairs:
    i,j = int(item['first_id']),int(item['second_id'])
    assert N[i] == N[j] and s[i] == s[j] and d[i] == d[j]
    names[i] = item['population']+' (pooled)'
    pop[i] = float(item['p_v4'])
    del pop[j]
    diff.append([item['population'],i,j,p[i],p[j],item['p_v4'],int(N[i]),int(N[j]),
                 int(N[i]-N[j]),int(N[i]),'not printed in v4 Point 1'])
assert len(pop)==25
save('pooling_diff','population id_A id_B p_A p_B p_v4 N_A N_B N_A_minus_N_B N_used N_v4',diff)
save('pooled_25','id entry p N',[[i,names[i],pop[i],int(N[i])] for i in pop])
say('Pooled rows, columns in pooling_diff.csv')
for line in diff:
    say(*line)
say('Distinct N:',len(set(N.values())))
x,y = logs(N),logs(p)
base = wfit(x,y)
a,b,r,R2,se = [base[k] for k in ['a','b','r','R2','se']]
rev = wfit(y,x)
say('Nominal two-sided Pearson p',tail(b/se,29))
spearman = wfit(midranks(x),midranks(y))['r']
say('31 rows: intercept, slope, Pearson, R2, Spearman',a,b,r,R2,spearman)
say('OLS SE, t(0), t(1), two-sided p(1), 95% CI',se,b/se,(b-1)/se,tail((b-1)/se,29),ci(b,se,29))
say('Model multipliers for 100x and 10000x N:',100**b,10000**b)
say('Reciprocal reverse slope and inverted 95% interval',1/rev['b'],
    [1/z for z in reversed(ci(rev['b'],rev['se'],29))])
assert abs(1/rev['b']-b/R2)<1e-12
z = ers(p,N)
ref = high(z)
cut = cuts(z)[0][-1]
adjusted = {i:z[i]-cut for i in z}
# Target fingerprint from the 31 *printed* labels, not from the fit.
# In S1 row order, one signed decimal per line, no plus signs, two places, final LF.
rounded = {i:format(adjusted[i], '.2f') for i in p}
signature = hashlib.sha256(''.join(t+'\n' for t in rounded.values()).encode('ascii')).hexdigest()
say('SHA256', 'Figure 2 scores at printed precision', signature)
if signature != '82b08abf2aada6a2e5e798a3fbe64f8fb2df4268bb0125069f73674daf4bd45e':
    raise AssertionError('Computed scores do not reproduce Figure 2')
without = omit(z,{5})
ref2 = high(without)
cut2 = cuts(without)[0][-1]
for tag,v in [('all',z),('without_FAP_colorectal',without)]:
    save('cuts_'+tag,'SSE n_low n_high mean_low mean_high midpoint',cuts(v))
    say('Best two cuts,',tag,'(SSE, low, high, low mean, high mean, boundary)',*cuts(v)[:2])
say('Figure 2 matches to 0.01 for all 31 scores using glioblastoma -3.93 from v4 Point 11 (overlapping label)')
fixed_high = avg([z[i] for i in ref-{5}])
fixed_mid = (fixed_high+cuts(z)[0][3])/2
say('Remove colorectal FAP but freeze remaining memberships: high mean and midpoint',fixed_high,fixed_mid)
assert {i for i in without if z[i]>fixed_mid}==ref-{5}
scenarios = []
for trial in (1,.99,.90,.50,.30,.10):
    trial_ers = ers(p | {5:trial}, N)
    best = cuts(trial_ers)[0]
    scenarios.append([trial,trial_ers[5],*best,ids(high(trial_ers)^ref)])
save('FAP_countercheck','hypothetical_p_FAP raw_FAP SSE n_low n_high mean_low mean_high midpoint changed_ids',scenarios)
say('Only change the FAP probability to 0.5, changes:',scenarios[3][-1] or 'none')
loo = []
for i in p:
    v = omit(z,{i})
    changed = (ref-{i}) ^ high(v)
    f = wfit(x,omit(y,{i}))
    best,second = cuts(v)[:2]
    loo.append([i,name[i],f['r'],f['b'],*best,second[0]-best[0],len(changed),ids(changed)])
    if changed:
        say('Omitted',name[i], 'changed IDs',ids(changed),'Pearson',f['r'])
save('deletions_31','omitted_id entry Pearson slope SSE low high low_mean high_mean midpoint gap_to_second n_changed changed_ids',loo)
assert [t[0] for t in loo if t[-2]]==[5] and ref2^(ref-{5})=={10,12,19}
D,D2 = ward(z,1),ward(z,2)
say('Changed IDs Ward.D',ids(D^ref),'Ward.D2',ids(D2^ref) or 'none')
assert D==ref|{10,12,19} and D2==ref
variants = {'baseline':z,'p100':ers({i:100*p[i] for i in p},N),
            'p100000':ers({i:100000*p[i] for i in p},N),
            'N_over_8':ers(p,{i:N[i]/8 for i in p}),'N_over_80':ers(p,{i:N[i]/80 for i in p}),
            'ratio':{i:y[i]-x[i] for i in p},'residual':base['e'],'formula_N':ers(p,Ncalc)}
ranks,groups = {},{}
scales, flips = [],[]
for tag,v in variants.items():
    ranks[tag],groups[tag] = midranks({i:-v[i] for i in v}),high(v)
    pairs_changed = [(i,j) for i,j in itertools.combinations(p,2) if (v[i]-v[j])*(z[i]-z[j])<0]
    flips.extend([[tag,i,j] for i,j in pairs_changed])
    g = groups[tag]
    scales.append([tag,len(pairs_changed),31-len(g),len(g),cuts(v)[0][-1],len(ref^g),ids(g-ref),ids(ref-g)])
    say('Rescore:',*scales[-1])
save('rescore','input reversed_pairs low high midpoint changes up_ids down_ids',scales)
save('reversed_pairs','input i j',flips)
save('row_scores','id entry N_from_s_d raw_ERS rounded adjusted group no_FAP_adjusted no_FAP_group Ward_D Ward_D2 '+
     ' '.join('rank_'+k+' group_'+k for k in variants),
     [[i,name[i],int(Ncalc[i]),z[i],rounded[i],adjusted[i],label(i,ref),
       '' if i==5 else z[i]-cut2,'omitted' if i==5 else label(i,ref2),label(i,D),label(i,D2),
       *itertools.chain.from_iterable((ranks[k][i],label(i,groups[k])) for k in variants)] for i in p])


def two_predictors(prob, divisor, treatment):
    """Closed form centered two-column regression and restricted F tests."""
    idx = [i for i in prob if divisor[i]>0]
    df = len(idx)-3
    u,v,t = [[log(values[i]) for i in idx] for values in (s,divisor,prob)]
    def center(seq):
        m = avg(seq)
        return [a-m for a in seq]
    def dot(j,k):
        return fsum(aa*bb for aa,bb in zip(j,k))
    U,V,T = map(center,(u,v,t))
    A,B,C,D1,E = dot(U,U),dot(U,V),dot(V,V),dot(U,T),dot(V,T)
    det = A*C-B*B
    bs,bd = (C*D1-B*E)/det,(A*E-B*D1)/det
    def error(g,h):
        return fsum((tt-g*uu-h*vv)**2 for tt,uu,vv in zip(T,U,V))
    loss = error(bs,bd)
    var = loss/df
    ses,sed = sqrt(var*C/det),sqrt(var*A/det)
    tests = []
    for k in [1,3]:
        f = (error(1,k)-loss)/(2*var)
        tests.extend([f,(1+2*f/df)**(-df/2)])  # upper tail of F(2,df)
    return [treatment,len(t),df,avg(t)-bs*avg(u)-bd*avg(v),bs,ses,*ci(bs,ses,df),
            bd,sed,*ci(bd,sed,df),1-loss/dot(T,T),*tests,ids(set(prob)-set(idx))]


specs, models, same, weights, allwt = [],[],[],[],[]
for design,prob in [('original',p),('pooled',pop)]:
    for which,removed in [('total_and_sites',set()),('total_only',{21,22,23,24}),('sites_only',{20})]:
        u = omit(prob,removed)
        f = wfit(x,logs(u))
        df = len(u)-2
        rho = wfit(midranks({i:x[i] for i in u}),midranks(u))['r']
        # HC3 as a sensitivity for nonconstant variance. It does not model dependence.
        hc3 = sqrt(fsum(((x[i]-f['mx'])*f['e'][i]/(1-f['hat'][i]))**2 for i in u))/f['xx']
        specs.append([design,which,len(u),f['r'],f['R2'],rho,f['a'],f['b'],f['se'],
                      *ci(f['b'],f['se'],df),hc3,tail((f['b']-1)/f['se'],df),f['b']/f['R2']])
        say('Design, bone rows, n, r, R2, rho, intercept, slope, SE, CI, HC3, p(1), reverse',*specs[-1])
    for title, div in [('d_positive',d), ('d_plus_1',{i:d[i]+1 for i in p}),
                       ('supplement_formula',{i:Ncalc[i]/s[i] for i in p}),('printed_N_over_s',{i:N[i]/s[i] for i in p})]:
        row = two_predictors(prob,div,title)
        models.append([design,*row])
        say('Two predictors:',design,title,'n, bs, bd, F(1,3), p, omitted IDs',row[1],row[4],row[8],*row[15:])
    for k in (0,1,2):
        w = {i:prob[i]**k for i in prob}
        f = wfit(x,logs(prob),w)
        for c in (1,.9,.5,.1,.01):
            changed_p = {i:c*prob[i] for i in prob}
            fit = wfit(x,logs(changed_p),{i:changed_p[i]**k for i in prob})
            same.append([design,k,c,fit['a'],fit['b'],fit['R2'],fit['R2']-f['R2']])
            assert max(abs(fit['R2']-f['R2']),abs(fit['b']-f['b']),
                       abs(fit['a']-f['a']-log(c)))<1e-12
        if design!='pooled':
            continue
        total = fsum(w.values())
        R2loo = {}
        for i in prob:
            lost = wfit(x,logs(omit(prob,{i})),w)
            R2loo[i] = lost['R2']
            allwt.append([k,i,names[i],w[i],w[i]/total,f['hat'][i],w[i]*f['e'][i]**2/f['sse'],
                          lost['R2'],lost['b']])
        weights.append([k,f['R2'],f['b'],w[2]/total,f['hat'][2],w[2]*f['e'][2]**2/f['sse'],
                        R2loo[2],min(omit(R2loo,{2}).values()),max(R2loo.values()),max(R2loo,key=R2loo.get)])
        say('Pooled k, R2, b, BCC share of weights, leverage, SSE share, R2 without BCC, other range, max ID:',*weights[-1])
save('designs','design bone_rows n Pearson R2 Spearman intercept slope SE lower95 upper95 HC3_SE p_slope_1 reverse',specs)
save('two_predictors','design transform n df intercept beta_s SE_s lo_s hi_s beta_second SE_second lo_second hi_second R2 F_1_1 p_1_1 F_1_3 p_1_3 omitted_ids',models)
save('invariance','design k risk_multiplier intercept slope R2 difference',same)
save('weights','k R2 slope BCC_weight_share BCC_leverage BCC_SSE_share R2_without_BCC min_other_R2 max_other_R2 max_omitted_id',weights)
save('weights_all_omissions','k id entry weight weight_share leverage SSE_share R2_without slope_without',allwt)
# A constant independent event probability per division has an exact link, even for large p.
haz = []
for design,pr in [('original',p),('pooled',pop),('pooled_total_only',omit(pop,{21,22,23,24}))]:
    eligible = {i:z for i,z in pr.items() if z<1}
    df = len(eligible)-2
    for tag,response in [('log_risk',logs(eligible)),
                         ('log_cumulative_hazard',logs({i:-math.log1p(-z) for i,z in eligible.items()}))]:
        fit = wfit(x,response)
        slope,err = fit['b'],fit['se']
        haz.append([design,tag,len(response),slope,err,*ci(slope,err,df),tail((slope-1)/err,df),ids(set(pr)-set(response))])
        say('One-hit sensitivity:',*haz[-1])
save('one_hit','design response n slope SE lo95 hi95 p_slope_1 excluded_ids',haz)
pop_high = high(ers(pop,N))
unchanged = {i for i in pop if p[i]==pop[i]}
say('Identical input rows changing on pooled refit:',ids((ref^pop_high)&unchanged))
save('pooled_groups','id entry p N raw_ERS pooled_group same_inputs original_if_same',
     [[i,names[i],pop[i],int(N[i]),ers(pop,N)[i],label(i,pop_high),i in unchanged,
       label(i,ref) if i in unchanged else ''] for i in pop])
say('Bone sites combined risk, total, four-site share of pooled X variation:',
    fsum(p[i] for i in range(21,25)), p[20],
    fsum((x[i]-wfit(x,logs(pop))['mx'])**2 for i in range(21,25))/wfit(x,logs(pop))['xx'])
for i,j in [(12,13),(14,15),(16,17),(7,8)]:
    assert N[i]==N[j]
    say('Equal N: base ID, second ID, probability ratio',i,j,p[j]/p[i])
say('Recompute lifetime N via published formula:',wfit(logs(Ncalc),y)['b'])
say('Hypothetical p reduction, factor 0.1: both R2 values unchanged',R2,weights[-1][1])
say('Two-slope tests assume independent, equal-variance Gaussian errors in log risk and fixed predictors.')
say('Intervals are nominal, including the reverse-regression interval. No estimate of a causal share is made.')
# Downstream example. Lotz et al., Manchester submitted manuscript pp. 12-14, Fig 4.
# Here turnover is per YEAR. The assumed BRAF fraction multiplies the published overall risk.
risk_braf = p[19]*0.50
per_year = 2
division_factor = 2+80*per_year
n_at_one_percent = s[19]*0.01*division_factor-2
def threshold(offset):
    return (10**(-offset/log(risk_braf))+2)/(division_factor*s[19])
say('Lotz sensitivity: assumed lifetime probability, divisions at 1% susceptible',risk_braf,n_at_one_percent)
for offset in [18.49,-cut,-cut2]:
    say('Offset, threshold as fraction, adjusted score at 1%:',offset,threshold(offset),
        offset+log(risk_braf)*log(n_at_one_percent))
say('Ratio using their printed offset as reference',threshold(-cut2)/threshold(18.49))
for filename in ['pooling_diff.csv','pooled_25.csv']:
    say('SHA256',filename,hashlib.sha256((OUT/filename).read_bytes()).hexdigest())
(OUT/'run.txt').write_bytes(('\n'.join(logbook)+'\n').encode('utf8'))
