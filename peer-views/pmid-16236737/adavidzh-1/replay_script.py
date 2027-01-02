"""HERA 2005. Read the downloaded reports and count fixed-margin tables."""
import json
import re
import sys
from math import comb, exp, log, sqrt
from pathlib import Path
from xml.etree import ElementTree as et

import fitz
from scipy import stats

root = Path(sys.argv[1])
out = {}
first = "article.pdf"


def text(name, page):
    with fitz.open(root / name) as d:
        return ' '.join(d[page - 1].get_text().split())


def pct(x, n):
    return (200*x+n)//(2*n)  # integer percent, nearest, half up


def counts(den, label):
    return [i for i in range(den+1) if pct(i, den) == label]


def cp(x, n):
    ci = stats.binomtest(x, n).proportion_ci(.95, method="exact")
    return [100 * float(c) for c in ci]


def compare(a, n, b, m):
    # Probability ordering, conditional on margins. Integer weights avoid near ties.
    k = a+b
    ways = [comb(n, i)*comb(m, k-i) for i in range(max(k-m, 0), min(n, k)+1)]
    assert sum(ways) == comb(n+m, k)
    observed = comb(n, a)*comb(m, b)
    p = sum(x for x in ways if x <= observed)/sum(ways)
    assert abs(stats.fisher_exact([[a, n-a], [b, m-b]]).pvalue-p) < 1e-10
    return dict(counts=[a, n, b, m], percent=[100*a/n, 100*b/m],
                gap_points=100*(a/n-b/m), p=p)


def interaction(t1, t2):
    # Approximate, independent, two-sided Wald calculation on printed estimates.
    z = stats.norm.ppf(.975)
    beta = log(t1[0]/t2[0])
    se = sqrt(sum(log(b/a)**2 for _, a, b in [t1, t2]))/(2*z)
    return dict(ratio=exp(beta), interval=[exp(beta-z*se), exp(beta+z*se)],
                se=float(se), p=float(2*stats.norm.sf(abs(beta)/se)))


def require(file, page, *snips):
    line = text(file, page).replace('ﬁ', 'fi').replace('ﬂ', 'fl')
    for s in snips:
        assert s in line, (file, page, s)
    return line


def art(p, *snips):
    return require(first, p, *snips)



fda = 'FDA-2008-s5175.pdf'
ema = 'arch-EMA-Herceptin-26.pdf'
later = 'PMC5465633-nihms861564.pdf'
app = 'nejm_piccart_1659sa1-2.pdf'
csr = 'BO16348-HERA-report.pdf'
prot = 'Cameron-2017-HERA-appendix-protocol.pdf'


def test(x,n,y,m):
    # Fixed margins for x/n and y/m. Each allocation has integer weight.
    total = x+y
    counts = list(range(max(total-m,0),min(total,n)+1))
    mass = [comb(n,counts[0])*comb(m,total-counts[0])]
    for i in counts[:-1]:
        value,rest = divmod(mass[-1]*(n-i)*(total-i),(i+1)*(m-total+i+1))
        assert rest==0
        mass.append(value)
    assert mass[counts.index(x)]==comb(n,x)*comb(m,y)
    den = comb(n+m,total)
    assert sum(mass)==den
    h = mass[counts.index(x)]
    one = sum(w for w,i in zip(mass,counts) if i>=x)/den
    both = sum(w for w in mass if w<=h)/den
    assert abs(one-stats.hypergeom.sf(x-1,n+m,n,total))<1e-10
    assert abs(both-stats.fisher_exact([[x,n-x],[y,m-y]]).pvalue)<1e-10
    # Null rejection rates conditional on these particular margins.
    cutoff = 20
    individual = sum(w for w in mass if cutoff*w < den)/den
    from collections import Counter
    freq = Counter(mass)
    cumulative = 0
    for w in sorted(freq):
        if cutoff*(cumulative+w*freq[w])>=den:
            break
        cumulative += w*freq[w]
    exact = cumulative/den
    return dict(counts=[x,n,y,m], percent=[100*x/n,100*y/m], observed=h/den,
                maximum_table_mass=max(mass)/den, greater=one, fisher=both,
                conditional_size_at_05_mass=individual, conditional_size_at_05_Fisher=exact,
                treated_event_counts_in_two_sided=[i for i,w in zip(counts,mass) if w<=h] if n+m<300 else None)


# Verify FDA Clinical Review Table 32 separately from the paper.
line = require(fda,99,'0.1771','0.0557','0.0464','Fisher')
assert re.findall(r'(\d+)/(1(?:594|558|14|20))\b',line)==[
    ('32','1594'),('3','114'),('203','1594'),('10','114'),('45','1594'),('4','114'),
    ('112','1558'),('6','120'),('376','1558'),('18','120'),('133','1558'),('11','120')]
names = ['significant_drop','drop_at_least_10','below_50']
old = [(6,120,3,114),(18,120,10,114),(11,120,4,114)]
young = [(112,1558,32,1594),(376,1558,203,1594),(133,1558,45,1594)]
out['FDA_table32'] = {}
for name,a,b,printed in zip(names,old,young,[.1771,.0557,.0464]):
    ot,yt = test(*a),test(*b)
    assert round(ot['observed'],4)==printed and ot['greater']>printed and ot['fisher']>.05
    assert yt['fisher'] < .0001 and yt['observed']<.0001
    # A distinct exploratory question: difference of log risk ratios by age.
    x,n,y,m = a
    u,r,v,s = b
    logratio = log((x*m/(n*y))/(u*s/(r*v)))
    se = sqrt(1/x-1/n+1/y-1/m+1/u-1/r+1/v-1/s)
    out['FDA_table32'][name]=dict(older=ot,younger=yt,printed_older=printed,
       ratio_RRs=exp(logratio),age_interaction_p=float(2*stats.norm.sf(abs(logratio)/se)))

# Original Table 2. All displayed point P values to their own precision.
art(7,'132 (7.9) 75','117 (7.0) 81','6 (0.4)','0.34','9 (0.54)','0.002',
    '29 (1.73)','113 (7.08)','1595 patients','1540')
art(8,'Chi-square tests','475 events')
data = [('grade34',132,75,'<.001'),('serious',117,81,'.007'),('fatal',6,3,'.34'),
        ('cardiac_death',0,1,'1.00'),('severe',9,0,'.002'),
        ('symptomatic',29,1,'<.001'),('LVEF',113,34,'<.001')]
out['journal_table2'] = {}
for label,x,y,p in data:
    n,m = (1595,1540) if label=='LVEF' else (1677,1710)
    def matches(value):
        if p[0]=='<':
            return value<float(p[1:])
        return round(value,len(p.split('.')[1]))==float(p)
    q=test(x,n,y,m)
    for name,flag in [('pearson',False),('yates',True)]:
        q[name]=float(stats.chi2_contingency([[x,n-x],[y,m-y]],correction=flag).pvalue)
    q['matches'] = [nm for nm in ('fisher','observed','pearson','yates') if matches(q[nm])]
    assert 'fisher' in q['matches']
    out['journal_table2'][label]=q

# Allocation in Figure 1, endpoints Table 3. Treatment then observation.
art(4,'5090 women','5081','128 Disease','20 Patients','3 Patients','1677','1710')
art(8,'17 (1.0) 37','10 (0.6) 13','85 (5.0) 154','21 (1.2) 15','29 (1.7) 37')
assert [1694-20+3,1693+20-3]==[1677,1710]
primary = [(17,37),(10,13),(85,154),(6,7),(3,6),(6,3)]
distant = [(6,19),(24,38),(21,15),(34,82)]
assert [sum(v) for v in zip(*primary)]==[127,220]
assert [sum(v) for v in zip(*distant)]==[85,154]
assert 127+220+128==475 and 1694*2+1693==5081
out['first']=dict(dfs=compare(127,1694,220,1693),distant_first=compare(85,1694,154,1693),
                  CNS_first=compare(21,1694,15,1693),additional_distant=[89-85,171-154],
                  deaths=compare(29,1694,37,1693))
# Known 20 vs 3 switches between safety and assignment. Enumerate every
# compatible distribution of these cases across switchers. No follow-up imputed.
for label,x,y in [('severe',9,0),('symptomatic',29,1)]:
    bound = set(x-i+j for i in range(min(x,3)+1) for j in range(min(y,20)+1))
    out['assignment_'+label]=[compare(t,1694,x+y-t,1693) for t in sorted(bound)]
out['LVEF_missing'] = dict(lack_measurement=compare(82,1677,170,1710),
    needed_observation_if_zero_treated=next(x for x in range(171) if (34+x)*1677>=113*1710),
    risk_gap_extreme_points=[100*(113/1677-(34+170)/1710),100*((113+82)/1677-34/1710)])
# Additional comparisons from the original footnotes. These overlap.
out['infection'] = [compare(22,1677,7,1710),compare(29,1677,10,1710)]
out['endocrine_nonuse']=compare(87,861,60,849)
out['at_most_1cm_node_negative'] = [39,52,39+52,(39+52)/1100]

# Enumerate printed Table 1 percentages independently of table totals.
pairs = []
for start,n,m in [(art(5).split('Region —')[1],1694,1693),
                 (art(6).split('Histologic grade of tumor')[1].split('Median cumulative')[0],1694,1693),
                 (art(6).split('positive status) —')[-1],861,849)]:
    for line in re.finditer(r'(\d+) \((\d+\.\d)\) (\d+)(?: \((\d+\.\d)\))?',start):
        x,u,y,v = line.groups()
        assert v or y=='0'
        pairs.append(dict(values=[int(x),int(y)],printed=[float(u),float(v or 0)],n=[n,m]))
out['table_1'] = pairs
out['non_nearest_tenths'] = [[i,j,x,y,n,100*x/n] for i,item in enumerate(pairs,1)
    for j,(x,y,n) in enumerate(zip(item['values'],item['printed'],item['n']),1)
    if abs(100*x/n-y)>.050001]
assert sum(1 for item in pairs if item['n'][0]==861)==5
# Sizes cross-classified in prose have no separate Table 1 row.
art(9,'39 patients','52 patients','1 cm','85.8 77.4','268 224','89 171')
art(12,'all subgroups')
assert 'small' in art(12)
require(app,3,'following clinicians')
with fitz.open(root/app) as doc:
    entries = [[int(k) for k in re.findall(r'\((\d+)\)',doc[p].get_text())] for p in range(2,13)]
flat = sum(entries,[])
assert len(flat)==478 and sorted(flat,reverse=True)==flat and sum(flat)==5101
out['accrual'] = dict(by_page=list(map(sum,entries)),clinicians=len(flat),sum=sum(flat),
    original_enrollment=5090, analyzed=5081, final_enrollment=5102, final_analysis=5099)
# Read Figure 3, join each row by height, verify the plotted areas.
with fitz.open(root/first) as doc:
    w=doc[10].get_text('words')
    sizes = sorted((y,int(z)) for x,y,_,_,z,*other in w if 232<x<249 and 111<y<634 and z.isdigit())
    squares=sorted(((v['rect'].y0+v['rect'].y1)/2,v['rect'].get_area())
                   for v in doc[10].get_drawings() if v['fill'] and v['rect'].width<16 and 244<v['rect'].x0<405)
    rows=[]
    for (y,n),(cy,area) in zip(sizes,squares,strict=True):
        line=''.join(t[1] for t in sorted((a[0],a[4]) for a in w if 400<a[0]<552 and abs(a[1]-y)<2))
        g = re.fullmatch(r'(\d+)vs\.(\d+)(0\.\d\d)\((0\.\d\d)[–-](\d\.\d\d)\)',line)
        assert g and abs(cy-y)<9
        x,c,hr,lo,hi=g.groups()
        rows.append([n,int(x),int(c),float(hr),float(lo),float(hi),area/(int(x)+int(c))])
    assert len(rows)==33 and rows[-1][:3]==[3387,127,220]
    tracks=sorted((g['rect'].y1,len(g['items'])) for g in doc[8].get_drawings()
                  if g['rect'].y0<100 and len(g['items'])>75 and g['width']==1)
    axis=next(g['rect'] for g in doc[8].get_drawings() if g['rect'].width<.01 and
              366<g['rect'].x0<367 and 115<g['rect'].height<117)
    estimates=[100*(axis.y1-y)/axis.height for y,k in tracks]
    assert len(estimates)==2
out['curve_approx'] = estimates
forests = {}
offset=0
for label,k in zip(['region','age','menopause','nodes','size','hormones','grade',
                    'surgery','radiation','chemotherapy'],[4,4,3,4,4,4,2,2,2,3]):
    subset=rows[offset:offset+k]
    offset+=k
    omitted=[x-sum(r[i] for r in subset) for i,x in enumerate([3387,127,220])]
    forests[label]=dict(N_T_C_HR_low_high_area_per_event=subset,omitted=omitted)
assert forests['grade']['omitted']==[260,8,14]
assert 45+42+75+76+13+9==260
out['figure3']=dict(subgroups=forests, favor=sum(r[3]<1 for r in rows[:-1]),
    include_one=sum(r[5]>=1 for r in rows[:-1]),area_per_event=[min(r[-1]for r in rows),max(r[-1]for r in rows)],
    exploratory_grade3_vs_2=interaction(*[v[3:6] for v in forests['grade']['N_T_C_HR_low_high_area_per_event']]))
# Comparing the one-year treatment with observation. A one-percentage-point
# rounding interval on either CI endpoint adds at most .5 to the half width.
# Counterexample for a possible different CI convention, no inference of code.
art(10,'2.1 to 14.8')
art(9,'83–89 74–81')
out['CI_method_sensitivity']=dict(largest_ordinary_halfwidth=sqrt(3.5**2+4**2),
    smallest_printed_halfwidth=(14.75-2.15)/2,
    possible_marginal_percent=[[82.94,88.738],[73.94,80.84]],
    extreme_subtraction=[82.94-80.84,88.738-73.94])
# Versioned treatment estimates. ClinicalTrials.gov, HERA outcomes 3 and 4.
rec=json.loads((root/'NCT00045032.json').read_text(encoding='utf8'))
outs=rec['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
def rates(i):
    return [float(y['value']) for y in outs[i-1]['classes'][0]['categories'][0]['measurements']]
assert rates(3)==[78.18,85.8] and rates(4)==[73.60,87.50]
assert '2006' in outs[2]['description'] and '2005' in outs[3]['description']
require(fda,242,'219 (12.9%)','78.18%','85.80%')
require(ema,11,'1749 0.0.8','75 0.29 1.17')
require(fda,265,'149 0.05800','0.29(0.08, 1.04)','1.17(0.29,4.73)')
require('scotland.pdf',3,'85.8%','77.4%')
require('NZ-PHARMAC-75.pdf',9,'85.5%','77.4%')
require('pmda07.pdf',14,'78.18%','85.80%')
out['grade'] = dict(assessable=75+1107+2036, unassessable=77+72,missing=8+11)
assert sum(out['grade'].values())==3386
out['versions'] = dict(registry_control_then_treatment=[rates(3),rates(4)],
    printed_gap=85.8-77.4,cleaned_gap=85.8-78.18, one_early_relabel_bound=225/224,
    two_early_relabels_bound=(225/224)**2, minimum_multiplier_after_rounding=78.175/77.45)
assert 78.175/77.45>(225/224)**2
out['planning'] = dict(model_five_year_treated=.65**.77, interim_events=475,
    illustrative_HR_after_dilution=.77*.95+.05,
    approximate_power=float(stats.norm.cdf(abs(log(.77*.95+.05))*sqrt(634/4)-stats.norm.ppf(.9875))))
# Long-term reports. In Cameron 2017, Table 2, every row includes the
# full population then hormone receptor positive, then negative, in triplets.
require(csr,6,'570 471 472','64.8% 71.2% 71.0%')
require(csr,7,'367 367','0.99','0.8588')
require(later,7,'1113','884','1126')
t = require(later,20,'608','505','518').split('Patients with an event')[1].split('*In cases')[0]
vals=[int(z) for z in re.findall(r'(\d+) \([.\d]+%\)',t)]
assert len(vals)==99,len(vals)
long = [vals[i:i+9] for i in range(0,len(vals),9)]
for row in long:
    assert all(row[i]==row[i+3]+row[i+6] for i in range(3))
for col in zip(*long):
    assert col[0]==sum(col[1:4])+sum(col[8:]) and col[3]==sum(col[4:8])
out['updates'] = dict(table2_2017=long, landmark_excluded=[1702-1552,1700-1553],
    early_followup_lost=compare(58,1703,97,1698),
    CNS_2013=compare(37,1703,32,1698),CNS_final=compare(45,1702,36,1697),
    ten_year_DFS=rates(16), cardiac=[])
for i,ev in [(47,[2,18,17]),(48,[15,74,122])]:
    n = [int(x['value']) for x in outs[i-1]['denoms'][0]['counts']]
    assert n==[1744,1682,1673]
    row=[]
    for q,v,r in zip(ev,n,outs[i-1]['classes'][0]['categories'][0]['measurements']):
        expected = [float(r[k]) for k in ['value','lowerLimit','upperLimit']]
        found = [100*q/v]+cp(q,v)
        row.append([q,v,expected,found])
    out['updates']['cardiac'].append(row)
# Probe percentages and exposure denominators. Distinguish conventional nearest
# rounding from tie handling and integer display.
assert len(pairs)==62
assert [(z[2],z[3]) for z in out['non_nearest_tenths']]==[(683,40.4),(3,.1),(1,.2)]
assert 'Soft tissue 6 (0.3)' in art(8) and 'Contralateral breast cancer 6 (0.4)' in art(8)
assert all(abs(y-x)<.0051 for series in out['updates']['cardiac'] for row in series for y,x in zip(row[2],row[3]))
assert all(abs(x-y)<.25 for x,y in zip(estimates,(85.8,77.4)))
assert out['figure3']['favor']==32 and out['figure3']['include_one']==8
assert max(v[-1] for v in rows)/min(v[-1] for v in rows)<1.02
assert '8.4' in art(1)
for filename,vals in [('fu-07.xml',['1703','1698','97','58','23.5']),('fu-13.xml',['367','1552','1553']),
                      ('cns2013.xml',['37','32','481','413','217'])]:
    abstract=' '.join(''.join(p.itertext()) for p in et.parse(root/filename).findall('.//AbstractText'))
    for s in vals:
        assert s in abstract,(filename,s)
out['CNS_form_return'] = dict(returned=413/481, among_returned=[88/186,129/227],
     possible_pooled_fraction_among_481=[217/481,(217+481-413)/481])
out['event_plan'] = dict(all_3groups=951,interim=475,nominal_contribution=951*2/3)
out['receptor_negative_percent_among_all_first_events']=100*(73+133)/347
out['grade_comparison_if_ten_tests']=min(1,10*out['figure3']['exploratory_grade3_vs_2']['p'])
# 2017 article and appendix use a time-dependent indicator. Test a common
# follow-up clock explicitly. This illustration does not fit the trial.
require(prot,12,'-0.9908 0.8194','-1.0129 0.8179','-1.2793 0.8205',
        '-0.5268','0.0721 0.1049','0.4307 0.1047','0.6328 0.1019')
require(prot,13,'0.635 0.523 0.770','0.976 0.824 1.157',
        '0.591 0.501 0.696','0.908 0.758 1.089')
require(later,6,'Exploratory Cox modelling')
require(later,7,'24 months after randomisation')
trt = [0,1,0,1,0,1,1,0,1,0,1,0,1,0,0,1]
months = [5,7,9,11,13,15,17,19,26,27,28,29,31,34,36,39]
def loglik(beta, interaction):
    ll=0.
    for i,day in enumerate(months):
        period=int(day>=24)
        weights=[exp(-.5268*x+beta*period+interaction*x*period) for x in trt[i:]]
        ll+=log(weights[0]/sum(weights))
    return ll
ll = [[b,loglik(b,0),loglik(b,.4307)] for b in [-5,-1.2793,0,5]]
assert all(max(col)-min(col)<1e-12 for col in list(zip(*ll))[1:])
assert abs(ll[0][1]-ll[0][2])>.001
calc=[]
for (pos,late),given in zip([(1,0),(1,1),(0,0),(0,1)],[.635,.976,.591,.908]):
    b=-.5268+.0721*pos+.4307*late
    # allow rounding of the coefficients on the log scale as well
    radius=.00005*(1+pos+late)
    assert exp(b-radius)<given+.0005 and exp(b+radius)>given-.0005
    calc.append([pos,late,exp(b),given])
out['TD4'] = dict(loglik_main_at_two_interactions=ll, treatment=calc,
    imposed_late_to_early_ratio=exp(.4307), nominal_wald=float(2*stats.norm.sf(1.2793/.8205)))
x=require(prot,8,'HR (vs obs.)','2 Years 1553 413 1.02','1 Year 1552 401')
y=require(prot,9,'HR (vs obs.)','2 Years 1553 231 1.01','1 Year 1552 228')
nodal=require(prot,14,'Table S6')
nd=[sum(v) for v in zip(*[list(map(int,row)) for row in
    re.findall(r'Number of patients (\d+) (\d+) (\d+)',nodal)])]
ne=[sum(v) for v in zip(*[list(map(int,row)) for row in
    re.findall(r'with an event (\d+) \([^)]+\) (\d+) \([^)]+\) (\d+) ',nodal)])]
assert nd==[1696,1702,1700] and ne==[607,505,518]
out['updates'].update(S6_n=nd, S6_events=ne, S5_S6_curve_labels=[z.count('HR (vs obs.)') for z in (x,y)])
print(json.dumps(out,indent=2,sort_keys=True))
