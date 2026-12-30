"""Python 3.10+, standard library. Transcription and sources in README.md.
Rebuild the audit tables without downloading or executing study software."""
from itertools import combinations
from math import comb, sqrt, log, exp, hypot
from pathlib import Path
from statistics import mean, NormalDist

here = Path(__file__).resolve().parent
z = NormalDist().inv_cdf(.975)
out = []

def row(test, source, result, unit):
    out.append((test, source, format(result, ".9g"), unit))

def table(name, columns, rows):
    (here/name).write_bytes(('\n'.join(['\t'.join(columns)]+['\t'.join(map(str,r)) for r in rows])+'\n').encode())

# Table 1, pp. 870-871. Unstated counts stay missing. Use only the
# numerical floor for the strictly greater-than entry in the Discussion.
sections = [
    [('Hoorntje',77,'local'), ('Diaz',352,'local'), ('Michalopoulos',31,'local'),
     ('Hansen',663,'node'), ('Peters-Engl',1890,'node'), ('Hu',44,'blood'),
     ('Grabau',47,'local'), ('Janssens',None,'editorial'), ('Newman',537,'node'),
     ('Douglas-Jones',2,'local')],
    [('Chao',3,'case reports'), ('Stolier',89,'skin'), ('Harter',1,'case report'),
     ('Thurfjell',303,'recurrence'), ('Knight',398,'recurrence'), ('Fitzal',719,'recurrence'),
     ('Kwo',None,'editorial'), ('Hoopmann',1,'case report'), ('Uriburu',61,'case reports and review')],
    [('Uematsu',207,'needle wash'), ('Phelan',7,'case reports')],
    [('Mann',100,'receptor testing'), ('Clough','>150','guideline'), ('Liebens',5369,'systematic review'),
     ('Koss',None,'historical review'), ('Preece',None,'review')]]
def total(rows):
    return sum(int(str(n).lstrip('>')) for _,n,_ in rows if n is not None)
table('inventory.tsv', ['section','row','printed_size','context'],
      [(i,k,n if n is not None else 'NA',v) for i,s in enumerate(sections,1) for k,n,v in s])
assert [total(s) for s in sections] == [3643,1575,214,5619]
for i,s in enumerate(sections,1):
    row('table_section_'+str(i),'Table 1',total(s),'row sum' if i<4 else 'strict lower bound')
s=sections[0]
for kind in ('node','blood','local'):
    row(kind,'Table 1 sect 1',total([r for r in s if r[2]==kind]),'row units')
row('blood_or_nodes','Table 1 sect 1',100*(3090+44)/total(s),'% of sum')
matches=[g for g in combinations(s,7) if total(g)==1046]
assert len(matches)==1
print('Possible omissions relative to 2010 abstract (hypothesis only)',[r[0] for r in s if r not in matches[0]])
row('discussion_table','Table 1',100+151+5369,'smallest integer sum of stated counts')
row('without_preop_core','Fitzal',530/1575*100,'% of printed section 2 tally')
row('alternate_section_2','Uriburu',1575-61+58,'if 58 replaces 61, unverified')
for label,t,v in [('recurrence',[16,22,23],23.6),('post_recurrence',[30,23,22],24.3)]:
    row(label,'Uriburu abstract',mean(t),'months, stated '+str(v))
for label,num,den,src in [('all_displaced',76+38,352,'Diaz'), ('visible_track',22,64,'Hoorntje'),
 ('given_track',11,22,'Hoorntje'),('all_excisions',11,64,'Hoorntje'),('searched_track',11,13,'Hoorntje'),
 ('given_searched_track',7,11,'Hoorntje'),('any_local',33,303,'Thurfjell'),('suspected',3,44,'Thurfjell'),
 ('broad_positive',18+37+79,207,'Uematsu'),('malignant',79,207,'Uematsu'),
 ('pathology',133,4405,'Maseki')]:
    row(label,src,100*num/den,'%')
assert 47+26+18+37+79==207
assert 134/207<.655  # lower rounding limit for 66%, below both reported pass strata
row('device_gap','Diaz',37-23,'percentage points, automated minus vacuum')
row('early_minus_late','Diaz',42-15,'percentage points')
# Existence proof ONLY. D=P x S with no false positives. P is probability of
# displaced material, S conditional detection. Neither variable measures viability.
examples=[]
for label,d in zip(['<15','15-28','>28'],[.42,.31,.15]):
    for scenario,prev,sens in [('fixed_detection',d,1.),('fixed_prevalence',.42,d/.42)]:
        assert abs(prev*sens-d)<1e-12
        examples.append([label,scenario,prev,round(sens,9),d])
table('detection.tsv',['days','illustration','material_present','detection_given_present','observed'],examples)
row('zero_in_31','Michalopoulos',100*(1-.025**(1/31)),'%, upper exact two-sided 95% limit for observed endpoint')
# Knight. Independent binary proportions, no censoring adjustment.
a,n,b,m=11,297,4,101
p,q=a/n,b/m
def wilson(x,n):
    center=(x+z*z/(2*n))/(1+z*z/n)
    radius=z*sqrt(x*(1-x)/n+z*z/(4*n*n))/(1+z*z/n)
    return center-radius,center+radius
l,h=wilson(p,n)
L,H=wilson(q,m)
for tag,val in [('core',p),('localization',q),('overall',(a+b)/(n+m)),('diff',p-q),
                ('diff_lower',p-q-hypot(p-l,H-q)),('diff_upper',p-q+hypot(h-p,q-L))]:
    row(tag,'Knight',100*val,'percentage points' if 'diff' in tag else '%')
se=sqrt(1/a-1/n+1/b-1/m)
for tag,t in [('RR',0),('lower',-1),('upper',1)]:
    row(tag,'Knight',exp(log(p/q)+t*z*se),'risk ratio')
weights=[comb(n,i)*comb(m,a+b-i) for i in range(a+b+1)]
assert sum(weights)==comb(n+m,a+b)
row('Fisher_two_sided','Knight',sum(w for w in weights if w<=weights[a])/sum(weights),'p')
for k,num,den in [('Brenner_all',2,1644),('Brenner_malignant',2,298),('Santiago',8,4010)]:
    row(k,k.split('_')[0],1000*num/den,'per thousand, different bases')
# Paired observations, McCarty. Marginal counts alone would be insufficient.
x,y=54-31,35-31
row('adjacent_only','McCarty',x,'cases')
row('distant_only','McCarty',y,'cases')
row('McNemar_exact','McCarty',2*sum(comb(x+y,i) for i in range(min(x,y)+1))/2**(x+y),'p')
table('results.tsv',['check','source','value','unit'],out)
