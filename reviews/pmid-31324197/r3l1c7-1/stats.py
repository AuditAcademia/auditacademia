"""Usage: python stats.py DIRECTORY (see README.md). No patient data inferred."""
from plots import root, raw, save
import fitz, olefile, struct, math, itertools
import numpy as np
from scipy.stats import chi2_contingency, fisher_exact, ttest_ind_from_stats, norm

# Word 97 piece table, verified on this exact supplement. Preserve both pieces.
with olefile.OleFileIO(str(root/'s1.doc')) as d:
    b=d.openstream('WordDocument').read()
    t=d.openstream('1Table').read()
fc,n=struct.unpack_from('<II',b,418)
c=t[fc:fc+n]
assert c[0]==2 and len(c)==33
cp=struct.unpack_from('<III',c,5)
text=''
for i in range(2):
    start=struct.unpack_from('<I',c,19+8*i)[0]
    assert start<2**30
    text+=b[start:start+2*(cp[i+1]-cp[i])].decode('utf-16-le')
assert len(text)==796
for value in ['48/4','34 /18','24/11','0.542','59.99,45-65','61,42-80','61.00 ± 3. 63','17/8/24/3','26/16/9/1']:
    assert value in text

tab=[]
for men in (48,34):
    a=[[men,52-men],[24,11]]
    tab.append([men,52-men,24,11,round(fisher_exact(a).pvalue,8),
                round(chi2_contingency(a,correction=False).pvalue,8),
                round(chi2_contingency(a,correction=True).pvalue,8)])
save('balance.tsv','men_cases women_cases men_controls women_controls Fisher2 Pearson Yates',tab)
# Fixed range forces two points 38 apart. Even with every other age
# exactly halfway between, this much squared deviation remains.
out=[['age_SD_min_sample',38/math.sqrt(2*51)],['age_SD_min_population',38/math.sqrt(2*52)],
     ['age_welch_p',ttest_ind_from_stats(61,3.63,52,59.99,2.80,35,equal_var=False).pvalue]]
for name,l,u,p in [('IL6',.35,.83,.001),('IL8',.3673,.8966,.007)]:
    se=math.log(u/l)/(2*norm.ppf(.975))
    # Conditional bound: ordinary unweighted binary Cox partial likelihood
    # information per death cannot exceed 1/4. CI construction is unknown.
    out.extend([[name+'_reported_logrank_p',p],[name+'_implied_se_if_Wald',se],
                [name+'_minimum_deaths_if_standard_Cox_Wald',math.ceil(4/se**2)]])
# Figure 1B. Read horizontal marker and cap centers on the 1415 by 1518 black plate.
d=fitz.open(root/'article.pdf')
a=raw(d,88)
assert a.shape==(1518,1415)
series=[('Normal-B',100,984.5,952.5,1015.5,35),('Tumor-B',179,967,922.5,1012,52),
        ('Adjacent',258,1034,None,None,52),('Tumor',337,1027.5,None,None,52)]
# Ticks for 50 and 0. Use total range from extreme ink pixels for
# generous bounding, including both marker radii.
sub=[]
for name,x,y,t,b,n in series:
    assert (a[int(y),x-27:x+27]>100).sum()>=48
    block=a[850:1060,x-27:x+27].copy()
    if name in ['Adjacent','Tumor']:block[110:119]=0 # comparison line above dots
    ymin,ymax=np.where(block>=120)[0][[0,-1]]+850
    sub.append([name,n,y,round((1046.5-y)/4.48,4),round((1046.5-ymin)/4.48,4)])
    if t is not None:
        sd=(b-t)/2
        out.extend([[name+'_bar_in_points',sd/4.48],
                    [name+'_SEM_upper_given_visible_range',(ymax-ymin+2)/4.48/(2*math.sqrt(n-1))]])
save('figure1b.tsv','group stated_n mean_bar_y approximate_mean_percent highest_ink_percent',sub)
# The t statistic is invariant to the vertical scale. Use pixel distances.
def test(m1,m2,s1,s2,equal,sem):
    if sem:s1,s2=s1*math.sqrt(35),s2*math.sqrt(52)
    return ttest_ind_from_stats(m1,s1,35,m2,s2,52,equal_var=equal).pvalue
rows=[]
for equal,sem in itertools.product([True,False],repeat=2):
    args=(984.5,967,31.5,44.75)
    vals=[test(*(np.array(args)+ds),equal,sem) for ds in itertools.product([-2,2],repeat=4)]
    rows.append(['Student' if equal else 'Welch','SEM' if sem else 'SD',
                round(test(*args,equal,sem),7),round(min(vals),7),round(max(vals),7)])
save('sensitivity.tsv','test bars_as central_p min_p_shift_2px max_p_shift_2px',rows)

# Additional file 2 embeds six separate raster graphs, all 24 pixels per point.
sup=fitz.open(root/'s2.pdf')
groups=[(10,'grade',[6,22,20,4],[815.5,860.5,921.5,1115.5]),
 (14,'TNM',[17,8,24,3],[880,897,919,1176]),
 (9,'TNM_binary',[25,27],[885.5,947.5]),
 (13,'T',[1,21,28,2],[1175.5,940.5,863.5,1235.5]),
 (12,'N',[26,16,9,1],[924.5,839.5,973.5,1127.5]),
 (11,'N_binary',[26,26],[924.5,897.5])]
summ=[]
for ref,group,ns,bars in groups:
    im=raw(sup,ref)
    assert sum(ns)==52 and im.shape[1]==2238
    centers=[654,1069,1484,1899] if len(ns)==4 else [892,1663]
    for x,y,n in zip(centers,bars,ns):
        if n>1:assert (im[round(y),x-136:x+136]<128).sum()>248
    # Use top of any visible data symbol and its 48-pixel height.
    ytop=int(np.where(im[180:1350,425:]<100)[0].min()+180)
    means=[(1367.5-y)/24 for y in bars]
    summ.append([ref,group,','.join(map(str,ns)),','.join(f'{v:.3f}' for v in means),
        round(np.average(means,weights=ns),4),ytop,round((1367.5-ytop-24)/24,3)])
save('supplement.tsv','pdf_object grouping assumed_n subgroup_centers_pct implied_mean_pct top_ink_y approximate_max_pct',summ)
save('bounds.tsv','quantity value',[[label,round(val,8)] for label,val in out])
