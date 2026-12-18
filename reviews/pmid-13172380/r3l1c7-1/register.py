"""England and Wales, both Registrar General medical volumes. Home populations in thousands.
Order 25-29 through 80-84, then 85+. Table 1 p. 2, Table 17 pp. 139-141."""
from pathlib import Path
import json,sys
from math import log10
from statistics import mean

pop={
'M':[[1673,1515,1693,1688,1529,1293,1088,950,784,596,373,169,68],
     [1603,1531,1627,1683,1568,1326,1095,950,779,587,373,170,59]],
'F':[[1681,1539,1721,1710,1607,1481,1324,1189,1029,812,534,278,145],
     [1632,1575,1687,1711,1629,1491,1340,1207,1042,842,554,275,132]]}
# Table I rows in Figures 1 and 2
cases={
'Oesophagus M':[[1,0,12,19,47,84,96,170,272,341,301,118,49],[5,5,8,19,44,74,122,199,244,303,284,133,48]],
'Stomach M':[[24,27,104,229,445,590,840,1101,1418,1460,1110,496,158],[10,33,82,217,400,624,857,1219,1403,1479,1142,522,162]],
'Stomach F':[[19,31,57,117,211,284,457,696,1068,1234,1141,739,374],[12,26,75,109,200,300,407,733,1036,1262,1215,768,352]],
'Pancreas M':[[5,8,12,33,84,108,167,218,235,287,248,124,37],[3,7,22,45,77,106,178,254,243,289,247,109,40]],
'Pancreas F':[[1,3,11,19,37,62,142,205,254,272,232,123,73],[0,2,5,16,50,80,115,165,245,268,211,133,76]],
'Colon M':[[16,25,51,86,146,202,314,471,694,879,857,419,155],[17,23,52,93,141,215,303,435,669,877,810,453,153]],
'Colon F':[[14,23,68,121,178,317,440,600,755,1044,1080,750,437],[17,25,63,111,186,283,394,549,744,968,1004,694,408]],
'Rectum M':[[7,15,27,72,111,193,330,461,608,795,627,323,127],[3,15,40,75,116,176,283,440,633,707,657,339,123]],
'Rectum F':[[7,16,30,43,95,150,227,283,378,449,436,263,156],[6,13,34,58,80,150,210,281,366,451,366,272,121]]}
# In the scan the extreme right column is clipped. For women recover 162+163
# by subtracting 160,161,164,165 from the 160-165 subtotal, in each age band.
resp=[
 [[8,26,55,114,139,248,280,339,383,353,243,110,45],
  [0,2,1,10,4,7,9,11,15,13,13,11,5],[0,4,2,7,13,23,12,25,28,29,22,12,5],
  [0,0,2,3,2,4,2,18,8,9,4,4,0],[1,1,0,1,0,4,5,1,4,3,2,0,0]],
 [[13,27,62,93,156,210,286,354,413,357,260,134,54],
  [0,1,4,2,8,12,9,4,8,14,15,3,5],[2,2,5,7,18,10,22,25,42,27,23,11,8],
  [0,0,3,2,2,4,2,11,10,3,6,4,3],[0,0,0,0,0,1,0,4,0,2,3,1,0]]]
cases.update({
'Lung M':[[13+22,25+34,57+81,149+272,318+576,457+966,509+1232,528+1473,398+1281,251+865,115+409,26+148,3+32],
          [8+14,19+29,55+131,138+256,321+595,508+1037,562+1345,533+1551,466+1496,243+1018,92+489,39+166,10+33]],
'Lung F':[[v[0]-sum(v[1:]) for v in zip(*tab)] for tab in resp],
'Bladder M':[[1,3,8,22,62,105,170,244,302,304,273,124,55],[1,4,8,29,50,132,166,265,325,324,273,146,63]],
'Prostate M':[[0,0,0,2,21,38,108,284,533,725,777,439,165],[0,2,2,6,12,45,102,242,501,714,780,429,183]],
'Breast F':[[26,75,238,498,751,860,908,1027,990,946,796,476,331],[22,76,261,493,730,841,981,1003,1036,964,802,477,317]],
'Ovary F':[[20,33,60,140,269,374,385,332,300,302,160,76,32],[17,24,69,135,252,374,378,357,356,262,186,78,35]],
'Cervix F':[[8,52,89,155,242,339,397,392,346,271,203,106,52],[16,43,88,159,227,328,378,378,336,255,238,87,52]],
'Corpus uteri F':[[5,3,8,35,76,99,187,154,192,164,136,67,29],[1,3,9,35,55,111,154,172,192,195,130,102,24]]})
def sums(rows):
    return list(map(sum,zip(*rows)))
def slope(t,r,round_x=False,round_y=False):
    x=[round(log10(z),2) if round_x else log10(z) for z in t]
    y=[round(log10(z),2) if round_y else log10(z) for z in r]
    return sum((i-mean(x))*(j-mean(y)) for i,j in zip(x,y))/sum((i-mean(x))**2 for i in x)
def results():
    t=[27.5+5*i for i in range(10)]
    out={}
    for label,rows in cases.items():
        pp=pop[label[-1]]
        r=[1000*d/n for d,n in zip(sums(rows),sums(pp))]
        assert len(r)==13 and min(r[1:])>0
        ages=t[1:] if label in ('Pancreas F','Prostate M') else t
        y=r[10-len(ages):10]
        assert len(ages)==len(y)
        xlog=[log10(a) for a in ages]
        b=slope(ages,y)
        pred85=10**(mean(map(log10,y))+b*(log10(85)-mean(xlog)))
        use=[(a,round(z)) for a,z in zip(t,r) if round(z)>0]
        alt=slope(*zip(*use),True,True)
        out[label]=dict(visible=b,positive=slope(t,r[:10]) if r[0] else b,rounded=alt,
                        age27=slope([z-.5 for z in ages],y),late=r[-1]/r[-2],at85=r[-1]/pred85)
    d=cases['Rectum M']
    p=pop['M']
    y=[1000*a/b for a,b in zip(sums(d),sums(p))][:10]
    both=[1000*a/b for a,b in zip(sums(d+cases['Rectum F']),sums(p+pop['F']))][:10]
    men=out['Rectum M']
    assert round(men['visible'],4)==6.1255
    return dict(panels=out,male_per_million=y,both_sexes=slope(t,both),
                omit=[slope(t[:i]+t[i+1:], y[:i]+y[i+1:]) for i in range(10)],
                by_year=[slope(t,[1000*a/b for a,b in zip(dd,pp)][:10]) for dd,pp in zip(d,p)])
if __name__=='__main__':
    z=results()
    if '--json' in sys.argv:
        print(json.dumps(z,allow_nan=False))
    else:
        print('National tables. Visible ages, all positive, rounded inputs, age 27, late ratio, 85+ / fitted at 85')
        for k,v in z.pop('panels').items():
            print(k,*(round(m,6) for m in v.values()))
        print(z)
