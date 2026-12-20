"""Recount Tabin 1982, Land 1983 and selected human series. Python 3.10+, scipy.
The input summaries are printed observations. No missing measurement is imputed.
Pass the Kompier article XML as the sole argument.
"""
import csv
import math, statistics as stats, sys
from xml.etree import ElementTree as ET
from scipy.stats import beta, fisher_exact

def save(name, fields, rows):
    with open(name+".csv","w",newline="",encoding="utf-8") as out:
        writer=csv.writer(out)
        writer.writerow(fields.split())
        writer.writerows(rows)

def interval(x,n):
    a=0 if not x else beta.ppf(.025,x,n-x+1)
    b=1 if x==n else beta.ppf(.975,x+1,n-x)
    return [round(v*100,5) for v in (x/n,a,b)]

def exact(a,n,b,m):
    # Verify probability-ordering Fisher with integer weights.
    k=a+b
    w=lambda i: math.comb(n,i)*math.comb(m,k-i)
    p=sum(w(i) for i in range(max(0,k-m),min(k,n)+1) if w(i)<=w(a))/math.comb(n+m,k)
    assert abs(p-fisher_exact([[a,n-a],[b,m-b]]).pvalue)<1e-10
    return float("%.10g"%p)

# Tabin p. 147, Fig. 5. Each value is a reported mean, not raw clone data.
pairs=[("a",0,2,910,2),("b",0,2,780,2),("c",0,2,720,1),("d",0,3,1030,3),
       ("e",0,3,1070,3),("f",590,3,0,2),("g",730,5,0,5),("h",0,5,800,5)]
save("pairs","pair row1_mean row1_clones row2_mean row2_clones",pairs)
def count(data):
    rows=[(x,n) for _,x,n,y,m in data]+[(y,m) for _,x,n,y,m in data]
    active=[(x,n) for x,n in rows if x>0]
    assert len(active)==len(data) and all((x>0)!=(y>0) for _,x,n,y,m in data)
    npos=sum(n for x,n in active)
    nzero=sum(n for x,n in rows if x==0)
    means=[x for x,n in active]
    return [len(data),nzero,npos,round(stats.mean(means),5),
            round(sum(x*n for x,n in active)/npos,5),stats.median(means),min(means),max(means)]
assert count(pairs)[1:3]==[24,24]
out=[["none"]+count(pairs)]
for omit,*_ in pairs:
    out.append([omit]+count([t for t in pairs if t[0]!=omit]))
save("omissions","pair_removed pairs clones_zero_rows clones_positive_rows positive_mean positive_weighted_mean positive_median min max",out)
print("overall",out[0],"omit c",out[3])
print("leave one out mean range",min(t[4] for t in out[1:]),max(t[4] for t in out[1:]))
print("positive mean range relative to high and low",100*(1-590/1070),100*(1070/590-1))
# Each positive average could arise from one positive observation or from all.
# Bound only. Counts assumed exact, nonnegative and with no per-clone cap.
nzero,npos=count(pairs)[1:3]
save("identification","quantity low high denominator",[
 ["positive_clones_in_positive_rows",len(pairs),npos,npos],
 ["positive_clones_in_zero_rows",0,0,nzero],
 ["positive_clones_all",len(pairs),npos,nzero+npos],
 ["transformed_among_insert_positive_if_percentages_exact",75,100,100]])
# Tabin p. 145 also says 75% of the selected EJ group transformed,
# and all transformed colonies showed evidence of the insert.
# For 100 illustrative units, the remaining 25 can include 0..25 carriers.
assert min(75/(75+i) for i in range(26))==.75
# Equal group sizes are invented examples only. Both 75% statements
# can hold exactly in each case. Control transformants remain zero.
examples=[[4*k,3*k,0,3*k,exact(3*k,4*k,0,4*k)] for k in range(1,6)]
save("colony_examples","hypothetical_n_each EJ_transformed other_transformed other_insert_positive two_sided_if_independent",examples)
print("hypothetical colonies",examples[:3])
# Fig. 6 independent manual count by print groups. Count each position once.
parts=[6+10+10,(20+17)*3,10+70+70+43]
assert sum(parts)==330
result=[]
for name,k,pct in zip(["upstream","coding","intron"],parts,[10,55,35]):
    result.append([name,k,pct,round(100*k/330,5),round(100*k/350,5),round(100*(k+20)/350,5)])
save("allocation","part printed_count article_pct count_pct min_pct_if_350 max_pct_if_350",result)
print("printed",result)
# Tabin mouse counts. No control mouse denominator is printed.
# Hypothetical only, at two possible sizes plus all intermediate values.
save("mouse_sensitivity","hypothetical_total_controls assumed_zero_tumors two_sided_fisher_if_independent",[
 [m,0,exact(10,10,0,m)] for m in range(2,11)])
print("conditional animal examples",exact(10,10,0,2),exact(10,10,0,10),"line outcome", exact(2,2,0,2))
# Land p. 597, Table 1, read the tumor column as injections.
# Ranges are printed approximate morphology shares, not confidence intervals.
land=[("early_control",0,0,0,10),("early_EJ",80,90,0,11),
      ("established_control",0,0,0,5),("established_EJ",40,50,6,6)]
# The second percentage column is conditional on the previous one.
# Estimate ranges from printed rates. These are not raw counts or error bars.
land_rows=[]
for row,selected in zip(land,[150,200,1200,1200]):
    _,low,high,_,_=row
    land_rows.append([*row,selected,selected*low/100,selected*high/100])
early,established=land_rows[1],land_rows[3]
assert early[-2:]==[160,180] and established[-2:]==[480,600]
print("established / early per million range",
      established[-2]/early[-1],established[-1]/early[-2])
save("land","row morphology_low_pct morphology_high_pct tumors injections selected_per_million altered_low_per_million altered_high_per_million",land_rows)
print("injection contrast under independence",exact(0,11,6,6))
# Kompier et al. (2010), Table 1 from the published article.
def txt(node):return " ".join("".join(node.itertext()).split())
doc=ET.parse(sys.argv[1])
t=doc.find(".//table-wrap")
assert "257 patients" in txt(t.find("caption"))
ras={}
for tr in t.findall(".//tr"):
    cells=[txt(td) for td in tr.findall("td")]
    for i,label in enumerate(cells):
        if label.startswith(("HRAS ","KRAS ","NRAS ")):
            assert label not in ras
            ras[label]=int(cells[i+1])
assert sum(ras.values())==28 and sum(x for k,x in ras.items() if k.startswith("HRAS "))==14
assert ras["HRAS G12V"]==3 and ras["KRAS G12V"]==3
codes=sum(n for key,n in ras.items() if key.startswith("HRAS G12"))
# Series are selected for a defined contrast, not pooled. Keep assay classes separate.
studies=[("Feinberg_1983",6304875,"bladder_site_screen",0,10),
 ("Burchill_1994",8012773,"HRAS_G12V",8,50),
 ("Burchill_1994",8012773,"HRAS_codon12",9,50),
 ("Cattan_2000",10767358,"study_target_codon12",1,87),
 ("Kompier_2010",21072204,"HRAS_G12V",ras["HRAS G12V"],257),
 ("Kompier_2010",21072204,"HRAS_codon12_listed",codes,257),
 ("Kompier_2010",21072204,"any_listed_HRAS",14,257),
 ("Kompier_2010",21072204,"any_listed_RAS",28,257),
 ("Czerniak_1992",1427748,"codon12_reported_transversion",30,67),
 ("Fujita_1987",3117747,"HRAS_codon12_schistosomal_SCC",0,9),
 ("Ramchurren_1995",7628866,"HRAS_G12V_schistosomal_SCC",0,21)]
save("clinical","series pmid endpoint positive total percent low95 high95",[list(r)+interval(*r[-2:]) for r in studies])
print("intervals",[(z[0],interval(*z[-2:]))for z in studies[:5]])
compare=[]
for label,a,n,b,m in [("G12V_Burchill_Kompier",8,50,3,257),
    ("Ooi_initial_nonrecurring_vs_recurring_low_stage",10,27,11,27),
    ("Ooi_initial_nonrecurring_vs_both_later_groups",10,27,16,35)]:
    compare.append([label,a,n,b,m,round(100*(a/n-b/m),6),round((a/n)/(b/m),6),exact(a,n,b,m)])
save("human_contrasts","series x n y m difference_pp proportion_ratio fisher_two_sided",compare)
print("comparisons",compare)
print("chance of 0/10 if detection probability is 8/50 or 3/257",[(1-p)**10 for p in [8/50,3/257]])
print("Ooi specimen vs initial totals",10+11+12+5+8,27+27+23+8+12,10+11+5,27+27+8)
