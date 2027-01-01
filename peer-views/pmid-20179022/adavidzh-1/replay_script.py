"""Rebuild the denominators and the comparisons reported in the review. Python 3.10+, xlrd, scipy."""
from pathlib import Path
import csv, os, itertools, statistics, gzip, math
from collections import Counter
from scipy.stats import fisher_exact, chi2_contingency, binomtest
import xlrd
R=Path('raw')
def rows(i,j=0):
    with open(os.devnull,'w')as f:
        t=xlrd.open_workbook(R/f's{i}.xls',logfile=f).sheet_by_index(j)
    return [t.row_values(r)for r in range(t.nrows)]
def read(fn):
    with open(fn+'.csv',encoding="utf8")as f:return list(csv.DictReader(f))
def save(fn,h,lines):
    with open(fn+'.csv','w',newline='',encoding='utf8')as f:
        w=csv.writer(f);w.writerow(h.split());w.writerows(lines)
def log(k,*a):print(k,*a)

# Link sample titles AND exact read counts. S1 row 15 repeats at row 18.
t=rows(1,1)
v=rows(5)[1:]
assert len(v)==len(set((c,p) for s,c,p,*_ in v))==721
b=read('libraries')
inventory=read('inventory')
assert len(set(i['accession']for i in inventory))==len(inventory)==41
log('series',Counter(i['series']for i in inventory))
assert len(b)==14
m=[]
for j in range(2,16):
    sample=t[4][j];key=sample.split(' (')[0]
    raw,r1,r2,u1,u2,pairs,check,same,distinct=[int(t[i-1][j])for i in (7,9,10,12,13,15,18,20,22)]
    assert pairs==check
    hit,=[r for r in b if int(r["first"])==same]
    assert hit['title'].upper().startswith(key.upper().replace(" ",""))
    assert (same,distinct,2*same,0)==tuple(int(hit[k])for k in ("first_both_mapped","first_both_mapped_no_dup","records","unmapped"))
    m.append([sample,hit['library'],raw,r1+r2,u1+u2,pairs,same,distinct])
save("filters","S1_label library total_pairs aligned_ends unique_ends both_unique_pairs expected_orientation_pairs deduplicated_pairs",m)
for name,indices in [('K562_first',[0]),('melanoma_first_MeWo',[2]+list(range(5,14))),('all_melanoma_lanes',range(2,14)),('all_lanes',range(14))]:
    total,aligned,unique,both,expected,dedup=[sum(m[i][j]for i in indices)for j in range(2,8)]
    log(name,total,total/len(indices),aligned/(2*total),both,expected,expected/both,dedup,dedup/total)
log("passage",[(r[0],r[2][:2])for r in rows(1)[7:15]])
stats=["valid - somatic","valid - germline","valid - ?","failed to validate","bad assay",""]
groups=[]
for s in sorted(set(a[0]for a in v)):
    z=Counter(r[-1] for r in v if r[0]==s)
    groups.append([s,z.total()]+[z[k]for k in stats])
    assert z.total()==sum(groups[-1][2:])
save("validation","sample total somatic germline valid_unclear failed bad blank",groups)
log('status',Counter(r[-1]for r in v),Counter(r[4]for r in v))
log('selected_only',fisher_exact([[16,44],[11,6]]).pvalue)
# Algebra only. Enumerate possible missing matched results under explicit assumptions.
# Assume 95 distinct matched nonsynonymous assays are S5 rows, all eight bad
# assays are listed there, both '?' are present in tumor but unclassified.
# Add 7 missing nonsynonymous outcomes and 8 synonymous, of which 2 somatic.
cases=[]
for n in range(8):
    for y in range(7):
        germ=50+n+y
        true=germ+29+2
        cases.append([n,y,germ,true,95-true,true/95,germ/(true-2),round(100*true/95),round(100*germ/(true-2))])
save("completions","added_nonsyn_germline added_syn_germline total_germline tumor_positive total_failed positive_over_evaluable germline_over_classified rounded_positive rounded_germline",cases)
log("95_and_67",sorted({tuple(x[2:5])for x in cases if x[-2:]==[95,67]}),"above95_and_67",sorted({tuple(x[2:5])for x in cases if x[5]>.95 and x[-1]==67}))
# Transition shares constrain a ratio of multipliers. Compare two normalizations.
multipliers=[]
for q in [.86,25/29,23/27]:
    for h in [1,.59/(1-q),4]:
        multipliers.append([q,.41,h,h*q/.41,h*(1-q)/.59])
save("rates","observed_share comparator_share total_fold target_fold other_fold",multipliers)
log('rates',multipliers[:2],130*.30/4687155,130*.30/.75/4687155)
log('shares',binomtest(25,29,.41).pvalue)
# Check genomic reference independently and reconcile SETX labels.
from hg18 import readgenome,p
ref=read("reference")
with p.open("rb")as f:
    get=readgenome(f)
    for r in ref:
        pos=int(r["S5_position"])-1
        c="chr"+r["chrom"]
        assert ''.join(get(c,pos+j)for j in (-1,0,1))==r["hg18_trinucleotide"]
        assert get(c,pos)==r["exchange"][0]
    log("SETX_chr8_as_1_then_0",get("chr8",134129887),get("chr8",134129888))
    log("TNFRSF14_minus_triplet","".join(get("chr1",2486256+j)for j in (0,-1,-2)).translate(str.maketrans("ACGT","TGCA")))
log('motif',Counter(r['dipyrimidine']for r in ref),Counter(r['CpG']for r in ref))
pile=read("pileup")
assert len(pile)==27 and all(int(t["S5_one_based_alt"])>=5 for t in pile)
log('pileup',min(int(t["S5_one_based_alt"])for t in pile),[r["gene"]for r in pile if r["S5_chr"]!="chr"+r["T3_chr"]],[r["gene"]for r in pile if r["S5_protein"]!="p."+r["T3_protein"]])
for s in ("M970109","M000921"):
    log(s,Counter(t["change"] for t in pile if t["sample"]==s))
# Figure 4B. The first row is CDKN2A loss, first column RB1 loss.
results=[]
for tag,table in [('Figure4B',[[5,18],[2,45]]),('one_joint_to_RB1_only',[[4,18],[3,45]]),('one_fixed_margin_swap',[[4,19],[3,44]])]:
    c=chi2_contingency(table,correction=False)
    odd,pval=fisher_exact(table)
    results.append([tag,*sum(table,[]),odd,c.expected_freq[0,0],c.statistic,c.pvalue,pval,chi2_contingency(table).pvalue])
save("deletions","test both CDKN2A_only RB1_only neither odds_ratio expected_both pearson_stat pearson_p fisher_two_sided_p yates_p",results)
log('deletions',results)
log('zero_upper',1-.05**(1/90))
# Fuse by name and allow one alias change across print and S2/S3/S6.
a={r[1]:r for r in rows(2)[1:]if r[1]}
g={r[0]:r for r in rows(3)[1:]if r[0]}
tr={r[0]for r in rows(6)[1:]if r[0]}
assert len(a)==11 and tr==set(a)and g.keys()<=tr and len(g)==10
save("fusion","S2_sample S2_pair S2_fusion_spanning S2_native_junction S6_listed S3_product S3_sequence_field_present",[[a[k][0],k,int(a[k][2]),int(a[k][3]),k in tr,g[k][3]if k in g else "absent",int(k in g and bool(g[k][4]))]for k in a])
log("fusion",len(a),Counter(r[0]for r in a.values()),sum(bool(r[4])for r in g.values()))
# Table 2 strong/one-pair evidence. Exact descriptive permutation of expression labels.
strong={"MeWo","M980928","M980409","M970109"}
weak={"M000216","M990802","501 Mel"}
d=rows(4)
assert len(d)==17344 and d[5200][1]=="CDK2"
cdk=list(zip(d[0][2:-1],d[5200][2:-1]))
assert len(cdk)==10
save("cdk2","sample CDK2_RPKM Table2",[[s,v,"strong"if s in strong else "one_pair"if s in weak else "none"]for s,v in sorted(cdk,key=lambda z:-z[1])])
perm=[]
for gr,include in [(strong,set()),(strong|weak,set()),(strong,weak)]:
    keep=[(s,x)for s,x in cdk if s not in include]
    def diff(group):
        return statistics.mean(x for s,x in keep if s in group)-statistics.mean(x for s,x in keep if s not in group)
    diffs=[diff(k)for k in itertools.combinations([s for s,x in keep],len(gr))]
    perm.append([len(gr),len(keep)-len(gr),len(include),statistics.mean(x for s,x in keep if s in gr),statistics.mean(x for s,x in keep if s not in gr),sum(abs(v)>=abs(diff(gr))-1e-9 for v in diffs),len(diffs)])
log('CDK2',perm)
save("labels","positive comparison excluded positive_mean comparison_mean at_least_as_extreme allocations",perm)
with gzip.open(R/'1922.gz','rt')as f:
    line=next(l for l in f if l.startswith('!Sample_title'))
    log("GSE1922",len(line.split('\t'))-1,line.count('_Ctrl_'),line.count('_Kin_'))

# Maher et al. (2009) supplement, Table 4. No molecular sequences exported.
import fitz,re
with fitz.open(R/'ms.pdf')as pdf:
    text=pdf[12].get_text()
    labels=re.findall(r"\b(?:Yes|No)\b",text)
    assert len(labels)==15 and labels.count("Yes")==10
    log("Maher_Table4",len(labels),labels.count("Yes"))
    assert pdf[16].get_text().count("Class V:")==5
    log("Maher_Table7_ClassV",5)
# Figure 4B exact calculation using integer weights, without SciPy.
den=math.comb(70,7)
w=[math.comb(23,i)*math.comb(47,7-i) for i in range(8)]
assert sum(w)==den and abs(sum(v for v in w if v<=w[5])/den-results[0][-2])<1e-13
# The K562 reference does not belong in the melanoma fraction.
assert int(m[0][2])==15507719 and m[0][-1]==3996241
