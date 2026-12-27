"""Audit numerical statements in Vogelstein et al., Science 339, 1546 (2013).
Usage: python figures.py JOURNAL_DIR
Outputs aggregate data to stdout only. Use publisher files named as below.
Packages: openpyxl, pymupdf, numpy.  The archived publisher PDF is needed
for the drawing indices in the figure checks. No downloaded code is run.
"""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json, math, re, statistics, sys
import fitz
import numpy as np
import openpyxl as xl

p=Path(sys.argv[1])
names=['1235122TablesS1-4.xlsx','1235122TableS5.xlsx','article.pdf',
       'NIHMS496129-supplement-Supplementary_Material.xlsx']
out={'sha256':{nm:sha256((p/nm).read_bytes()).hexdigest() for nm in names if (p/nm).exists()}}
a,b=[xl.load_workbook(p/n,data_only=True) for n in names[:2]]
pdf=fitz.open(p/names[2])
def vals(j,book=a):
    return list(book.worksheets[j].values)
def nonempty(s):
    return {c.coordinate:c.value for row in s for c in row if c.value is not None}
if (p/names[3]).exists():
    arch=xl.load_workbook(p/names[3],data_only=True)
    assert a.sheetnames==arch.sheetnames
    assert all(nonempty(s)==nonempty(arch[s.title]) for s in a)
    out['author_archive_same_values']={'sheets':len(a.sheetnames),'cells':sum(len(nonempty(s)) for s in a)}
else:
    out['author_archive_same_values']='not checked'
assert [s.title for s in a]==['Table S'+v for v in '1A 1B 1C 1D 1E 2A 2B 3A 3B 3C 4'.split()]
s1a,s1b,s1c,s1d,s1e,s2a,s2b,s3a,s3b,s3c,s4=[
    vals(i)[start-1:end] for i,(start,end) in enumerate(
        [(3,142),(3,7),(4,29),(4,8),(4,381),(3,127),(3,15),(3,27),(3,40),(3,163),(3,45)])]
# S1A. Keep rows, case contributions and unique references distinct.
def numeric(x):
    return type(x) in (int,float)
def exposure(rows):
    return math.fsum(r[1]*r[2] for r in rows)
def describe(rows):
    valid=[r for r in rows if numeric(r[2])]
    counts=Counter()
    refs=Counter()
    for r in rows:
        refs[r[5]]+=r[1]
    for r in valid:
        counts[r[3]]+=r[1]
    return dict(rows=len(rows),cases=sum(r[1] for r in rows),PMIDs=len(refs),
                rows_gt100=sum(r[1]>100 for r in rows),PMID_totals_gt100=sum(n>100 for n in refs.values()),
                numeric_rows=len(valid),numeric_cases=sum(r[1] for r in valid),
                numeric_case_status=counts,weighted_events=exposure(valid),
                rounded_then_summed=sum(math.floor(r[1]*r[2]+.5) for r in valid))
prefixes=[]
for k in range(1,len(s1a)+1):
    visible=describe(s1a[:k])
    if visible['numeric_cases']==3284 and round(visible['weighted_events'])==294881:
        prefixes.append(k+2)
assert prefixes==[135]
out['S1A']={'all':describe(s1a),'published_pair_last_excel_row':prefixes,
            'through_135':describe(s1a[:133]),'rows136_142':describe(s1a[133:]),
            'row139_share_added':s1a[136][1]*s1a[136][2]/exposure(s1a[133:])}
# S1B. Verify each split and each pooled column.
for r in s1b:
    assert r[3]==r[4]+r[10] and r[4]==sum(r[5:10])
tot=s1b[-1]
assert all(tot[k]==sum(r[k] for r in s1b[:-1]) for k in range(1,11))
def pmids(x):
    return set(map(int,re.findall(r'\d{7,8}',str(x))))
out['S1B']=dict(study_entries=tot[1],distinct_PMIDs=len(set().union(*(pmids(r[11]) for r in s1b[:-1]))),
               pooled_reference=tot[11],cases=tot[2],events=tot[3],
               SBS=tot[4],SBS_fraction=tot[4]/tot[3],within_SBS_fractions=
               [tot[5]/tot[4],tot[6]/tot[4],sum(tot[7:10])/tot[4]])
# S1C. Crosswalk on compatible label, PMID and number of cases.
# Event differences can reflect differing inclusions. Membership and exact
# unrounded event totals are not disclosed for every contributing cohort.
maps=[(23,),(4,96),(61,),(3,102),(103,),(73,),(122,),(125,),(108,),(109,),(52,),(5,),
      (36,),(86,),(133,),(134,),(132,),(27,),(32,),(6,),(98,),(69,),(70,),(16,97),(131,),(101,)]
labels=iter([8,33,12,66,74,49,57,79,53,35,66,39,147,163,135,42,45,41,11,14,8,12,4])
cross={}
for i,(r,ids) in enumerate(zip(s1c,maps),4):
    rows=[s1a[j-3] for j in ids]
    assert sum(v[1] for v in rows)==r[2] and {v[5] for v in rows}==pmids(r[9]),i
    n=r[2]
    rec=dict(label=r[0],S1A_rows=ids,cases=n,A_implied=exposure(rows),C_implied=r[3]*n,
             C_minus_A=r[3]*n-exposure(rows),C_mean=r[3],C_median=r[5])
    if r[8]=='Yes':  # manual transcription of Figure 1A
        rec['figure1A']=next(labels)
        assert rec['figure1A']==math.floor(r[5]+.5),i
    cross[i]=rec
assert len(cross)==26 and next(labels,None) is None
ped=s1c[-5:]
out['S1C']=dict(rows=cross,implied_totals_differ_gt_half=sum(abs(r['C_minus_A'])>.5 for r in cross.values()),
   figure1A_labels=sum('figure1A' in r for r in cross.values()),pediatric_cases=sum(r[2] for r in ped),
   pediatric_weighted_mean=sum(r[2]*r[3] for r in ped)/sum(r[2] for r in ped),
   pediatric_equal_means=statistics.mean(r[3] for r in ped),pediatric_equal_medians=statistics.mean(r[5] for r in ped))
out['S1D']=[dict(row=i,label=r[0],cases=[r[k] for k in (2,8,12,16)],component_means=
                       [r[k] for k in (3,4,9,13,17)],SBS_implied=r[2]*r[3],indels_implied=r[2]*r[4],
                       subtle_implied=r[2]*r[5]) for i,r in enumerate(s1d,4)]

# Figure 1B uses a split linear axis. Calibrate from the actual PDF ticks.
d=pdf[1].get_drawings()
indices=[8,20,18,21,13,9,7,16,12,14,10,23,22,24,17,15,5,11,19,6,4,26,28,25,27,29]
xs=sorted(x[1].x for x in d[6]["items"])
low=lambda y:250*(d[8]['items'][0][1].y-y)/(d[8]['items'][0][1].y-d[7]['items'][1][1].y)
high=lambda y:500+1000*(d[10]['items'][0][1].y-y)/(d[10]['items'][0][1].y-d[10]['items'][2][1].y)
def center(i,k):
 y=[t[1].y for m in k for t in d[m]['items'] if abs(t[1].y-t[2].y)<.001 and abs((t[1].x+t[2].x)/2-xs[i])<.8]
 return sorted((low(y0) if i>0 else high(y0)) for y0 in y)

lines=[]
for i,k in enumerate(indices):
    marks=center(i,[11])+center(i,[12,13])
    row=s1c[k-4]
    assert len(marks)==(2 if k==4 else 3)
    if k==4:
        assert row[5]==row[7]
    scale=abs((high(1)-high(0)) if i==0 else (low(1)-low(0)))
    lines.extend(abs(x-y)/scale for x,y in zip(marks,row[5:8]))
out['figure1B']=dict(visible_lines=len(lines),max_abs_difference_points=max(lines),
                     coincident_median_upper_quartile_row=4)
# Figure 5. Use only observed counts. An N/A field adds nothing to recorded
# counts. This is a reconstruction of the bins, not a claim the event is absent.

def pixels(n,i=0):
 im=fitz.Pixmap(pdf,pdf[n].get_images()[i][0])
 if im.colorspace.n!=3:im=fitz.Pixmap(fitz.csRGB,im)
 return np.frombuffer(im.samples,dtype=np.uint8).reshape((im.height,im.width,im.n))[:,:,:3].astype(int)
def runs(arr):
 z=np.array(arr,dtype=int);starts=np.where(np.diff(z,prepend=0)==1)[0];ends=np.where(np.diff(z,append=0)==-1)[0]+1;return list(zip(starts.tolist(),ends.tolist()))
# Figure 3 colored component heights in the raster, in workbook order.
img3=pixels(2,1)
# Vertical calibration at x=280 from 9 grid lines. The front faces have
# different origins from the rear grid, so use only differences in height.
grid=runs(img3[:,280,0]<185)
grid=[(i+j-1)/2 for i,j in grid if 60<=i<580]
assert len(grid)==9
perunit=(grid[-1]-grid[0])/80
stacks=[]
palette=np.array([[78,131,192],[195,85,82],[156,188,90],[129,98,165],[75,173,198]])
for x,row in zip([220,360,500,630,765],s1d):
    deltas=np.linalg.norm(img3[:,x,None,:]-palette,axis=2)
    # Keep a single region adjacent to the front faces. Ignore perspective tops.
    axes=np.where(deltas.min(axis=1)<32)[0]
    axes=axes[axes<580][::-1]
    cuts=np.where(np.diff(axes)<-4)[0]
    if len(cuts):
        axes=axes[:cuts[0]+1]
    nplot=np.bincount(deltas[axes].argmin(axis=1),minlength=5)
    nprinted=[row[k] if numeric(row[k]) else 0 for k in (3,4,9,13,17)]
    diff=(nplot-np.array(nprinted)*perunit)
    stacks.append(dict(label=row[0],detected=nplot.tolist(),expected=nprinted,diff_pixels=diff.tolist()))
out["figure3"]=dict(stacks=stacks,pixels_per_unit=perunit,
    max_abs_difference_pixels=max(abs(y) for row in stacks for y in row['diff_pixels']))
assert out["figure3"]["max_abs_difference_pixels"]<2
p5=pixels(5);r,g,b_=p5.transpose((2,0,1));red=(r>120)&(g<86)&(b_<88);blue=(b_>75)&(g>44)&(r<58)&(b_>r+46)
block=pdf[5].get_drawings()[0]['items'];frame=pdf[5].get_image_rects(pdf[5].get_images()[0][0])[0]
px=lambda x:(x-frame.x0)/frame.width*p5.shape[1];py=lambda y:(y-frame.y0)/frame.height*p5.shape[0]
ticks=[px(u[1].x) for u in block[1:-7]];base=py(block[-6][1].y);ceil=py(block[-1][1].y)
groups=['Medulloblastoma','Pancreas','Glioblastoma','Colorectal','Breast']
def extract5(center,mask,offset):
 x=round(center+offset);y=int(base)
 z=runs(mask[:y,x-2:x+3].sum(1)>=3)
 z=[(l,k) for l,k in z if k>=y-4 and k-l>1]
 return 100*(base-z[-1][0])/(base-ceil) if z else 0.
def recorded(row):
 return sum(x for x in row[2:6] if type(x)==int)
def onco(row):
 return sum(x for x in row[3:5] if type(x)==int)

def distribution(rows,f):
    z=Counter(f(r) for r in rows)
    return dict(n=len(rows),histogram=z,mean=sum(k*v for k,v in z.items())/len(rows),
               two_eight=sum(v for k,v in z.items() if 2<=k<=8),
               three_six=sum(v for k,v in z.items() if 3<=k<=6))
assert len({r[0] for r in s1e})==len(s1e)
complete=[r for r in s1e if all(numeric(x) for x in r[2:6])]
partial=[r for r in s1e if not all(numeric(x) for x in r[2:6])]
observed=lambda r:sum(r[2:4])
summary=dict(all_recorded=distribution(s1e,recorded),
   complete=distribution(complete,recorded),sequence_only=distribution(s1e,observed),
   adults=distribution([r for r in s1e if r[1]!='Medulloblastoma'],recorded),
   incomplete=Counter(f'{r[1]} {r[6]} {r[4]} {r[5]}' for r in partial),
   above_eight={i:recorded(r) for i,r in enumerate(s1e,4) if recorded(r)>8})
chart={}
residuals=[]
for k,group in enumerate(groups):
    rows=[r for r in s1e if r[1]==group]
    hist=chart[group]={}
    for color,nm,fn,offset in [(red,'oncogene',onco,-4),(blue,'all',recorded,4)]:
        obs=[float(extract5(ticks[k*11+j],color,offset)) for j in range(9)]
        exp=[100*sum(fn(r)==j for r in rows)/len(rows) for j in range(9)]
        residuals.extend(abs(x-y) for x,y in zip(obs,exp))
        hist[nm]=dict(**distribution(rows,fn),bar_heights_percent=obs,from_rows_percent=exp)
out['S1E']=summary
out['figure5']=dict(series=chart,bins=len(residuals),max_abs_difference_percentage_points=max(residuals))
assert len(lines)==77 and max(lines)<.3 and len(residuals)==90 and max(residuals)<.55
# S2A. This tests visible score logic only. The minimum event counts and
# manual curation cannot be reconstructed from sample counts in column C.
def label(r,threshold):
    if r[4]>.2 or (r[3]>.2 and r[4]>threshold):
        return 'TSG'
    if r[3]>.2:
        return 'Oncogene'
    return 'unclassified'
def mismatches(t):
    return {r[0]:[i,r[3],r[4],r[5]] for i,r in enumerate(s2a,3) if label(r,t)!=r[5]}
cuts=sorted({0,.05,.2}|{r[4] for r in s2a if 0<=r[4]<=.2})
minimum=min(len(mismatches(t)) for t in cuts)
all2={r[0] for r in s2a+s2b}
assert len(all2)==len(s2a+s2b)==138
out['S2']=dict(distinct=len(all2),A=Counter(r[5] for r in s2a),B=Counter(r[3] for r in s2b),
    score_20_20=Counter(f'{r[3]>.2} {r[4]>.2}' for r in s2a),
    score_with_5_override=Counter(label(r,.05) for r in s2a),
    mismatch_5_override=mismatches(.05),mismatch_20_only=mismatches(.2),
    best_possible_uniform_threshold_mismatches=minimum,
    best_breakpoints={str(t):sorted(mismatches(t)) for t in cuts if len(mismatches(t))==minimum},
    pathways=sorted({s.strip() for rows,col in [(s2a,6),(s2b,4)] for r in rows for s in re.split('[;,]',r[col]) if s.strip()}))
# Check a possible explanation for the seven mismatches. If the two published
# scores share a denominator and integer numerators, these are lower bounds,
# not estimates of the true counts. Column C counts samples, not events.
def smallest(r,start,tol):
    d,e=r[3:5]
    for total in range(start,20001):
        k,j=round(total*d),round(total*e)
        if abs(d-k/total)<=tol and abs(e-j/total)<=tol:
            return dict(total=total,clustered=k,truncating=j)
    raise ValueError(r[0])
limits={}
for r in s2a:
    if label(r,.05)!=r[5]:
        limits[r[0]]=dict(no_sample_assumption=smallest(r,1,1e-10),
                          if_all_samples_contribute=smallest(r,r[2],1e-10),
                          tolerance_1e_minus5=smallest(r,1,1e-5))
out['S2']['bounds']=limits
canonical=set('APC;RAS;HH;NOTCH;Chromatin Modification;PI3K;MAPK;STAT;TGF-b;DNA Damage Control;Transcriptional Regulation;Cell Cycle/Apoptosis'.split(';'))
other={}
for rows,col in [(s2a,6),(s2b,4)]:
    for r in rows:
        diff={s.strip() for s in re.split('[;,]',r[col])}-canonical
        if diff:
            other[r[0]]=sorted(diff)
out['S2']['extra_pathway_labels']=other
# S3/S4/S5. Exact, case-sensitive printed symbols. No inferred aliases.
out['S3AB']=dict(pairs=[len(s3a),len(s3b)],minimum_samples=min(r[3] for r in s3a+s3b),
    exact_overlap=sorted(all2&{r[k] for r in s3a+s3b for k in (1,2)}),
    nonnumeric_partner_counts=[r[:6] for r in s3a+s3b if not all(numeric(m) for m in r[4:6])])
s3overlap={}
repeated={}
for i,r in enumerate(s3c,3):
    names_c=[term.strip() for term in re.split('[,;.]+',r[1]) if term.strip()]
    x=sorted(set(names_c)&all2)
    if x:
        s3overlap[i]=[r[0],x]
    if len(names_c)>len(set(names_c)):
        repeated[i]=[r[0],[t for t,v in Counter(names_c).items() if v>1]]
out['S3C']=dict(rows=len(s3c),first_column=sorted(all2&{r[0] for r in s3c}),
                partner_matches=s3overlap,repeated=repeated)
out['S4']=dict(rows=len(s4),also_in_S2={i:r[0] for i,r in enumerate(s4,3) if r[0] in all2})
labels5={b.worksheets[k].title:{r[0].strip() for r in vals(k,b)[1:] if r[0]} for k in range(1,5)}
all5=set.union(*labels5.values())
out['S5']=dict(databases={k:len(v) for k,v in labels5.items()},union=len(all5),common=len(all2&all5),
               only_S2=sorted(all2-all5),only_S5=sorted(all5-all2),links=[r[2] for r in vals(0,b)[3:7]])
print(json.dumps(out,sort_keys=True,indent=2))
