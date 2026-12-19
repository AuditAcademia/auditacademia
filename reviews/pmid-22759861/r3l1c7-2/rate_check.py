"""New, independent scale check. Python 3.10+ standard library for the transcribed
inputs. Optionally verify against the supplied PDF, a Word conversion of S2 retaining
tracked changes, the public TCGA table of calls and the unaltered supplemental chart.
This script never downloads a file or runs source software.
"""
import argparse,csv,hashlib,io,json,math,statistics,zipfile
from pathlib import Path
from collections import Counter
from xml.etree import ElementTree as E

ap=argparse.ArgumentParser()
for k in ['pdf','methods_docx','calls','supplement']:
    ap.add_argument('--'+k,type=Path)
args=ap.parse_args()
def verify(f,digest):
    if hashlib.sha256(f.read_bytes()).hexdigest()!=digest:raise ValueError('Unexpected source file '+f.name)
# Figure 2A, left to right and Table S2.2a, current (inserted) rates per base.
names=['AT transition','AT transversion','CG transition','CG transversion',
       'CpG transition','CpG transversion','Indels','Overall']
bars=[38.038,53.785,63.238,132.524,471.657,146.183,8.636,173.472]
rates=[3.86e-7,5.38e-7,6.29e-7,1.33e-6,4.72e-6,1.47e-6,8.92e-8,1.74e-6]
# TCGA ovarian Methods S2, Table S2.3a, all nine displayed rows.
# Fisher, likelihood ratio and convolution FDR. TTN has a footnote.
m1={'TP53':(0,0,0),'BRCA1':(.2648,.0069,.0008),'CSMD3':(.945,.0886,.0071),
    'NF1':(1,.0914,.0154),'CDK12':(1,.0784,.0233),'FAT3':(1,.0914,.0236),
    'TTN':(1,.2257,.0236),'GABRA6':(1,.0914,.1181),'BRCA2':(1,.0914,.1426)}
m2=['TP53','BRCA1','NF1','FAT3','GABRA6','RB1','CSMD3','BRCA2','CDK12']
fig2b='TP53 BRCA1 CSMD3 NF1 CDK12 FAT3 GABRA6 BRCA2 LRRC7 DUSP19 USH2A RB1'.split()
# Finite, positive printed P values from genes shared by Table S2.3a
# and Figure 2B. Order is Fisher, likelihood ratio, convolution.
published={'BRCA1':(2.62e-5,6.83e-7,7.62e-8),'CSMD3':(1.4e-4,9.66e-5,1.05e-6),
           'NF1':(4.47e-4,1.40e-4,3.05e-6),'CDK12':(8.05e-4,4.21e-5,5.77e-6),
           'FAT3':(6.79e-4,1.24e-4,8.06e-6),'GABRA6':(7.56e-3,2.1e-4,4.68e-5),
           'BRCA2':(4.78e-3,2.40e-4,6.36e-5)}
drawn={'BRCA1':(4.58015,6.16138,7.15427),'CSMD3':(3.86322,4.02855,5.97748),
       'NF1':(3.34846,3.86322,5.49956),'CDK12':(3.09098,4.37798,5.24218),
       'FAT3':(3.16455,3.90006,5.09512),'GABRA6':(2.11656,3.67932,4.34124),
       'BRCA2':(2.31883,3.62410,4.19418)}
if args.pdf:
    import fitz
    verify(args.pdf,'c788283727f9fd487d629a735f14dbcd0f798b31c97cf219a13ba7c03d26407a')
    with fitz.open(args.pdf) as f:
        shapes=f[2].get_drawings()
        grid=next(g for g in shapes if len(g['items'])==7 and 83<g['rect'].x0<84 and 88<g['rect'].y0<89)
        ticks=sorted(x[1].y for x in grid['items'] if x[0]=='l' and x[2].x-x[1].x>130)
        tops=sorted((g['rect'].x0,g['rect'].y0) for g in shapes if 6<g['rect'].width<7 and 177.7<g['rect'].y1<178)
        assert len(ticks)==6 and len(tops)==8
        assert [round(500*(ticks[-1]-y)/(ticks[-1]-ticks[0]),3) for _,y in tops]==bars
        ticks=sorted(x[1].y for x in shapes[0]['items'] if x[0]=='l' and x[2].x-x[1].x>130)
        assert len(ticks)==5
        recovered={}
        for i in [3,2,1]:
            boxes=sorted((r[1].x0,r[1].y0) for r in shapes[i]['items'] if r[0]=='re')
            assert len(boxes)==12
            for gene,(_,y) in zip(fig2b,boxes):
                if gene in published:
                    recovered.setdefault(gene,[]).append(round(8*(ticks[-1]-y)/(ticks[-1]-ticks[0]),5))
        assert {k:tuple(z) for k,z in recovered.items()}==drawn
if args.methods_docx:
    # LibreOffice Writer .doc to .docx. Include w:ins/w:t, omit w:del/w:delText.
    with zipfile.ZipFile(args.methods_docx) as z:xml=E.fromstring(z.read('word/document.xml'))
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    def visible(c):return ''.join(k.text or '' for k in c.findall('.//w:t',ns)).strip()
    tbl=[[[visible(c) for c in r.findall('w:tc',ns)] for r in t.findall('w:tr',ns)]
         for t in xml.findall('.//w:tbl',ns)]
    a,b,c=tbl[:3]
    assert 'S2.2a' in a[0][0] and 'S2.3a' in b[0][0] and 'S2.3b' in c[0][0]
    assert [float(r[1]) for r in a[2:10]]==rates
    assert {r[1].rstrip('*'):tuple(map(float,r[-3:])) for r in b[2:]}==m1
    assert [r[1] for r in c[2:]]==m2
    assert {r[1]:tuple(map(float,r[10:13])) for r in b[2:] if r[1] in published}==published
if args.calls:
    # Count public table entries by annotation. No case identifiers are used.
    verify(args.calls,'3b1d3b31f1fe847282e953b3d4fa03f1d2cfe8d6a7829f2f28d497598b7961fe')
    with args.calls.open(encoding='latin1',newline='') as f:
        next(f)
        counter=Counter()
        pik=Counter()
        for r in csv.DictReader(f,delimiter='\t',quoting=csv.QUOTE_NONE):
            category=r['Variant_Classification']
            if category:
                counter[category]+=1
                if r['Hugo_Symbol']=='PIK3CA':pik[category]+=1
    assert sum(counter.values())==19356 and counter['Silent']==4046
    assert pik==Counter(Silent=3,Missense_Mutation=2)
    print('Public TCGA entries',sum(counter.values()),'silent',counter['Silent'],'PIK3CA',dict(pik))
if args.supplement:
    from PIL import Image
    verify(args.supplement,'e5a456d14bccc77af2d5aff8b361130757308b51e0c9ab945992c7ed98cbb167')
    with zipfile.ZipFile(args.supplement) as z:
        im=Image.open(io.BytesIO(z.read('word/media/image1.png'))).convert('RGB')
    assert im.size==(463,313)
    def blue(x,y):
        r,g,b=im.getpixel((x,y))
        return b-r>55 and g-r>32 and b-g>30
    def frac(x):return 10**(-(x-65.5)/60)
    with open('curve_check.csv','w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['nominal','y','median_x','fraction','ratio','min_ratio_adjacent_rows','max_ratio_adjacent_rows'])
        for a0 in (.0001,.0005,.001,.002,.005,.01,.02,.03,.05,.1,.15,.2,.25,.3,.4,.45,.5):
            y=round(237.7+36.35*math.log10(a0))
            ids=[x for x in range(66,330) if blue(x,y)]
            span=[x for yy in range(y-1,y+2) for x in range(66,330) if blue(x,yy)]
            x=statistics.median(ids)
            w.writerow([a0,y,x,frac(x),frac(x)/a0,frac(max(span))/a0,frac(min(span))/a0])
mb=[r*1e6 for r in rates]
ratios=[v/x for v,x in zip(bars,mb)]
with open('rate_comparison.csv','w',encoding='utf8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['category','Figure_2A_as_labelled','TCGA_S2_2a_per_base','TCGA_per_Mb','figure_divided_by_TCGA','figure_divided_by_100','figure_minus_100x_TCGA'])
    for name,y,p,x,r in zip(names,bars,rates,mb,ratios):
        w.writerow([name,y,p,round(x,6),round(r,5),round(y/100,6),round(y-100*x,5)])
print('Overall ratio, range',ratios[-1],min(ratios),max(ratios))
print('Descriptive slope through origin',sum(v*x for v,x in zip(bars,mb))/sum(x*x for x in mb))
print('Largest absolute gap in printed units at 100x',max(abs(v-x*100) for v,x in zip(bars,mb)))
selected={g for g,(fisher,lr,ct) in m1.items() if ct<.15 and min(lr,fisher)<.15}
need_both=[g for g,(fisher,lr,ct) in m1.items() if g in selected and fisher>=.15]
assert len(selected)==8 and len(need_both)==7 and selected==set(m2)-{'RB1'}
print('Method 1 choices requiring both CT and LR',need_both)
print('Figure 2B beyond the two published lists',sorted(set(fig2b)-(selected|set(m2))))
assert set(published)==set(need_both)
errors=[]
with open('panel_b.csv','w',encoding='utf8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['gene','test','S2_3a_raw_p','S2_3a_negative_log10_p','figure2b_height','difference_log10_units'])
    for g,triple in published.items():
        for test,p,y in zip(['Fisher','Likelihood ratio','Convolution'],triple,drawn[g]):
            delta=y+math.log10(p)
            errors.append(abs(delta))
            w.writerow([g,test,p,round(-math.log10(p),6),y,round(delta,6)])
assert len(errors)==21 and max(errors)<.037
print('21 absolute differences in negative log10 units, median and maximum',statistics.median(errors),max(errors))
with open('decision_check.csv','w',encoding='utf8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['gene','S2_3a_Fisher_FDR','S2_3a_LR_FDR','S2_3a_CT_FDR','meets_S2_3a_rule','needs_LR_and_CT','in_S2_3b','in_Dees_Fig2B'])
    for g in dict.fromkeys(fig2b+list(m1)):
        flags=[int(g in selected),int(g in need_both)] if g in m1 else ['','']
        w.writerow([g,*m1.get(g,('','','')),*flags,int(g in m2),int(g in fig2b)])
