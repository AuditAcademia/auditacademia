"""Read the supplied article and supplement after running extract.py for the source hashes."""
import csv,sys,math,io,zipfile
import fitz,docx,numpy as np
from PIL import Image
pdf,supp=sys.argv[1:3]
doc=fitz.open(pdf)
with zipfile.ZipFile(supp) as z:
    im=np.array(Image.open(io.BytesIO(z.read('word/media/image1.png'))).convert('RGB'),int)
assert im.shape[:2]==(313,463)
r,g,b=im[:,:330].transpose(2,0,1)
curves={'LRT':(r-g>50)&(r-b>50),'CT':(b-r>55)&(g-r>32)&(b-g>30),'FCPT':(g-b>55)&(g-r>15)}
# Tick centers read from the embedded raster, pixel indices count from zero.
x0,dx=65.5,60.0
def fraction(x):return 10**(-(x-x0)/dx)
with open('plot.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('nominal method row x_pixel estimated_fraction x_plus_2 x_minus_2 band_min band_max'.split())
    for nominal in (.01,.05):
        y=round(237.7+36.35*math.log10(nominal))
        for name,mask in curves.items():
            mask[:,:66]=False
            x=np.median(np.nonzero(mask[y])[0])
            band=np.nonzero(mask[y-1:y+2])[1]
            row=[nominal,name,y,x,fraction(x),fraction(x+2),fraction(x-2),fraction(band.max()),fraction(band.min())]
            w.writerow(row)
            print(name,nominal,'x',x,'fraction and image sensitivity',*[round(t,7) for t in row[4:]])
s=doc[2].get_text().splitlines()
ptext={'hsa04000':4.36e-91,'hsa04080':2.5e-11,'hsa04020':4.9e-8}
def number(s):return float(s.replace(" 3 10\x02","e-"))
rows=[(s[i],number(s[i+2]),number(s[i+4])) for i in range(61,206,6)]
assert len(rows)==25 and rows[2]==('hsa04740',2.61e-32,1.23e-30)
assert sorted(p for k,p,q in rows)==[p for k,p,q in rows]
def bh(m):
    v=[m*p/i for i,(k,p,q) in enumerate(rows,1)]
    return [min([1]+v[i:]) for i in range(len(v))]
def error(m):return max(abs(v/q-1) for v,(_,p,q) in zip(bh(m),rows))
m=min(range(25,501),key=error)
print('Best BH family size in 25..500, maximum relative error',m,error(m))
assert m==141 and error(m)<.01
with open('pathways.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('id rank text_p table_p larger_over_smaller adjusted_printed adjusted_bh141'.split())
    for i,((k,p,q),v) in enumerate(zip(rows,bh(m)),1):
        a=ptext.get(k)
        factor=max(p/a,a/p) if a else ''
        w.writerow([k,i,a,p,factor,q,v])
        if a:print(k,a,p,factor)
t=docx.Document(supp).tables
# Read each row once to avoid repeatedly traversing the table.
records=[[c.text.strip() for c in row.cells] for row in t[0].rows[1:]]
assert len(records)==384
for key,*vals in records:
    n,genes,ns,syn,percent=map(int,vals)
    assert n==ns+syn and 1<=genes<=n and min(ns,syn)>=0 and abs(100*ns/n-percent)<=.500001,key
print('S1 validated rows',len(records),records[:2])
print('S2 first row',[c.text for c in t[1].rows[1].cells])
def seconds(z):
    h,m,s=map(int,z.split(':'))
    return 3600*h+60*m+s
wall=[seconds(row.cells[1].text) for row in t[2].rows[1:]]
print('S3 sequential/mean and 1 vs 8 processor times',wall[2]/wall[1],wall[4]/wall[5])
print('TCGA rough rate, ratio to Figure 2A, implied Mb',19356/(316*33*.76),173.472/(19356/(316*33*.76)),19356/(316*173.472))
print('Age difference, RB1 nearest spacing and UBR4 span',round(60.4-51.3,1),797-787,3611-3604)
