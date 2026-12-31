"""Read published images as data. Input folder documented in README.md."""
import sys, csv, hashlib, itertools
from pathlib import Path
import fitz
import cv2 as cv
import numpy as np
from scipy.stats import pearsonr

root=Path(sys.argv[1])
here=Path(__file__).resolve().parent
def save(name,head,rows):
    with (here/name).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(head.split());w.writerows(rows)
def raw(pdf,ref):
    return cv.imdecode(np.frombuffer(pdf.extract_image(ref)['image'],np.uint8),0)
def run():
    doc=fitz.open(root/'article.pdf')
    assert doc[4].get_images()[0][0]==88
    a=raw(doc,88)
    # The PDF uses a Separation /Black plate, hence more ink = higher number.
    assert a.shape==(1518,1415)
    b=255-cv.imread(str(root/'figure1.jpg'),0)
    assert b.shape==(789,709)
    names=['Normal-B','Tumor-B','Adjacent','Tumor']
    data=[]
    locations=[]
    for key,img,centers,scale in [
      ('PDF_CD56',a,[(135,568),(479,568),(826,570),(1171,570)],1),
      ('PMC_CD56',b,[(68,310),(240,310),(414,311),(587,311)],2),
      ('PDF_FSC',a,[(139,214),(488,214),(828,214),(1176,214)],1)]:
        x0,y0=(60//scale,193//scale)
        w,h=(276//scale,235//scale)
        yy,xx=np.indices((h,w))
        mask=np.ones((h,w),bool)
        if 'CD56' in key:
            # Drop crosshairs and allow extra space for mask shift.
            mask&=(abs(xx-x0)>6/scale)&(abs(yy-y0)>6/scale)
            # Same mask even in the label-free PDF. No tick marks or borders.
            mask&=(yy>37/scale)&~((xx>154/scale)&(yy>180/scale))
        else:
            mask&=(yy<169) # avoid polygon outlines around dense region
        smooth=cv.GaussianBlur(img.astype('float64'),(0,0),2.0/scale)
        edge=img.astype('float64')-smooth
        def region(src,j,dx=0,dy=0):
            x,y=centers[j];l,t=x-x0+dx,y-y0+dy
            return src[t:t+h,l:l+w][mask].astype('float64')
        if 'CD56' in key:
            for j,(x,y) in enumerate(centers):
                X=img[y-130//scale:y-12//scale,x-4:x+5].mean(0)
                Y=img[y-4:y+5,x+108//scale:x+200//scale].mean(1)
                xf=x-4+np.arange(9)@X/X.sum()
                yf=y-4+np.arange(9)@Y/Y.sum()
                locations.append([key,names[j],x,y,round(xf,3),round(yf,3)])
        for j,k in itertools.combinations(range(4),2):
            u=region(img,j)
            candidates=[]
            for dx,dy in itertools.product(range(-2,3),repeat=2):
                v=region(img,k,dx,dy)
                dif=np.mean((u-v)**2)
                candidates.append((dif,dx,dy))
            mse,dx,dy=min(candidates)
            v=region(img,k,dx,dy)
            hu=region(edge,j);hv=region(edge,k,dx,dy)
            # Squared Pearson correlation (OLS with an intercept), a photometric statistic.
            def r2(x,y):return round(float(pearsonr(x,y).statistic**2),7)
            bits1=u>=128;bits2=v>=128
            data.append([key,names[j],names[k],dx,dy,len(u),r2(u,region(img,k)),r2(u,v),
                r2(hu,hv),round(mse**.5,5),round(np.mean(np.abs(u-v)),5),
                round((bits1&bits2).sum()/(bits1|bits2).sum(),6)])
    save('pairs.tsv','source first second dx dy pixels R2_nominal R2_best R2_detail rmse mae ink_IoU',data)
    save('gates.tsv','source label reference_x reference_y centroid_x centroid_y',locations)
    # Find isolated little ink islands away from the dense cloud and the gates.
    def spots(x,y):
        win=a[y-180:y+42,x-60:x+205]
        _,_,stat,cent=cv.connectedComponentsWithStats((win>=128).astype(np.uint8))
        return np.array([(cx-60,cy-180) for (cx,cy),(l,t,w,h,n) in zip(cent[1:],stat[1:])
                  if 2<=n<=15 and abs(cx-60)>7 and abs(cy-180)>7 and 5<cx<257 and 4<cy<217])
    from scipy.spatial.distance import cdist
    sp=[spots(*xy) for xy in [(135,568),(479,568),(826,570),(1171,570)]]
    counts=[]
    for j,k in itertools.combinations(range(4),2):
        dist=cdist(sp[j],sp[k])
        matches=[dist[i,v] for i,v in enumerate(dist.argmin(axis=1)) if dist[:,v].argmin()==i]
        counts.append([names[j],names[k],len(sp[j]),len(sp[k])]+[sum(d<=lim for d in matches) for lim in [0.75,1,1.5,2]])
    save('islands.tsv','first second n1 n2 within_0.75px within_1px within_1.5px within_2px',counts)
if __name__=='__main__':run()
