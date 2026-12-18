"""Extract dot centers and axis readings from the 1954 PMC scan. Usage: python read_scan.py path.pdf"""

import sys, json
import fitz
import cv2
import numpy as np

# Figure, label, ICD, rough lower left at 1.7 screen pixels per PDF point, tick spacing, table coefficient, WHO list.
panels = [
 (1,'Oesophagus M','150',305,399,39,6.26,'045'),
 (1,'Stomach M','151',184,595,39.4,5.91,'046'),
 (1,'Stomach F','151',421,595,39.4,5.27,'046'),
 (1,'Pancreas M','157',183,792,39.4,5.76,''),
 (1,'Pancreas F','157',420,793,39.4,6.48,''),
 (2,'Colon M','153',184,498,48.3,5.18,'047'),
 (2,'Colon F','153',474,500,48.3,4.97,'047'),
 (2,'Rectum M','154',184,738,48.3,5.62,'048'),
 (2,'Rectum F','154',473,740,48.3,5.03,'048'),
 (3,'Lung M','162+163',146,506,48.4,None,'050'),
 (3,'Lung F','162+163',438,508,48.4,None,'050'),
 (3,'Bladder M','181',145,747,48.4,None,''),
 (3,'Prostate M','177',436,750,48.4,None,'054'),
 (4,'Breast F','170',187,515,49,None,'051'),
 (4,'Ovary F','175',481,518,49,None,''),
 (4,'Cervix F','171',185,758,49,None,'052'),
 (4,'Corpus uteri F','172',479,760,49,None,'053')]
def read(pdf):
    doc=fitz.open(pdf)
    result=[]
    for fig,label,icd,l,b,step,printed,who in panels:
        page=doc[fig+1]
        pix=fitz.Pixmap(doc,page.get_images()[0][0])
        assert (pix.width,pix.height,pix.n)==(4024,5700,1)
        ink=(np.frombuffer(pix.samples,dtype=np.uint8).reshape(5700,4024)<128).astype('uint8')
        scale=600/(72*1.7)
        x,y,h=[round(v*scale) for v in (l,b,step)]
        # centers of short runs of ink crossing each tick, robust to stray ink
        def center(img,x0,y0,w=26,height=11):
            cut=img[y0-height:y0+height+1,x0-w:x0+w+1]
            ys,xs=np.where(cut)
            assert len(xs)>38,(label,x0,y0,len(xs))
            signal=cut.sum(0)
            candidates=np.where(signal>=max(6,signal.max()*.77))[0]
            groups=np.split(candidates,np.where(np.diff(candidates)>1)[0]+1)
            return x0+float(min(groups,key=lambda a:abs(a.mean()-w)).mean())-w
        xt=[center(ink,x+h*j,y-34) for j in range(6)]
        yt=[center(ink.T,y-h*j,x+37) for j in range(4)]
        # Also estimate how much axes lean by measuring each axis away from ticks.
        vv=[(y-round(h*j),center(ink,x,y-round(h*j))) for j in (.55,1.55,2.55)]
        hh=[(x+round(h*j),center(ink.T,y,x+round(h*j))) for j in (.45,1.45,2.45,3.45,4.45)]
        left,top=x+round(.22*h),y-round(4.06*h)
        roi=ink[top:y+28,left:x+round(4.88*h)]
        dist=cv2.distanceTransform(roi,cv2.DIST_L2,cv2.DIST_MASK_PRECISE)
        n,cc,stats,_=cv2.connectedComponentsWithStats((dist>=9).astype('uint8'))
        dots=[]
        for k in range(1,n):
            if stats[k,4]<14:continue
            sy,sx=np.where(cc==k)
            v=dist[sy,sx]
            if v.max()<12.5:continue
            dots.append([round(left+float(sx.mean()),4),round(top+float(sy.mean()),4),round(float(v.max()),6)])
        dots.sort()
        assert len(dots)==(9 if label in ('Pancreas F','Prostate M') else 10),label
        result.append(dict(figure=fig,label=label,icd=icd,table=printed,who=('A'+who if who else ''),xt=xt,yt=yt,
                           vertical=vv,horizontal=hh,slice=[y-34,x+37],dots=dots))
    return result
if __name__=='__main__':
    d=read(sys.argv[1])
    print(json.dumps(d,indent=2))
