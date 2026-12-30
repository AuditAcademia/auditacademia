"""Numeric comparisons only. Run python image_check.py [path_to_TIFF].
The published TIFF is used directly. No extracted frames or slides are inputs.
Requires numpy, requests and opencv-python. Coordinates use zero-based x,y.
"""
import sys, csv, hashlib, math
from pathlib import Path
from itertools import combinations
import cv2 as cv, numpy as np, requests
cv.setNumThreads(1)
cv.setRNGSeed(41026)
url='https://pmc-oa-opendata.s3.amazonaws.com/PMC5223434.1/12943_2016_575_MOESM2_ESM.tif'
if len(sys.argv)>1:raw=Path(sys.argv[1]).read_bytes()
else:
 r=requests.get(url,timeout=60);r.raise_for_status();raw=r.content
assert hashlib.sha256(raw).hexdigest()=='da27635031260a01fe077dd6b8c24df70a5ec31ae781b739b8591c14a6bcfcaa'
im=cv.imdecode(np.frombuffer(raw,np.uint8),cv.IMREAD_COLOR)
assert im.shape==(1600,1201,3)
print('OpenCV',cv.__version__,'NumPy',np.__version__)
# Ordered as knockdown 0 h, control 0 h, knockdown 24 h, control 24 h.
boxes=[(141,44,202,198),(141,246,203,204),(354,44,201,199),(354,246,201,204),
       (651,44,198,199),(647,250,202,200),(859,44,208,199),(860,250,201,200),
       (143,501,202,193),(144,705,201,205),(349,501,205,193),(349,705,205,205)]
names=[c+'_'+g for c in ['H446','H446DDP','H69AR'] for g in ['shTUG1_0h','shControl_0h','shTUG1_24h','shControl_24h']]
panels=[im[y:y+h,x:x+w] for x,y,w,h in boxes]
def tab(file,fields,rows):
 with open(file,'w',encoding='utf8',newline='') as f:
  d=csv.writer(f,delimiter='\t',lineterminator='\n'); d.writerow(fields);d.writerows(rows)
tab('fields.tsv',['panel','x','y','width','height'],[[n,*b] for n,b in zip(names,boxes)])
# Fit a spatial relationship independently using reciprocal, ratio-tested SIFT
# correspondences in the outer cell bands only. Exclude the entire gap and guides.
def points(a):
 h,w=a.shape[:2]
 keep=np.zeros((h,w),np.uint8)
 keep[9:-9,9:int(.28*w)]=255;keep[9:-9,int(.72*w):-9]=255
 k,d=cv.SIFT_create().detectAndCompute(a[:,:,1],keep)
 return np.float32([z.pt for z in k]),d
def good(p,q):
 return {(m.queryIdx,m.trainIdx) for m,n in cv.BFMatcher().knnMatch(p,q,k=2) if m.distance<.75*n.distance}
def fit(A,B):
 a,p=A;b,q=B
 pairs=sorted(good(p,q)&{(j,i) for i,j in good(q,p)})
 if len(pairs)<4:return len(pairs),None,None,None
 i,j=map(list,zip(*pairs))
 M,mask=cv.estimateAffine2D(a[i],b[j],method=cv.RANSAC,ransacReprojThreshold=2,maxIters=5000,confidence=.999)
 if M is None:return len(pairs),None,None,None
 return len(pairs),M,mask[:,0].astype(bool),np.column_stack((a[i],b[j]))
def squared(x,y):return float(np.corrcoef(x.flatten(),y.flatten())[0,1]**2)
def red(x):
 b,g,r=cv.split(x.astype('int16'))
 return (r>110)&(r>g+50)&(r>b+50)
def sample(field,M,shape):return cv.warpAffine(field,M,(shape[1],shape[0]),flags=cv.INTER_LINEAR)
def statistics(left,right,M,tag):
 q=sample(right,M,left.shape); yy,xx=np.indices(left.shape[:2])
 bands=(yy>=9)&(yy<left.shape[0]-9)&(xx>=9)&(xx<left.shape[1]-9)&((xx<.28*left.shape[1])|(xx>=.72*left.shape[1]))
 x=left[:,:,1];y=q[:,:,1]
 print(tag,'green r^2 full, side bands, left, right',*[round(squared(x[k],y[k]),6) for k in (np.ones_like(x,bool),bands,bands&(xx<100),bands&(xx>=100))])
 u=red(left);v=red(q)
 print(tag,'red pixels A,B,intersection,union',u.sum(),v.sum(),(u&v).sum(),(u|v).sum())
 print('red within 2 px of other red',round(float((u&(cv.dilate(v.astype('uint8'),np.ones((5,5),np.uint8))>0)).sum()/u.sum()),4))
feat=[points(k) for k in panels]
allpairs=[]
for i,j in combinations(range(12),2):
 n,M,mask,xy=fit(feat[j],feat[i])
 count=0 if mask is None else int(mask.sum())
 allpairs.append([names[i],names[j],n,count])
 if i==0 and j==1:
  assert count>=30
  print('control to shTUG1, estimated directly from green side bands',M)
  angle=math.degrees(math.atan2(M[1,0]-M[0,1],M[0,0]+M[1,1]))%360
  print('image coordinate angle',round(angle,4),'scales',np.linalg.svd(M[:,:2],compute_uv=False))
  print('distinct matched locations in control',len(np.unique(xy[mask,:2],axis=0)))
  tab('points.tsv',['control_x','control_y','knockdown_x','knockdown_y','inlier'],[[*p,int(b)] for p,b in zip(xy,mask)])
  statistics(panels[i],panels[j],M,'Independent')
allpairs.sort(key=lambda x:-x[-1])
tab('comparisons.tsv',['A','B','reciprocal_matches','affine_inliers'],allpairs)
print('First three by inliers',allpairs[:3])
assert len(allpairs)==66 and allpairs[0][:2]==names[:2]
# Reproduce the submitted overlay's numeric result independently of the detection step.
# Only this last block uses the supplied transform from PMC5223434_S2A_geom.json.
given=np.array([[-.9935124116125851,-.00044682928292752303,200.90403517930804],
                [-.00003666323592857653,-.9685746707622562,197.00321860789208]])
statistics(panels[0],panels[1],given,'Supplied transform')
print('Unrotated green r2, scale only',squared(panels[0][:,:,1],cv.resize(panels[1][:,:,1],(202,198))))
print('180 degrees green r2, scale only',squared(panels[0][:,:,1],cv.resize(panels[1][::-1,::-1,1],(202,198))))
# Rough visual consistency check, NOT the original assay. Estimate separation
# between the two red dotted guides, normalized to display width, by tracing
# their centroids across the middle 90 percent of the field height.
def gap(panel,cut):
 h,w=panel.shape[:2]
 b,g,r=cv.split(panel.astype(np.int16))
 _,_,stats,centers=cv.connectedComponentsWithStats(((r>cut)&(r>g+50)&(r>b+50)).astype(np.uint8))
 dots=centers[1:][stats[1:,-1]>=3]
 dots=dots[np.argsort(dots[:,0])]
 k=int(np.argmax(np.diff(dots[:,0])))+1
 edges=[]
 for line in (dots[:k],dots[k:]):
  assert len(line)>10
  line=line[np.argsort(line[:,1])]
  edges.append(np.interp(np.linspace(.05,.95,200)*h,line[:,1],line[:,0]))
 return float(np.mean(edges[1]-edges[0])/w)
rows=[]
for cut in (90,110,145):
 widths=[gap(p,cut) for p in panels]
 for i in (0,1,4,5,8,9):
  rows.append([cut,names[i][:-3],widths[i],widths[i+2],1-widths[i+2]/widths[i]])
tab('guides.tsv',['red_cut','group','gap_0h_width_fraction','gap_24h_width_fraction','illustrative_closure_fraction'],rows)
