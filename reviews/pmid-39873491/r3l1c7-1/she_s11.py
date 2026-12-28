"""Audit She et al., Supplementary Figure 11 (p. 11). Offline, same inputs as she_figure4.py.
The workbook rows (1-based Excel) and columns (0-based from C) below
transcribe the heatmap label order. Verify the transcription by identifying
the nearest profile in the complete workbook separately for every pixel row.
"""
import sys
from pathlib import Path
import openpyxl as xl
import fitz
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
book=root/'Figure 4B-J.xlsx'
import numpy as np
rows=[66,9,23,40,8,57,45,51,58,61,7,22,56,13,14,36,53,12,37,44,64,33,67,59,70,41,35,46,28,11,27,18,48,55,34,16,25,68,69,24,30,49,65,43,50,62,42,26,31,47,54,19,29,60,6,15,20,21,39,10,32,38,5,17]
cols=[9,1,2,10,11,0,4,3,5,14,12,13,6,7,8,15,16,17]
w=list(xl.load_workbook(book,read_only=True).active.values)
v=np.array([w[i-1][2:]for i in rows])[:,cols]
s=fitz.open(root/'msystems.01131-24-s0001.pdf');p=s[10]
draw=p.get_drawings()
rects=[d for d in draw if round(d['rect'].width,1)==7.6 and round(d['rect'].height,1)==7.9]
rects=sorted(rects,key=lambda d:(round(d['rect'].y0,1),d['rect'].x0))
assert len(rects)==64*18
print('Colored cells in S11',len(rects))
px=np.array([r['fill']for r in rects]).reshape(64,18,3)
z=(v-v.mean(1,keepdims=True))/v.std(1,ddof=1,keepdims=True)
# Use the six displayed tick positions and the PDF transform. The legend
# image is stored upside down. Its native first row is the blue end.
xref=p.get_images()[0][0]
pix=fitz.Pixmap(s,xref)
ramp=np.frombuffer(pix.samples,dtype=np.uint8).reshape(130,14,3)[:,7,:]/255
_,matrix=p.get_image_rects(xref,transform=True)[0]
centers=matrix.f+(np.arange(130)+.5)*matrix.d/130
ticks=np.array([d['rect'].y0 for d in draw if 45.9<d["rect"].x0<46 and d["rect"].y0<180 and 3.49<d['rect'].width<3.51])
assert len(ticks)==6 and matrix.d<0
zscale=np.polyval(np.polyfit(ticks,np.arange(-2,4),1),centers)
obs=zscale[np.argmin(((px[:,:,None,:]-ramp[None,None,:,:])**2).sum(3),axis=2)]
for label,fit in [('sample SD',z),('population SD',z*np.sqrt(18/17)),('SEM',z*np.sqrt(18))]:
 print(label,'mean absolute gap in plotted Z after clipping',round(abs(np.clip(fit,zscale.min(),zscale.max())-obs).mean(),6))
all_data=np.array([w[i-1][2:] for i in range(5,71)])[:,cols]
all_z=(all_data-all_data.mean(1,keepdims=True))/all_data.std(1,ddof=1,keepdims=True)
matched=np.argmin(np.mean(abs(obs[:,None,:]-all_z[None,:,:]),axis=2),axis=1)+5
print('Rows matching the closest of all 66 profiles',np.sum(matched==rows))
assert list(matched)==rows
print('Omitted workbook rows',[(r,w[r-1][0]) for r in range(5,71) if r not in rows])

# Extract daughter endpoints from each vector U shape. Keep each branch's
# set of leaves and the plotted height at which each leaf pair first joins.
# This avoids depending on arbitrary leaf order within a branch.
from scipy.cluster.hierarchy import linkage,cophenet
from scipy.spatial.distance import squareform
def tree(draw,n,axis):
 nodes=[(val,set([i])) for i,val in enumerate(np.linspace(*[(186.3,685.89),(71.75,200.68)][axis],n))]
 ref=[67.66,182.21437][axis]; mat=np.zeros((n,n)); gene=[]
 for d in draw:
  a,b,c=d['items']
  l,r=a[1],c[2]
  pick=[l[1-axis],r[1-axis]]
  hits=[]
  for x in pick:
   k=int(np.argmin([abs(node[0]-x)for node in nodes]))
   val,cl=nodes.pop(k)
   assert abs(val-x)<.1,(val,x)
   hits.append(cl)
  parent=hits[0]|hits[1]; gene.append(frozenset(parent))
  nodes.append((sum(pick)/2,parent))
  for i in hits[0]:
   for j in hits[1]:
    mat[i,j]=mat[j,i]=ref-b[1][axis]
 assert len(nodes)==1
 return squareform(mat),set(gene)
def clust(X):
 L=linkage(X,method='average',metric='euclidean')
 members=[frozenset([i])for i in range(len(X))]
 for a,b,_,_ in L: members.append(members[int(a)]|members[int(b)])
 return cophenet(L),set(members[len(X):])
print("Displayed rows only. Axis (0 metabolites, 1 samples), cophenetic Pearson r vs PDF, matched joins, total joins, max normalized height error")
for axis,(drawing,data)in enumerate([(draw[1:64],z),(draw[64:81],z.T)]):
 h1,g1=tree(drawing,len(data),axis);h2,g2=clust(data)
 print(axis,np.corrcoef(h1,h2)[0,1], len(g1&g2),len(g1),abs(h1/h1.max()-h2/h2.max()).max())

# Sensitivity only. Add both omitted rows, recluster, then restrict the
# resulting distances and join memberships to the shared labels.
print("All 66 rows and then restricted to common labels, same metrics")
extra=np.array([w[i-1][2:]for i in [52,63]])[:,cols]
zplus=np.vstack([z,(extra-extra.mean(1,keepdims=True))/extra.std(1,ddof=1,keepdims=True)])
for axis,(drawing,data)in enumerate([(draw[1:64],zplus),(draw[64:81],zplus.T)]):
 n=[64,18][axis];h1,g1=tree(drawing,n,axis);h2,g2=clust(data);h2=squareform(squareform(h2)[:n,:n]);g2={a&frozenset(range(n))for a in g2 if len(a&frozenset(range(n)))>1}
 print(axis,np.corrcoef(h1,h2)[0,1],len(g1&g2),len(g1),abs(h1/h1.max()-h2/h2.max()).max())
s.close()
