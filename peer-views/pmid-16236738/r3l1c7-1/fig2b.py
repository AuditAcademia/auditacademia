"""Independent read of Figure 2B (p. 1679 = PDF page 7) in rom05/article.pdf.
Does not reuse audit.py. Finds text-label positions and the vector step paths,
calibrates the y axis from the printed tick labels, and the x axis from the
printed year labels under panel B, then reads each path at year 4."""
import fitz, json, sys
d = fitz.open('rom05/article.pdf')
p = d[6]
# Render the whole page for visual inspection
p.get_pixmap(dpi=200).save('page7.png')
words = p.get_text('words')  # x0,y0,x1,y1,word,...
def find(w):
    return [(round(a,1),round(b,1),round(c,1),round(e,1)) for a,b,c,e,t,*_ in words if t == w]
out = {}
for w in ['Overall', 'Trastuzumab', 'Control', '91.4%', '86.6%', '94.3%', '91.7%', '100', '50', '4', '5', '3', '(62', '(92']:
    out[w] = find(w)
print(json.dumps(out, indent=1))
# Panel B region: locate the "Overall" y-axis title to get panel bounds
ov = find('Overall')[0]
# Collect all drawing paths, report polylines with many segments (KM steps)
paths = []
for q in p.get_drawings():
    segs = [it for it in q['items'] if it[0] == 'l']
    if len(segs) > 20:
        r = q['rect']
        paths.append(dict(rect=[round(r.x0,1),round(r.y0,1),round(r.x1,1),round(r.y1,1)], n=len(segs),
                          width=q.get('width'), color=q.get('color'), dashes=q.get('dashes')))
print(json.dumps(paths, indent=1))
