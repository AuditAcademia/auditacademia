"""python report.py SOURCE_DIR. Self-contained overlays, no remote assets or telemetry."""
from validation import *
import html
from scipy.stats import t
def htmltable(rows):
    return '<div class="of"><table>'+''.join('<tr>'+''.join('<'+tag+'>'+html.escape(str(v))+'</'+tag+'>' for v in row)+'</tr>' for j,row in enumerate(rows) for tag in [('th' if j==0 else 'td')])+'</table></div>'
def overlay(panel,page,box,title,desc,legend,extra=''):
    zoom=9
    pix=page.get_pixmap(matrix=fitz.Matrix(zoom,zoom),clip=fitz.Rect(*box))
    data=base64.b64encode(pix.tobytes('png')).decode()
    def glyph(i,x,y,h,clazz):
        px=x*zoom-pix.x;py=y*zoom-pix.y
        a=zoom*1.25
        shape=f'<circle cx="{px}" cy="{py}" r="{a}"/>'
        if h!=None:
            t=h*zoom
            shape+=f'<path d="M{px} {py-t}v{2*t} M{px-a} {py-t}h{2*a} M{px-a} {py+t}h{2*a}"/>'
        return f'<g class="{clazz} g{i}">{shape}</g>'
    elems=''.join(glyph(*q,'listed') for q in markers[panel])
    if panel=='6n':
        for r in val[1:]:
            name,day=r[:2];i=names.index(name)
            X=next(g[-2] for g in graph[1:] if g[0]==panel and g[1]==name and g[2]==day)
            elems+=glyph(i,X,626.168-r[3]*84.388/2000,r[5]*84.388/2000,'candidate')
    sel='<label>Series <select onchange="filterplot(this)"><option value="">All</option>'+''.join(f'<option value="g{i}">{n}</option>' for i,n in enumerate(legend))+'</select></label>'
    add='<label><input type="checkbox" onchange="mode(this)"> Mean-only model</label>' if panel=='6n' else ''
    return f'''<article id="p{panel}"><div class="top">FIGURE {panel}</div><h2>{title}</h2><p>{desc}</p>
<div class="controls">{sel}<label><input type="checkbox" checked onchange="this.closest('article').classList.toggle('plain',!this.checked)"> Workbook overlay</label>{add}</div>
<svg role="img" aria-label="Published plot with independently recalculated markers for {panel}" viewBox="0 0 {pix.width} {pix.height}"><image width="{pix.width}" height="{pix.height}" href="data:image/png;base64,{data}"/>{elems}</svg>
<small>Original PDF in the background. <b>Magenta rings</b> mark workbook values. {extra}</small></article>'''
page="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Do the published graphs match the workbook? • Koppula et al.</title>
<style>
*{box-sizing:border-box}body{background:#f3f5f4;color:#172f3a;font:17px/1.55 system-ui;margin:0}main{max-width:925px;margin:0 auto;padding:30px 16px 65px}
h1,h2{font-family:Georgia,serif;line-height:1.12;margin:.3em 0 .55em}h1{font-size:clamp(33px,5vw,53px);letter-spacing:-1px}h2{font-size:clamp(25px,4vw,33px)}
header,article,section{margin-bottom:22px;padding:clamp(17px,4vw,34px);background:white;border:1px solid #d7dedb;border-radius:12px}
header{background:#112d38;color:white}header p{color:#d7e5ea}header .top{color:#8de4da}
.top{font-weight:800;letter-spacing:.1em;color:#126965;font-size:13px}
a{color:#076b65}header a{color:#b8efe6}p{margin:.75em 0 1em}.controls{display:flex;gap:12px 20px;background:#eef4f4;padding:10px 13px;flex-wrap:wrap;align-items:center;font-size:15px;border-radius:8px}
select{padding:6px;border:1px solid #c1d0cb;border-radius:4px;font-size:15px}input{accent-color:#106964}label{cursor:pointer}svg{display:block;margin:12px auto;max-width:100%;max-height:510px}
.listed,.candidate{stroke:#be0076;stroke-width:2.5;fill:none}.candidate{stroke:#007a79;display:none}.model .candidate{display:inline}.plain .listed{display:none}
small{display:block;color:#425566}small b{color:#ab0064}.of{overflow:auto}table{width:100%;border-collapse:collapse;font-size:15px;font-variant-numeric:tabular-nums}td,th{text-align:right;border-bottom:1px solid #dae5de;padding:9px 10px;white-space:nowrap}th{color:#235a59;background:#eef5f3}td:first-child,th:first-child{text-align:left}footer{color:#405861;font-size:14px}strong{font-weight:720}.key{border-left:4px solid #159083;background:#edf7f5;padding:12px 17px}li{margin:.45em 0}
</style>
<script>function filterplot(e){for(let g of e.closest('article').querySelectorAll('g'))g.style.visibility=(!e.value||g.classList.contains(e.value))?'visible':'hidden'}function mode(e){e.closest('article').classList.toggle('model',e.checked)}</script>
<main><header><div class="top">AUDIT ACADEMIA &nbsp; / &nbsp; LOCAL REVIEW &nbsp; / &nbsp; KOPPULA ET AL. 2022</div>
<h1>Two tumor curves match the workbook. Two need an explanation.</h1>
<p>The differences are specific. The control and combined-treatment curves agree closely with the listed measurements. The drug-only and radiation-only curves have different averages and spreads. The treatment comparison still points in the same direction.</p>
<a href="#p6n">Tumors</a> &nbsp; <a href="#pS2c">Cell viability</a> &nbsp; <a href="#p3l">Cell death</a> &nbsp; <a href="#pS7j">Body weight</a> &nbsp; <a href="#scope">Methods</a></header>"""
page+=overlay('6n',paper[10],(65,529,204,651),'What would explain the two mismatches?',
'Choose 4-CBA or RT to inspect the single treatments. The vertical lines span one sample standard deviation (SD) above and below each mean. The last point is day 42. Turn on the mean-only model to see an alternative reconstruction in teal.',names,
'Teal indicates a hypothetical extra series in each single-treatment arm over days 29–42. Only the means were used to fit those series.')
page+='<section><div class="top">DAY 42 &nbsp; / &nbsp; VOLUME IN mm³</div><h2>The difference is largest for the drug alone</h2>'
page+=htmltable([['Arm','Count','Listed mean ± SD','Graph mean ± SD','Mean-only fit ± SD']]+[[r[1],r[3],f'{r[4]:.1f} ± {r[5]:.1f}',f'{r[7]:.1f} ± {r[8]:.1f}',next((f'{t[3]:.1f} ± {t[5]:.1f}' for t in val[1:] if t[0]==r[1] and t[1]==42),'—')] for r in graph[1:] if r[0]=='6n' and r[2]==42])
page+="""
<p>The workbook covers 10 dates from day 15. It has no values for the three earlier plotted dates. Among readable mean and SD pairs, 18 of 18 in the two six-column arms agree within 2 mm³ on both measures. Zero of 18 in the two five-column arms do. Standard errors fit worse on average in every arm.</p>
<p>Using the listed day-42 values and the caption’s two-sided unpaired t test, control versus 4-CBA gives P = 0.0000277, control versus RT gives 0.00000372 and RT versus combined treatment gives 0.0000000185. All three clear the printed threshold of 0.0001. The brackets do not specify the exact test date. Repeated measurements with uncertain origins limit how much weight to give these P values.</p>
<h2>Can the means predict the error bars?</h2>
<p>Across the last five intervals, 45 of 50 recorded single-treatment changes use one of five multipliers, rounded to six decimals. The possible factors are 1.039, 1.139, 1.239, 1.339 and 1.439. I tested all 3,125 five-step sequences in each arm. For each sequence, I fit one starting volume for a hypothetical sixth column to the six plotted means by least squares.</p>
"""
page+=htmltable([['Arm','29→30','30→33','33→36','36→39','39→42','Largest SD error']]+[[name,*next(r[10].split(',') for r in val[1:] if r[0]==name),f"{max(abs(r[7]) for r in val[1:] if r[0]==name):.2f} mm³"] for name in names[1:3]])
page+="""
<p class="key">All 12 SDs predicted from those fits fall within 1.76 mm³ of the PDF. The SDs were kept out of this fit. The reviewer had seen the graph before choosing the test, so this is exploratory. It is possible to reconstruct these summary values in more than one way.</p>
<p>A second test allowed both the means and SDs to guide the fit. At tolerances of 1, 1.3, 1.5, 2 and 3 mm³, exactly one sequence per arm fits among the 3,125. None fits at 0.5. At 5 mm³ the RT arm has four solutions. A different five-value export that changes one observation on each date cannot explain every discrepancy within 2 mm³. There are many other possible exports. A fitted series cannot identify a mouse, prove an exclusion, or recover a raw measurement.</p>
</section>"""
page+=overlay('S2c',supp[3],(289,60,433,195),'The plotted dots follow the scaled readings',
'For each group, set its lowest mean to 0 and its highest to 100. All 17 separately readable dots then agree within 0.084 percentage points. Scaling each column first fits about as well. Dividing by the zero-dose mean alone misses by up to 3.42 points. The 80,000 nM blue point is not separately readable.',['EV','KEAP1 OE'],
'The magenta bars apply the group scale to the triplicates. The PDF has no separately measurable bars or P value for this panel. The smooth fitted lines are separate from the markers.')
page+='<section><h2>Why the scale matters</h2><p>All three columns within each condition can follow a common dose curve after allowing half a unit in the last reported decimal of the treated readings. That fits normalization or a shared calculation. The plot alone cannot establish independent wells. For example, the 5,000 nM comparison gives P ≈ 0.00000617 on group-scaled triplicates under an unpaired t test. This is an illustrative calculation. The scale depends on other doses and the independence of the triplicates is unresolved.</p></section>'
page+=overlay('3l',paper[5],(231,460,537,573),'Six cell-death readings differ by exactly 10.78 points',
'The sheet calls this block Fig.3j. Its treatments and labels correspond to the cell-death graph in published Figure 3l. The last two sets of three dots per drug show cells with extra FSP1. All 12 markers agree within 0.12 percentage points of the table.',['sg3 with FSP1','sg4 with FSP1'],
'The y axis is embedded in a bitmap. I read the centers of the overlaid vector markers against its 0 and 80 ticks. Horizontal jitter is retained.')
page+='<section>'+htmltable([['Source column','RSL3 (%)','ML162 (%)','Gap (points)']]+[[r[1],f'{r[2]:.2f}',f'{r[3]:.2f}',f'{r[4]:.2f}'] for r in rr[1:]])+"""
<p>For each set of three, adding a constant preserves its spread. These two drug series need their original flow cytometry files and analysis history before being counted as independent support. Keeping RSL3 alone, cell death is still 15.06 and 16.25 percentage points lower in the two groups with added FSP1. The arithmetic cannot tell which series came first.</p></section>"""
page+=overlay('S7j',supp[10],(167,406,304,544),'The body weights match in all four groups',
'All 32 means are within 0.041 g of the workbook. All 22 readable SDs agree within 0.020 g. Figure 6p and Supplementary Figures 7e and 7g are tissue images. The corresponding scores count microscope fields. They do not identify individual mice.',names,'The source lists no animal IDs linking volumes to weights.')
page+='<section><h2>Does the mass follow the volume?</h2><p>Each group’s total weight divided by total final volume is independent of how the rows are paired. For individual ratios I tested every possible within-arm pairing. The rank correlation below assumes the workbook order is preserved.</p>'
page+=htmltable([['Arm','Pairings','Rank correlation','Total g / total mL','Lowest possible CV']]+[[r[0],r[4],f'{r[2]:.2f}',f'{r[10]:.3f}',f'{r[7]*100:.1f}%'] for r in perm[1:]])
page+="""<p>Even the lowest possible relative spread (CV) is above zero. No pairing gives a constant weight-to-volume ratio. These are ratios of excised mass to a caliper estimate at the last visit. Timing, geometry, trimming and row order could affect them. They cannot establish tissue density or fabrication.</p>
<p>Mean excised tumor weights were 0.571, 0.390, 0.362 and 0.181 g in the order above. Adding 4-CBA reduced average weight by about 0.181 g both with and without radiation. The absolute interaction is −0.00035 g (95% interval −0.166 to +0.165 g, common-variance model). Other scales ask different questions. The weights still favor combination treatment over radiation alone. The printed pairwise probabilities in 6o fit a pooled four-group error term with six-comparison adjustment better than separate t tests.</p></section>"""
page+=overlay('S5a',supp[8],(15,65,200,224),'The graph includes a fifth series',
'For seven of twelve reported columns, day 4 divided by day 3 rounds to 2.585315. The PDF shows a green FSP1 sg2 series. The matching worksheet block supplies four groups and lacks that triplet. The displayed y coordinates are approximate.',['sgCtrl','KEAP1 sg3','FSP1 sg1','FSP1 sg2 (no block)','FSP1 sg3'],'The absence of a group here does not say why it was omitted.')
page+="""<section id="scope"><div class="top">VERIFICATION &nbsp; / &nbsp; SCOPE</div><h2>What the files establish</h2>
<ul><li>In Figure 1f all 12 entries at 25,000 match the 6,250 readings times 0.5. All 12 at 100,000 match those same 6,250 readings times 0.447. Both use four-place half-up rounding. These relationships were found after inspecting the table.</li>
<li>In Figure 6n all 220 volumes round-trip through at most five decimal places. The raw XML sometimes has long decimal tails. None of the first 22 transitions fit literal 1.4167 within rounding. Fifteen fit 17/12 and seven fit 167/118. Eleven next transitions fit 1.69932 and none fit literal 1.6993. The file cannot disclose the original formula.</li>
<li>The 15 sheets contain 5,021 numeric values. The XML contains no formula elements or calculation chain and no hidden sheets, rows or columns. Workbook creation and last-save dates are 30 January and 17 March 2022 UTC, between receipt on 27 September 2021 and acceptance on 6 April 2022. The metadata describe the export and cannot reconstruct editing order or assign responsibility.</li>
<li>For one pair of dimensions on a 0.1 mm grid up to 20 mm, the stated volume equation matches 248 of 255 values in 6j and 0 of 220 in 6n within 0.00000501 mm³. On a 0.01 mm grid the counts are 249 and 12. The paper gives no resolution. Other precision, averaging or processing can break this test.</li>
<li>I also screened 16 source books from four related studies, totaling 45 sheets and 31,752 numeric cells. Among 46,848 horizontal or vertical positive neighbor pairs, none matched the five late factors to six decimals or the +10.78 step within 0.0000001. The comparison mixes different measurements and includes dose axes. It gives no probability of misconduct.</li>
<li>Yan et al. Figure 4i has six triplets identical within each triplet at the reported precision, in C98:F100 and C101:D103. The tested comparison uses E101:F103. Its unpaired P is 0.00176 versus 0.0017 shown. The repeated low values are outside that comparison. Rounding or a measurement floor should be checked.</li></ul>
<h2>Records that would settle this</h2><p>Request the graph project with source tables, inclusion history, dated caliper dimensions and weighing logs with shared anonymous animal IDs. For the cell experiments request the original instrument exports, plate layouts, normalization and background subtraction rules, and the missing sg2 values. A different export or shared processing is possible. Neither the files nor their metadata establish intent.</p>
<p>Distances come from PDF coordinates, with 72 points per inch. At 300 dpi the largest end-cap discrepancy in the two matching 6n groups is 0.31 pixels. The corresponding maximum in the other groups is 13.67 pixels. Pixel counts depend on rendering resolution. The optional overlays are aligned to the published axes.</p></section>
<footer>Local analysis • AI-assisted, subject to error. No allegation of misconduct. Figure excerpts from <a href="https://doi.org/10.1038/s41467-022-29905-1">Koppula et al., Nature Communications 13, 2206 (2022)</a> and its supplement, <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. Cropped with added overlays. Related studies by <a href="https://doi.org/10.1038/s41467-021-21841-w">Zhang et al.</a>, <a href="https://doi.org/10.1038/s41586-021-03539-7">Mao et al.</a>, <a href="https://doi.org/10.1038/s41467-023-39401-9">Yan et al.</a> and <a href="https://doi.org/10.1038/s41467-023-44412-7">Lee et al.</a> The calculations and sensitivity tests are the reviewer’s.</footer></main></html>"""
(out/'Koppula-checks.html').write_text(page,encoding='utf8')
