"""Usage: python -W ignore run.py <folder with the files listed in claim.json> > output.txt"""
import hashlib, re, sys
from pathlib import Path
import numpy as np, openpyxl, pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from PIL import Image
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats

P = Path(sys.argv[1]); B = '12885_2019_5571_'
SHA = {B+'MOESM1_ESM.xlsx': '6ae2fb53', B+'MOESM2_ESM.xlsx': '24a7bd10', B+'MOESM3_ESM.xlsx': '8487ccd6',
       B+'MOESM5_ESM.txt': '7760f707', B+'Fig2_HTML.jpg': 'e8996069', B+'Fig5_HTML.jpg': '145afcab'}
for f, h in SHA.items():
    assert hashlib.sha256((P/f).read_bytes()).hexdigest().startswith(h), f
head = lambda s: print('\n==', s)
col = lambda s: openpyxl.utils.column_index_from_string(s) - 1
num = lambda v: float(v) if re.fullmatch(r'[\d.]+', str(v)) else np.nan

def call(c):
    """+ detected (green), - not detected (red), n non-specific signal, a negative by the file's own legend (yellow), ? no reading."""
    if c.value == '-': return '?'
    return {'FF92D050': '+', 'FFFF0000': '-', 'FFFFFF00': 'n'}[c.fill.fgColor.rgb]

def rows(ws, start): return [r for r in ws.iter_rows(min_row=start) if re.fullmatch(r'[KPU]\d{3}T?', str(r[0].value))]
def take(r, calls, fu): return dict(c=''.join(call(r[col(k)]) for k in calls), fu=[num(r[col(k)].value) for k in fu])

# calls are in the order S. gallolyticus spp., subsp., F. nucleatum, B. fragilis; fu is months to adenoma, cancer, death
LAY = {1: [('M Q U Y', 'AZ BA BB', 'AE', 'AI AM AQ AU'), ('J N R V', 'AA AB AC'), ('I M Q U', 'Z AA AB')],
       2: [('L P T X', 'AX AY AZ', 'AC', 'AG AK AO AS'), ('I M Q U', 'Z AA AB'), ('H L P T', 'Y Z AA')]}
def load(n, start):
    out, wb = {}, openpyxl.load_workbook(P/f'{B}MOESM{n}_ESM.xlsx')
    for ws, lay in zip(wb.worksheets, LAY[n]):
        for r in rows(ws, start):
            out[r[0].value] = take(r, lay[0].split(), lay[1].split())
            if len(lay) > 2 and r[col(lay[2])].value: out[r[col(lay[2])].value] = take(r, lay[3].split(), lay[1].split())
    return out
F1, F2 = load(1, 9), load(2, 4)

head('1 Detections (File 1)')
grp = {'tumor': r'K\d+T', 'adjacent': r'K\d+R', 'adenoma': r'P', 'diverticular': r'U'}
for g, p in grp.items():
    s = [v['c'] for k, v in F1.items() if re.match(p, k)]
    print(f"{g}: n {len(s)}, F. nucleatum {sum(c[2]=='+' for c in s)}, B. fragilis {sum(c[3]=='+' for c in s)}, S. gallolyticus {sum('+' in c[:2] for c in s)}, subspecies not measured {sum(c[1]=='?' for c in s)}")
pair = [(F1[k]['c'], F1[k[:-1]+'R']['c']) for k in F1 if k[0] == 'K' and k[-1] == 'T' and k[:-1]+'R' in F1]
for i, g in ((2, 'F. nucleatum'), (3, 'B. fragilis')):
    a, b, c, e = (sum((t[i] == '+', n[i] == '+') == z for t, n in pair) for z in ((True, True), (True, False), (False, True), (False, False)))
    print(f'{len(pair)} pairs, {g}: both {a}, tumor only {b}, adjacent only {c}, neither {e}; exact McNemar P {stats.binomtest(b, b+c).pvalue:.4f}')

head('2 Five-year outcome, 99 cancer patients, by tumor F. nucleatum')
T = {k: v for k, v in F1.items() if re.fullmatch(r'K\d+T', k)}
d = pd.DataFrame([(k, int(v['c'][2] == '+'), *v['fu']) for k, v in T.items()], columns=['id', 'x', 'ad', 'cr', 'de'])
les = d[['ad', 'cr']].min(axis=1)
def cox(t, e, x):
    """Own Newton-Raphson Cox fit with Efron ties."""
    t, e, x = np.asarray(t, float), np.asarray(e, bool), np.asarray(x, float); b = 0.
    for _ in range(50):
        U = I = 0.
        for s in np.unique(t[e]):
            R, D = t >= s, (t == s) & e; w, wd = np.exp(b*x[R]), np.exp(b*x[D]); m = D.sum(); U += x[D].sum()
            for l in range(m):
                z = ((w*x[R]).sum() - l/m*(wd*x[D]).sum()) / (w.sum() - l/m*wd.sum()); U -= z; I += z - z*z
        b += U/I
        if abs(U/I) < 1e-10: return b, I**-.5
def fit(lab, tm, x=d.x, cens=60.):
    e = tm.notna(); t = tm.fillna(cens); b, s = cox(t, e, x); L = CoxPHFitter().fit(pd.DataFrame(dict(t=t, e=e, x=x)), 't', 'e')
    lr = logrank_test(t[x == 1], t[x == 0], e[x == 1], e[x == 0]).p_value
    print(f'{lab}: positive {e[x==1].sum()}/{(x==1).sum()}, negative {e[x==0].sum()}/{(x==0).sum()}; HR {np.exp(b):.3f} [{np.exp(b-1.96*s):.2f}, {np.exp(b+1.96*s):.2f}], ln HR {b:.6f}, SE {s:.6f}, log-rank P {lr:.3f}; lifelines HR {np.exp(L.params_["x"]):.3f}')
    return b, s
os_ = fit('death', d.de)
dfs = fit('new adenoma or cancer, deaths ignored (the definition that gives the end points of Figure 2b)', les)
fit('new adenoma or cancer, censored at death', les, cens=d.de.fillna(60))
fit('new adenoma, cancer or death', pd.concat([les, d.de], axis=1).min(axis=1))
for v in (1, 0):
    t = d.de[d.x == v]; print('alive,', 'positive' if v else 'negative', [(int(m), float(round(100*(1-(t <= m).mean()), 1))) for m in sorted(t.dropna().unique())])
loo = sorted((np.exp(cox(q.de.fillna(60), q.de.notna(), q.x)[0]), i) for i in d.id for q in [d[d.id != i]])
print(f'leaving out one patient at a time: HR from {loo[0][0]:.3f} (without {loo[0][1]}) to {loo[-1][0]:.3f} (without {loo[-1][1]})')
im = np.asarray(Image.open(P/f'{B}Fig2_HTML.jpg').convert('RGB')).astype(int)[60:120, 330]
y80, y0 = 96, 282   # gridlines at 80% and 0%
for g, m in (('positive', (im[:, 2] > 150) & (im[:, 0] < 110)), ('negative', (im[:, 0] > 150) & (im[:, 1] < 110))):
    print('Figure 2a line near month 60,', g, f'{80*(y0-(60+np.flatnonzero(m).mean()))/(y0-y80):.1f}%')
print('blank cells in the follow-up columns: K073T, new adenoma (read as none; it has a death at 7 months)')

head('3 Huangfu 2021, Figure 2, fixed-effect inverse variance')
OS = dict(Carvalho=(1.22190377, .56666349), Kunzmann=(.30133511, .20895092), Danish=(.458458, .68874618), Lee=(.3120042, .24269476), Mima=(.25586514, .10475193),
          Chen=(.52550842, .51422424), Sun=(.61371483, .45678529), Yamaoka=(.38335926, .47957915), Wei=(.68199271, .35193364))
B_ = dict(Carvalho=(1.10416759, .60791142), Mima=(.69445424, .23259936), Yan=(.56631507, .22308474))
C_ = dict(Danish=(.61581798, .68423434), Lee=(-.11274384, .98622414), Oh=(.44188758, .27310947), Yan=(.5923085, .20959878), Wei=(.5791616, .3089332))
def pool(lab, S):
    y, s = np.array(list(S.values())).T; w = s**-2; m = w@y/w.sum(); e = w.sum()**-.5; q = w@(y-m)**2
    print(f'{lab}: {np.exp(m):.3f} [{np.exp(m-1.96*e):.3f}, {np.exp(m+1.96*e):.3f}], P {2*stats.norm.sf(abs(m/e)):.1e}, Q {q:.2f} (P {stats.chi2.sf(q, len(S)-1):.2f})' + (f", Danish weight {100*S['Danish'][1]**-2/w.sum():.1f}%" if 'Danish' in S else ''))
pool('A, overall survival, as plotted', OS); pool('A, Danish entry replaced', OS | dict(Danish=os_)); pool('A, Danish entry left out', {k: v for k, v in OS.items() if k != 'Danish'})
pool('B, titled disease-free, as plotted', B_)
pool('C, titled cancer-specific, as plotted', C_); pool('C, Danish entry replaced', C_ | dict(Danish=dfs)); pool('C, Danish entry left out', {k: v for k, v in C_.items() if k != 'Danish'})
print(f'Danish entries as plotted: {np.exp(OS["Danish"][0]):.2f} and {np.exp(C_["Danish"][0]):.2f}; reciprocals of the rebuilt ones: {np.exp(-os_[0]):.2f} and {np.exp(-dfs[0]):.2f}')

head('4 Sequenced subset')
w3 = [[c.value for c in r] for r in openpyxl.load_workbook(P/f'{B}MOESM3_ESM.xlsx').active.iter_rows(min_row=2)]
meta = {r[0]: dict(s=r[1].replace('LIB-', ''), g=r[3], fu=[num(r[6]), num(r[7]), num(r[9])]) for r in w3}
print('samples in File 2:', len(F2), '; calls equal to File 1:', sum(F1[k]['c'] == v['c'] for k, v in F2.items()), '; follow-up equal to File 1:', sum(np.array_equal(F1[k]['fu'], v['fu'], equal_nan=True) for k, v in F2.items()))
s40 = {v['s']: v for v in meta.values() if 'tive' not in v['g']}
print('same 40 in File 3:', set(s40) == set(F2), '; follow-up differs:', [(k, v['fu'], F1[k]['fu']) for k, v in s40.items() if not np.array_equal(F1[k]['fu'], v['fu'], equal_nan=True)])
o = pd.read_csv(P/f'{B}MOESM5_ESM.txt', sep='\t'); tot = o[list(meta)].sum()
blank = {meta[k]['s']: int(tot[k]) for k in meta if meta[k]['g'] == 'Negative'}
S = [k for k in meta if meta[k]['s'] in s40]; out = [k for k in S if tot[k] < min(blank.values())]; keep = [k for k in S if k not in out]
print('negative controls', blank, '; below both:', {meta[k]['s']: int(tot[k]) for k in out})
print(f'kept {len(keep)}: reads {tot[keep].sum()}, mean {tot[keep].mean():.1f}, SD {tot[keep].std():.0f}, OTUs {(o[keep].sum(axis=1) > 0).sum()}')

head('5 Figure 5b against File 1')
fig = np.asarray(Image.open(P/f'{B}Fig5_HTML.jpg').convert('RGB')).astype(int); n = pos = 0
for p, a, b in ((r'U', 183, 333), (r'P', 341, 477), (r'K\d+T', 480, 630), (r'K\d+R', 636, 727)):
    L = sorted(meta[k]['s'] for k in keep if re.match(p, meta[k]['s'])); w = (b-a)/len(L)
    for i, k in enumerate(L):
        for y, j in ((443, 1), (467, 2), (490, 3)):
            q = fig[y-6:y+7, int(a+w*(i+.2)):int(a+w*(i+.8))].reshape(-1, 3); plus = ((q[:, 0] > 200) & (q[:, 1] < 90)).mean() > .4; n += 1; pos += plus
            if plus != (F1[k]['c'][j] == '+'): print('differs:', k, ['', 'S. gallolyticus', 'F. nucleatum', 'B. fragilis'][j], 'figure', '+' if plus else '-', '; File 1', F1[k]['c'][j], '; File 2', F2[k]['c'][j])
print('calls', n, 'positive in the figure', pos)

head('6 Tumor against adjacent tissue, genus counts, DESeq2 model in Python (pydeseq2), with and without a patient term')
g = o.assign(Genus=o.Genus.fillna('unassigned')).groupby('Genus')[keep].sum()
md = pd.DataFrame(dict(type=[meta[k]['g'].split()[0] for k in keep], pt=[meta[k]['s'][:4] for k in keep]), index=keep)
tn = [k for k in keep if md.type[k] in ('Tumor', 'Paired')]; both = [k for k in tn if (md.pt[tn] == md.pt[k]).sum() == 2]
for ix, des in ((tn, '~type'), (both, '~type'), (both, '~pt+type')):
    c = g[ix].T; c = c.loc[:, c.sum() > 0]
    dds = DeseqDataSet(counts=c, metadata=md.loc[ix], design=des, quiet=True, size_factors_fit_type='poscounts'); dds.deseq2()
    st = DeseqStats(dds, contrast=['type', 'Tumor', 'Paired'], quiet=True, cooks_filter=False, independent_filter=False); st.summary(); r = st.results_df
    print(f'{len(ix)} samples, {des}: genera {len(r)}, adjusted P < .01: {(r.padj < .01).sum()};', '; '.join(f"{q[3:]} log2 ratio {r.log2FoldChange[q]:.1f}, P {r.pvalue[q]:.3f}, adjusted {r.padj[q]:.2f}" for q in ('g__Streptococcus', 'g__Fusobacterium')))
