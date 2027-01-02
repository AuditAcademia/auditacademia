"""Rebuild the results of Nuijten et al. (2016), PMID 26497820, from the deposited rows.

Usage: python analysis.py <folder holding the OSF files named in README.md>
Independent code. None of the authors' R was run.
"""
import hashlib, re, sys, unicodedata
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
FILES = {
 'data':  ('150211FullFile_AllStatcheckData_Automatic1Tail.csv', 'eb3b544a272450d3542d93a1b5bf8a1721520b86701ed2f2260e944240faf205'),
 'names': ('FullFile_AllStatcheckData_DeAnonymized.csv', 'e18c722bb74c718dd27b7a6a2bb0354560cddf58eeb2690f816f2e09c4f75452'),
 'valid': ('150702ComparePvaluesPLOSStatcheckOrderedCleaned.csv', '39a16ab31a0fdadbd91219270b021a26d7e34fc81847c3eac09e45858b2c52d1'),
 'downloads': ('141208sample_info_articlesdownloaded_formatted.csv', '48f1164efa7e3f87658b5db6c4cca658e556e435f6b2ea67a9d6f7de4426b4d8'),
 'p05': ('sample_articles_p05_checked.xlsx', '5de7b5529dc430b30cbefd54f318f6e5d7cc69d8536bd1611a200188632d6816'),
 'bonferroni': ('bonferroni.txt', '615da63e43e05d22974a1e9f67670e320bffe4614196202cc857dc8dae4cda03'),
 'huynh': ('huynh.txt', '5d1d0b87578712ff0b7b2e4e0bde1afa3eb1efe7c4f27a7d3f78d95701dd956c'),
 'greenhouse': ('greenhouse.txt', '07e0d37749c97a0a3352f5fe69569958dec3e625b63cf638548818c84f57e6af'),
 'tukey': ('tukey.txt', '209c8d9a2c2e83ee8800897d08cfafd62d776cf93d62e94238e7e1c12cf76b46'),
 'scheffe': ('scheffe.txt', 'ed5dc9a4aed803e8112d9bebc7b0d9e717fbd6eaa216d67ffb898f70549bd2f6'),
}
def path(k):
    name, sha = FILES[k]
    f = next(ROOT.rglob(name))
    assert hashlib.sha256(f.read_bytes()).hexdigest() == sha, name
    return f
def head(s): print('\n== ' + s)
def pct(a, b): return f'{a}/{b} = {100*a/b:.2f}%'

d = pd.read_csv(path('data'), sep=';', decimal=',', index_col=0, encoding='cp1252', encoding_errors='replace', low_memory=False)
d = d.rename(columns={'journals.jour.': 'J', 'years.y.': 'Y', 'Reported.P.Value': 'p', 'Reported.Comparison': 'pc', 'Test.Comparison': 'tc'})
E = d.Error.eq(True) | d.Error.eq('True'); G = d.DecisionError.eq(True) | d.DecisionError.eq('True')
d['E'], d['G'] = E, G
N = len(d)

def summary(x, label):
    a = x.groupby('Source').agg(n=('E', 'size'), e=('E', 'sum'), g=('G', 'sum'))
    print(f"{label}: results {len(x)}, articles {len(a)}; inconsistent {pct(x.E.sum(), len(x))}; gross {pct(x.G.sum(), len(x))}; "
          f"articles >=1 {pct((a.e>0).sum(), len(a))}; articles >=1 gross {pct((a.g>0).sum(), len(a))}; "
          f"mean per article {100*(a.e/a.n).mean():.2f}% / {100*(a.g/a.n).mean():.2f}%")

head('1 Headline'); summary(d, 'all rows as flagged')

head('2 p-values recomputed from the test statistic')
S, v, q = d.Statistic, d.Value.abs(), pd.Series(np.nan, index=d.index)
def twotail(stat, val, df1, df2):
    with np.errstate(all='ignore'):
        r = np.abs(val)
        return np.select([stat == 'F', stat == 't', stat == 'Z', stat == 'Chi2', stat == 'r'],
            [stats.f.sf(val, df1, df2), 2*stats.t.sf(r, df2), 2*stats.norm.sf(r), stats.chi2.sf(val, df1),
             2*stats.t.sf(r*np.sqrt(df2/(1-np.minimum(r, 1)**2)), df2)], np.nan)
q = pd.Series(twotail(S.values, d.Value.values, d.df1.values, d.df2.values), index=d.index)
ok = q.notna() & d.Computed.notna()
print('compared', ok.sum(), 'differ by more than 1e-6:', ((q-d.Computed).abs()[ok] > 1e-6).sum())

head('3 Flags rebuilt from the paper\'s stated rules and the printed string')
# decimals of the reported p and of the statistic, read from the printed result
tail = d.Raw.str.extract(r'(?i)p\s?[<>=]\s?(\d?\.\d+(?:e?-?\d*))\s*$')[0]
dec = tail.str.extract(r'\.(\d+)')[0].str.len()
st = d.Raw.str.extract(r'[<>=]\s*[^\d.]*([\d,]*\.?\d+)\s?,\s?(?:[^a-zA-Z]?ns|[pP])')[0].str.replace(',', '')
sdec = st.str.extract(r'\.(\d+)')[0].str.len().fillna(0)
half = 0.5*10.0**(-sdec)
lo = (v-half).clip(lower=0); hi = v+half
pmax = pd.Series(twotail(S.values, lo.values, d.df1.values, d.df2.values), index=d.index)
pmin = pd.Series(twotail(S.values, hi.values, d.df1.values, d.df2.values), index=d.index)
ns = d.pc.eq('ns'); c = d.pc.where(~ns, '>'); p = d.p.where(~ns, .05)
def consistent(pl, ph):
    f = 10.0**dec
    eq = (p >= np.round(pl*f)/f - 1e-9) & (p <= np.round(ph*f)/f + 1e-9)
    return np.select([c == '=', c == '<', c == '>'], [eq, p > pl, p < ph], False).astype(bool)
can1 = d.OneTailedInTxt.astype(bool) & ~(S.isin(['F', 'Chi2']) & (d.df1 > 1))
mine = ~(consistent(pmin, pmax) | (can1 & consistent(q/2, q/2)))
mine |= (p <= 0)
use = d.tc.eq('=') & q.notna() & (dec.notna() | ns) & d.Error.notna()
print('results with an exactly reported statistic that could be re-flagged:', use.sum())
print('agreement with the deposited flag:', pct((mine == E)[use].sum(), use.sum()),
      '; flagged mine', mine[use].sum(), 'theirs', E[use].sum())

head('4 p = .000')
z = d.p.eq(0) & d.pc.eq('=')
print('reported p = .000:', z.sum(), 'flagged:', (z & E).sum(), 'share of all inconsistencies:', pct((z & E).sum(), E.sum()))
x = d.copy(); x.loc[z & (q < .0005), 'E'] = False; x.loc[z & (q < .0005), 'G'] = False
summary(x, 'p = .000 accepted when computed p < .0005')

head('5 How often articles mention a correction')
norm = lambda s: re.sub(r'[^a-z0-9]+', '', unicodedata.normalize('NFKD', s).encode('ascii', 'ignore').decode().lower())
def listed(k):
    out = []
    for l in path(k).read_bytes().splitlines():
        l = l.decode('utf-8', 'replace'); _, j, y, n = l.split('/', 3)
        out.append((j, int(y), norm(re.sub(r'\.html?$', '', n))))
    return out
L = {k: listed(k) for k in ['bonferroni', 'huynh', 'greenhouse', 'tukey', 'scheffe']}
for k, l in L.items(): print(k, len(l), 'files =', f'{100*len(l)/30717:.1f}% of 30,717', pd.Series([j for j, _, _ in l]).value_counts().to_dict())
union = set().union(*L.values()); print('any of the five:', len(union), f'{100*len(union)/30717:.1f}%')
print('paper: Bonferroni 96 (0.3%), Huynh-Feldt 9 (0.03%)')

head('6 Headline without articles that mention a correction')
u = pd.read_csv(path('names'), sep=';', decimal=',', encoding='cp1252', encoding_errors='replace', low_memory=False)
assert (u.Raw.values == d.Raw.values).all() or (u.Value.values == d.Value.values).all()
def key(n, j, y):
    n = re.sub(r'^\d{4}_(DP|FP|JAP|JCCP|JEPG|JPSP|PS)_', '', n)
    if j == 'PLOS': n = re.sub(r'l$', '', n)      # '2013_0079314l' is '2013_0079314.html'
    return (j, y, norm(n))
art = pd.DataFrame({'Source': d.Source.values, 'n': u.Source.values, 'J': d.J.values, 'Y': d.Y.values}).drop_duplicates('Source')
art['k'] = [key(*t) for t in zip(art.n, art.J, art.Y)]
for nm, s in [('bonferroni', set(L['bonferroni'])), ('any of five', union)]:
    hit = art.k.isin(s); print(nm, 'matched NHST articles', hit.sum(), art[hit].J.value_counts().to_dict())
    w = d.Source.isin(art[hit].Source)
    summary(d[~w], f'  without {nm}'); summary(d[w], f'  only {nm}')

head('7 Reported against recomputed significance')
sig = (p <= .05) & c.isin(['<', '=']); non = (c.eq('>') & (p >= .05)) | (c.eq('=') & (p > .05)); amb = ~(sig | non)
cs = d.Computed <= .05
print('reported significant', pct(sig.sum(), N), '; computed significant', pct(cs.sum(), N), '; gap', sig.sum()-cs.sum(), f'= {100*(sig.sum()-cs.sum())/N:.2f} points')
print('reported nonsignificant', non.sum(), '; neither (p < a threshold above .05)', amb.sum())
a1 = sig & ~cs; 
print('reported sig, computed not:', a1.sum(), 'of which gross', (a1 & G).sum(), ', accepted as consistent', (a1 & ~E & d.Error.notna()).sum(),
      ', inconsistent but not gross', (a1 & E & ~G).sum(), ', no computed value', (a1 & d.Error.isna()).sum())
print('reported nonsig, computed sig:', (non & cs).sum(), 'of which gross', (non & cs & G).sum(), '; neither, computed sig:', (amb & cs).sum())
net = (sig & G).sum()-(non & G).sum()
print('net effect of gross inconsistencies:', net, f'= {100*net/N:.2f} points')

head('8 Gross inconsistencies by reported significance')
de = d.DecisionError.notna()
a, b, e, f = (sig & G).sum(), (sig & de).sum(), (non & G).sum(), (non & de).sum()
print('significant', pct(a, b), '; nonsignificant', pct(e, f), '; ratio', round(a/b/(e/f), 2))
print('share of gross inconsistencies that were reported significant:', pct(a, a+e), '; expected with equal rates', f'{100*b/(b+f):.1f}%')
one = (q/2 <= .05) & ~(S.isin(['F', 'Chi2']) & (d.df1 > 1)) & S.notna()
h = sig & G & one & np.select([c == '=', c == '<'], [np.abs(p-q/2) < .5*10.0**(-dec), q/2 < p], False).astype(bool)
print('significant gross results that are consistent if one-tailed:', h.sum(), 'of', a, '; in articles without a one-tailed keyword', (h & ~d.OneTailedInTxt.astype(bool)).sum())
print('rate if all of those were one-tailed tests:', pct(a-h.sum(), b), 'against', pct(e, f))
print('by journal:'); 
for j, g in d.groupby('J'):
    i = g.index; A, B, C, D = (sig & G)[i].sum(), (sig & de)[i].sum(), (non & G)[i].sum(), (non & de)[i].sum()
    print(f'  {j}: {100*A/B:.2f}% ({A}/{B}) vs {100*C/D:.2f}% ({C}/{D}); if one-tailed {100*(A-h[i].sum())/B:.2f}%')

head('9 Journals'); dl = pd.read_csv(path('downloads'), sep=';').set_index('year')
pa = d.groupby('Source').agg(J=('J', 'first'), Y=('Y', 'first'), n=('E', 'size'), e=('E', 'sum'), g=('G', 'sum'))
pa['pe'], pa['pg'], pa['ae'], pa['ag'] = 100*pa.e/pa.n, 100*pa.g/pa.n, 100*(pa.e > 0), 100*(pa.g > 0)
t = pa.groupby('J').agg(articles=('n', 'size'), results=('n', 'sum'), median=('n', 'median'), mean=('n', 'mean'), perc=('pe', 'mean'), gross=('pg', 'mean'), any=('ae', 'mean'), anygross=('ag', 'mean'))
t.insert(0, 'downloaded', dl.sum().astype(int)); print(t.round(2).to_string()); print('total downloaded', int(dl.sum().sum()))

head('10 Trends, slope per year and R2')
APA = ['DP', 'JCCP', 'JEPG', 'JPSP', 'JAP']
def fit(s): r = stats.linregress(s.index.astype(float), s.values); return f'b={r.slope:.3f} R2={r.rvalue**2:.2f}'
jy = pa.groupby(['J', 'Y']).agg(n=('n', 'mean'), pe=('pe', 'mean'), pg=('pg', 'mean'), ae=('ae', 'mean'), ag=('ag', 'mean'))
LAB = {'n': 'results per article', 'pe': 'inconsistency rate', 'pg': 'gross rate', 'ae': 'articles >=1', 'ag': 'articles >=1 gross'}
for m, lab in LAB.items():
    print(lab, '| APA, journals equal:', fit(jy.loc[APA][m].groupby('Y').mean()), '| APA, articles pooled:', fit(pa[pa.J.isin(APA)].groupby('Y')[m].mean()),
          '|', '; '.join(f'{j} {fit(jy.loc[j][m])}' for j in t.index))
yr = d.Y
rate = lambda m: (100*(m & G).groupby(yr).sum()/(m & de).groupby(yr).sum())
print('gross rate in significant results:', fit(rate(sig)), '; in nonsignificant results:', fit(rate(non)))
RS = rate(sig); RN = rate(non); print('sig first/last 5 years', RS[:5].mean().round(2), RS[-5:].mean().round(2), 'nonsig', RN[:5].mean().round(2), RN[-5:].mean().round(2))

head('11 Validity study'); w = pd.read_csv(path('valid'), sep=';', encoding='cp1252', encoding_errors='replace', low_memory=False)
B = lambda k: w[k].astype(str).str.upper().eq('TRUE'); H = lambda k: w[k].notna() & w[k].astype(str).str.upper().isin(['TRUE', 'FALSE'])
both = H('plosErrorLogical') & H('statErrorAutomatic1Tail')
zero = pd.to_numeric(w.statReportedP.astype(str).str.replace(',', '.'), errors='coerce').eq(0)
def table(m, a='plosErrorLogical', b='statErrorAutomatic1Tail'):
    yy, yn, ny, nn = [(m & x & y).sum() for x in (B(a), ~B(a)) for y in (B(b), ~B(b))]
    n = yy+yn+ny+nn; po = (yy+nn)/n; pe = ((yy+yn)*(yy+ny)+(ny+nn)*(yn+nn))/n**2
    return f'both {yy}, manual only {yn}, statcheck only {ny}, neither {nn}; kappa {(po-pe)/(1-pe):.2f}; sensitivity {pct(yy, yy+yn)}; flagged results confirmed {pct(yy, yy+ny)}'
print('extracted: manual', w.plosStatistic.notna().sum(), 'statcheck', w.statStatistic.notna().sum())
print('flags: manual', B('plosErrorLogical').sum(), 'statcheck', B('statErrorAutomatic1Tail').sum(), 'flagged with p = .000', (B('statErrorAutomatic1Tail') & zero).sum())
print('inconsistencies:', table(both)); print('without p = .000:', table(both & ~zero))
print('gross:', table(both, 'plosDecisionError', 'statDecisionErrorAutomatic1Tail'))

head('12 p = .05 interpretation sample'); g = pd.read_excel(path('p05'))['p05_interpreted_as_significant']
print('reported p = .05 in the data', (d.pc.eq('=') & d.p.eq(.05)).sum(), '; coded', g.notna().sum(), g.value_counts().to_dict(), f'{100*g.mean():.1f}%')

head('13 The authors\' 2017 re-estimate without correction articles (OSF gf9zx)')
u = u.rename(columns={'journals.jour.': 'J', 'years.y.': 'Y'})
u['E'], u['G'] = (u[k].astype(str).str.upper().eq('TRUE') for k in ('Error', 'DecisionError'))
summary(u, 'de-anonymized file, flags as stored')
print('rows whose inconsistency flag differs from the main file:', (u.E.values != d.E.values).sum(), '; gross:', (u.G.values != d.G.values).sum(),
      '; of these in articles with a one-tailed keyword', ((u.E.values != d.E.values) & d.OneTailedInTxt.astype(bool).values).sum())
raw = [l.decode('utf-8', 'replace') for k in L for l in path(k).read_bytes().splitlines()]
plos = [n for n, j in zip(art.n, art.J) if j == 'PLOS']; blob = '\n'.join(raw)
print('PLOS names in the data file:', len(plos), '; found as written in the lists:', sum(n in blob for n in plos), '; with the trailing l removed:', sum(re.sub('l$', '', n)+'.html' in blob for n in plos))
hit = art.k.isin(union) & (art.J != 'PLOS'); w = d.Source.isin(art[hit].Source).values
print('matched outside PLOS:', hit.sum(), '(their script: 2,396)')
summary(u[~w], 'de-anonymized flags, without them (their script: 7127 = 49.84%, 2053 = 14.36%)')
summary(d[~w], 'main-file flags, without them')
