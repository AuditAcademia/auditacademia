"""Offline checks of the two Palmer et al. supplementary workbooks, Python 3.10+."""
import csv
from hashlib import sha256
import io
from math import e, exp, log, pi, sqrt, fsum
from pathlib import Path
from statistics import mean, median, correlation
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def read(path):
    b = Path(path).read_bytes()
    print(Path(path).name, sha256(b).hexdigest(), file=sys.stderr)
    return b


def sheets(path, count):
    # Read cached values only. No spreadsheet application or macros.
    with ZipFile(io.BytesIO(read(path))) as book:
        strings = [''.join(t.text or '' for t in s.iterfind('.//{*}t'))
                   for s in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        for i in range(1, count+1):
            root = ET.fromstring(book.read(f'xl/worksheets/sheet{i}.xml'))
            rows = {}
            for row in root.findall('.//{*}sheetData/{*}row'):
                num = int(row.get('r'))
                v = {}
                for c in row.findall('{*}c'):
                    x, typ = c.findtext('{*}v'), c.get('t', 'n')
                    if x and typ in ('n', 's'):
                        label = c.get('r').rstrip('0123456789')
                        v[label] = strings[int(x)] if typ == 's' else float(x)
                if v:
                    rows[num] = v
            yield rows


def rss(aic, n, k):
    # k counts regression parameters. AIC also charges one for noise variance.
    return n * exp((aic-2*(k+1))/n - 1) / (2*pi)


def table(cancers, excluded):
    for j in range(2, 103):
        a = cancers[j]
        n0 = (a['G']-a['L']) / log((1-a['H'])/(1-a['M']))
        n = round(n0)
        ages = [t for t in range(16, 84) if t not in excluded[j]]
        assert abs(n-n0) < 1e-6 and len(ages) == n
        residual = rss(a['C'], n, 1)
        total = rss(a['L'], n, 2)/(1-a['M'])
        assert abs(total - rss(a['G'], n, 2)/(1-a['H'])) < 1e-6
        score = 1-residual/total
        # Recover mean log rate from the fitted PLM intercept and slope.
        # Cross-check it against the fixed-slope IM-I intercept.
        x = list(map(log, ages))
        avg = a['K'] + a['J']*mean(x)
        assert abs(avg-log(a['B'])-.044*mean(ages)) < 1e-5
        def mixed(factor):
            den = fsum((u-avg-log(factor))**2 for u in x)
            return 1-residual/den
        yield dict(row=j, site=a['A'], n=n, reported=a['D'], age_in_denominator=mixed(1),
                   standard=score, mixed_per_million=mixed(10), IM_II=a['H'], PLM=a['M'],
                   log_RSS=residual, log_TSS=total, mean_log_rate=avg,
                   mixed_denominator=residual/(1-mixed(1)), mean_log_age=mean(x))


def report(cancers, infections, rows):
    a = rows[15]
    print('Colon and rectum', {k:round(v, 9) if isinstance(v, float) else v for k,v in a.items()})
    print('Age formula max absolute discrepancy', format(max(abs(x['reported']-x['age_in_denominator'])
                                                              for x in rows), '.3g'))
    print('Standard formula min absolute discrepancy', round(min(abs(x['reported']-x['standard'])
                                                                 for x in rows), 7))
    for key in ('reported', 'standard', 'mixed_per_million', 'IM_II', 'PLM'):
        v = [x[key] for x in rows]
        print(key, 'above .95', sum(z > .95 for z in v), 'above .90', sum(z > .90 for z in v),
              'median', round(median(v), 7))
    print('Overlap and IM-II wins', sum(min(x['IM_II'],x['PLM']) > .95 for x in rows),
          sum(x['IM_II'] > x['PLM'] for x in rows))
    print('Strictly above IM-II, deposited and rebuilt',
          *(sum(x[key] > x['IM_II'] for x in rows) for key in ('reported','standard')))
    print('Above .95 after rebuilding', [x['row'] for x in rows if x['standard'] > .95])
    data = [cancers[j] for j in range(2,103)]
    paired = [x for x in data if all(isinstance(x.get(k),float) for k in ('P','Q'))]
    print('Male alpha > female alpha', sum(x['Q'] > x['P'] for x in paired), 'of', len(paired))
    pos = [x for x in data if x['F'] > 0]
    print('Defined pivots',len(pos),'median',round(median(x['I'] for x in pos),5),
          'median power all',round(median(x['J'] for x in data),5))
    for key, group in [('I',pos),('F',data),('F',[x for x in data if x['F'] > -400])]:
        print('Survival vs', key, len(group),
              round(correlation([x[key] for x in group],[x['O'] for x in group]),7))
    print('Omitted by B > -400', [x['A'] for x in data if x['F'] <= -400])
    print('Bacterial rows above .9',sum(infections[i]['H']>.9 for i in range(2,9)))
    print('Implied infectious sample sizes',
          [round((a['C']+2-a['G'])/log((1-a['D'])/(1-a['H'])),6)
           for j,a in infections.items() if j>1])


def tissue(rows):
    # Profile out the scale for L = c*s*d^n. Search a broad interval first.
    def fit(pts):
        def loss(n):
            m = [x['D']*(x['F']/5840)**n for x in pts]
            scale = fsum(a*x['B'] for a,x in zip(m,pts))/fsum(a*a for a in m)
            return fsum((x['B']-scale*a)**2 for a,x in zip(m,pts))
        center = min((k/100 for k in range(-400,801)), key=loss)
        lo,hi = center-.01,center+.01
        for _ in range(65):
            left,right = (2*lo+hi)/3,(lo+2*hi)/3
            if loss(left)<loss(right):
                hi = right
            else:
                lo = left
        u,v = zip(*[(log(x['F']),log(x['B']/x['D'])) for x in pts])
        mu = mean(u)
        slope = fsum((i-mu)*j for i,j in zip(u,v))/fsum((i-mu)**2 for i in u)
        return round((lo+hi)/2,6),round(slope,6)
    pts = [rows[i] for i in range(2,25) if rows[i]['F']>0]
    print('Tissue fits, levels and logs',len(pts),fit(pts))
    omit = [fit(pts[:i]+pts[i+1:])[0] for i in range(len(pts))]
    print('Omit one, level fit range',min(omit),max(omit),'without colorectal',omit[5])


if __name__ == '__main__':
    first, second = sys.argv[1:3]
    c, germs = sheets(first,2)
    assert c[1]['D']=='IM-I:R^2' and c[17]['A']=='Colon and Rectum'
    missing = read(Path(__file__).with_name('ages.csv')).decode().splitlines()
    masks = {int(a):set(map(int,b.split())) for a,b in list(csv.reader(missing))[1:]}
    result = list(table(c,masks))
    if '--csv' in sys.argv:
        w = csv.DictWriter(sys.stdout, fieldnames=list(result[0]),lineterminator='\n')
        w.writeheader()
        for row in result:
            w.writerow({k:round(v,10) if isinstance(v,float) else v for k,v in row.items()})
    else:
        report(c,germs,result)
        tissue(next(sheets(second,1)))
        print('Ref 15 ratio powers',round(log(114.2)/log(7.81),6),round(log(16.2)/log(3.23),6))
        print('SI matched pivot',round((e-1)/(.044*(e-2)),6),
              'normalized cubic difference',round(e*(3-e)/(6*(e-1)**2),8))
