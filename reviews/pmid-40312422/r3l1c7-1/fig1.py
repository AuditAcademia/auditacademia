"""Independent numerical checks of Shao et al., DOI 10.1038/s41467-025-59388-9.

python -I fig1.py SOURCE.xlsx ARTICLE.pdf
Requires numpy, scipy, openpyxl, PyMuPDF. No input files are modified.
The supplementary R check independently reproduces the published 1H tails.
"""
import argparse
from decimal import Decimal
import itertools
import math
import warnings

import fitz
import numpy as np
from openpyxl import load_workbook
from scipy import integrate, optimize, special, stats


def arr(sheet, cells):
    return np.array([[c.value for c in row] for row in sheet[cells]], dtype=float)


def range_tail(q, k, df, order):
    """Integrate the upper tail directly, without subtracting a CDF from 1.

    R is the range of k independent N(0,1) draws. S^2 is independent
    chi-square(df)/df. P(R/S >= q) = E[F_chi2(df*(R/q)^2)].
    At range r, the joint density of the extremes a and a+r is
    k*(k-1)*phi(a)*phi(a+r)*(Phi(a+r)-Phi(a))^(k-2).
    Integrate at x=a+r/2, so phi(a)*phi(a+r)=exp(-x^2-r^2/4)/(2*pi).
    Gauss-Hermite integrates over x, adaptive quadrature over r.
    """
    x, w = special.roots_hermite(order)

    def density(r):
        span = special.ndtr(x + r/2) - special.ndtr(x - r/2)
        f = k * (k-1) * np.exp(-r*r/4) * np.dot(w, span**(k-2)) / (2*np.pi)
        return f * special.gammainc(df/2, (df/2)*(r/q)**2)

    return integrate.quad(density, 0, np.inf, epsabs=1e-18, epsrel=2e-12)[0]


def rm(y):
    n, k = y.shape
    df = (n-1)*(k-1)
    e = y - y.mean(0) - y.mean(1)[:, None] + y.mean()
    q = np.abs(y[:, 1:].mean(0)-y[:, 0].mean()) / np.sqrt(np.sum(e*e)/(df*n))
    return q, stats.studentized_range.sf(q, k, df)


def contrasts(book):
    print('Fig 1F and H. Assume within-row pairing. Means start with unstimulated.')
    print('Contrasts are stimulated control minus each treated mean in sheet order.')
    for group, cells, printed in [
        ('F4', 'A6:E8', [.3265, .0059, .0001]),
        ('F8', 'A13:E15', [.7546, .0387, .0024]),
        ('H4', 'B6:F10', [.0094, 4.033e-5, 5.666e-5]),
        ('H8', 'I6:M10', [.4745, 9.574e-4, 3.519e-9]),
    ]:
        y = arr(book['Fig-1'+group[0]], cells)
        n, k = y.shape
        dif = y[:, 1, None] - y[:, 2:]
        loo = np.array([np.delete(dif, j, 0).mean(0) for j in range(n)])
        print(group, cells, 'n', n, 'means', y.mean(0))
        print('mean differences', dif.mean(0), 'one omitted', loo.min(0), 'to', loo.max(0))
        print('printed P', printed)
        if group.startswith('F'):
            q, p = rm(y[:, 1:])
            assert np.allclose(p, printed, atol=5e-5, rtol=0)
            print('4 levels excluding unstimulated, pooled repeated-measures Tukey df 6', p)
            continue
        print('q, raw paired P, SciPy Tukey P, direct Tukey P, direct / printed')
        for d, ref in zip(dif.T, printed):
            t = abs(d.mean()) / stats.sem(d)
            q = math.sqrt(2)*t
            simple = 2*stats.t.sf(t, n-1)
            stp = stats.studentized_range.sf(q, k, n-1)
            p = range_tail(q, k, n-1, 128)
            assert math.isclose(p, range_tail(q, k, n-1, 64), rel_tol=5e-11)
            assert math.isclose(p, stp, rel_tol=2e-8)
            # The range dominates the distance of any single pair.
            assert simple <= p <= math.comb(k, 2)*simple
            print(' '.join(f'{v:.10g}' for v in (q, simple, stp, p, p/ref)))
        if group == 'H8':
            d = dif[:, -1]
            print('CD8 last pair differences', d)
            assert (d > 0).all()
            print('All-positive differences, exact two-sided sign test P', 2.0**(1-n))
            choices = np.array(list(itertools.permutations(y[:, -1])))
            raw = stats.ttest_rel(y[:, 1], choices, axis=1).pvalue
            print('Minimum raw paired t P over all 120 row matchings', raw.min())


def sums(book):
    print('Fig 1J. Sum the eight displayed divisions within each replicate.')
    sheet = book['Fig-1J']
    for cells in ['C4:N11', 'Q4:AB11']:
        y = arr(sheet, cells)
        totals = y.sum(0)
        print(cells, 'totals', totals)
        print('Columns necessarily over 100 under nearest rounding to stored precision')
        for col in zip(*sheet[cells]):
            values = [Decimal(str(c.value)) for c in col]
            # Zero cannot reduce a total, even when its trailing zeros were lost.
            low = sum(max(Decimal(0), v - Decimal(10)**v.as_tuple().exponent/2)
                      for v in values)
            if low > 100:
                print(col[0].column_letter, 'total', sum(values), 'minimum', low)
        later = y[4:].sum(0)
        print('Mean % division 4+ before', later.reshape(4, 3).mean(1))
        print('Sensitivity, rescale each column to 100', (100*later/totals).reshape(4, 3).mean(1))


def bezier(points, u):
    pts = np.asarray(points)
    while len(pts) > 1:
        pts = (1-u)*pts[:-1] + u*pts[1:]
    return pts[0]


def curves(book, pdf):
    # Page 3, the orange paths in Fig 1A and B. Axis constants are the
    # coordinates in PDF points of the x=1, x=1000 and y=50 tick marks,
    # checked in the supplied PDF. The fitted 50% crossing and fitted
    # halfway response between unconstrained extrema need not coincide.
    with fitz.open(pdf) as doc:
        draw = doc[2].get_drawings()
    sheet = book['Fig-1A+B']
    print('Tigecycline. Graph 50% crossings and sensitivity refits, micromolar.')
    for label, cells, x1, x1000 in [
        ('A PBMC', 'C6:G14', 134.251, 191.607),
        ('A Jurkat', 'C18:E26', 239.759, 297.115),
        ('B PBMC', 'U30:Z37', 399.972, 457.328),
    ]:
        y50 = 94.159
        for tick in [x1, x1000]:
            assert any(abs(t['rect'].x0-tick)<.01 and abs(t['rect'].y0-120.23)<.01
                       and t['rect'].width<.01 for t in draw)
        assert any(abs(t['rect'].x1 - (x1-(x1000-x1)/3))<.01
                   and abs(t['rect'].y0-y50)<.01 for t in draw)
        path, = [z for z in draw if z['color'] and
                 np.allclose(z['color'], (.953, .569, 0), atol=.002)
                 and z['rect'].width > 50 and abs(z['rect'].x0-x1+18)<2
                 and z['rect'].y0<y50<z['rect'].y1]
        pts, = [item[1:] for item in path['items'] if item[1].y < y50 <= item[-1].y]
        t = optimize.brentq(lambda t: bezier(pts, t)[1] - y50, 0, 1)
        x = bezier(pts, t)[0]
        crossing = 10**(3*(x-x1)/(x1000-x1))
        y = arr(sheet, cells)
        dose = np.array([sheet.cell(r[0].row, 2).value for r in sheet[cells]])
        m = y.mean(1)
        # Sensitivity only. Fixed top 100 and bottom 0, free slope, equal weight.
        def fit(d, c, h):
            return 100/(1+(d/c)**h)
        est, _ = optimize.curve_fit(fit, dose, m, p0=(5., 1.), bounds=(0, np.inf))
        where = np.nonzero((m[:-1] > 50) & (m[1:] < 50))[0]
        assert len(where)==1
        j = where[0]
        print(label, cells, 'n', y.shape[1], 'graph %.3f anchored %.3f' % (crossing, est[0]))
        print('Bracket x', dose[j:j+2], 'mean %', m[j:j+2])
        print('At 3.703704', m[np.isclose(dose, 3.703704)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('xlsx')
    parser.add_argument('pdf')
    args = parser.parse_args()
    np.set_printoptions(precision=9, linewidth=120)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='wmf image format is not supported.*')
        wb = load_workbook(args.xlsx, data_only=True)
    contrasts(wb)
    sums(wb)
    curves(wb, args.pdf)
