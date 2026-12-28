"""Numerical checks of Shao et al., doi:10.1038/s41467-025-59388-9, MOESM4.
Usage: python supplement.py path/to/MOESM4.xlsx
       python supplement.py path/to/MOESM4.xlsx --r | Rscript --vanilla -
Requirements: Python 3.10+, openpyxl, numpy, scipy >= 1.9. Optional R stats.
Only reads the supplied file. All calculations use the stored numeric cells.
The panel transcriptions are from Supplementary Information pp. 2-5.
"""
import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import openpyxl
from scipy import stats
from scipy.optimize import least_squares
from scipy.special import expit, gammainc, ndtr, roots_legendre


def vec(x):
    return " ".join(f"{v:.6f}" for v in np.ravel(x))


def read_block(book, sheet, coords):
    return np.array([[np.nan if c.value is None or c.value == "n/a" else c.value
                      for c in row] for row in book[sheet][coords]], dtype=float)


def tail(q, k, df, order=96):
    """P(Q>q) by quadrature, independent of the studentized_range implementation."""
    # Min=m-h, max=m+h of k independent standard normals. Jacobian=2.
    # Map Legendre nodes to m in [-10,10] and h in [0,10].
    x, w = roots_legendre(order)
    m, h = 10*x[:, None], 5*(x[None, :]+1)
    mass = 50*w[:, None]*w[None, :]*np.exp(-m*m-h*h)/np.pi
    density = k*(k-1)*mass*(ndtr(m+h)-ndtr(m-h))**(k-2)
    assert abs(density.sum()-1) < 1e-11
    # Q=2*h/sqrt(U/df), with U an independent chi-square(df).
    return (density*gammainc(df/2, df/2*(2*h/q)**2)).sum()


def paired(name, difference, k, printed, r_lines, factor=1.):
    """A reconstruction using separate paired errors, not a claim about software."""
    d = difference[np.isfinite(difference)]
    df = len(d)-1
    t, raw = stats.ttest_1samp(d, 0.)
    q = abs(t)*np.sqrt(2)*factor
    p = stats.studentized_range.sf(q, k, df)
    assert max(abs(tail(q, k, df, order)-p) for order in (96, 160)) < 1e-10
    assert p >= raw
    r_lines.append(f'p <- ptukey({q:.17g},{k},{df},lower.tail=FALSE)')
    r_lines.append(f'cat("{name} ", format(p,digits=9), "\\n", sep="")')
    print(f"{name} n={len(d)} q={q:.7f} raw={raw:.8g} "
          f"paired-Tukey={p:.8g} printed={printed}")
    return p


def fixed_fit(data, free_top=False):
    """Equal-weight mean response per nonzero dose, floor zero. Hill slope is free."""
    means = data[:, 1:].mean(axis=1)
    keep = np.isfinite(means) & (data[:, 0] > 0)
    logx, y = np.log(data[keep, 0]), means[keep]

    def residual(p):
        return (p[2] if free_top else 100)*expit(p[1]*(p[0]-logx))-y

    fits = [least_squares(residual, [np.log(g), 2.] + ([100] if free_top else []),
                          bounds=([-10, 0]+([0] if free_top else []),
                                  [10, 100]+([200] if free_top else [])),
                          ftol=1e-12, xtol=1e-12, gtol=1e-12)
            for g in (1, 10, 30, 100)]
    best = min(fits, key=lambda r: r.cost)
    assert best.success
    return np.exp(best.x[0])


def viability(book):
    print("1A. Five-day estimates, fixed 0 and 100. Article p. 2.")
    for rng, first, name, expected in [('B4:V8', 16, 'Jurkat chloramphenicol', 25.85),
                                       ('B4:V8', 6, 'HeLa chloramphenicol', 41.71),
                                       ('B12:V16', 16, 'Jurkat doxycycline', 6.93)]:
        x = read_block(book, 'sFig-1A', rng)
        result = fixed_fit(np.column_stack((x[:, 0], x[:, first:first+5])))
        assert round(result, 2) == expected
        print(f"{name} IC50={result:.5f} printed={expected}")
    # 1B has two columns per dose. Plot axes are log10(x) and 0-120% y.
    x = read_block(book, 'sFig-1B', 'R8:T16')
    assert np.isnan(x[4, 1:]).all()
    print(f"1B. HeLa Q/D S12:T12 missing. Printed 16.66. Estimated midpoints "
          f"fixed top={fixed_fit(x):.4f} free top={fixed_fit(x, True):.4f}")
    y = read_block(book, 'sFig-1B', 'C8:H16')
    print(f"Jurkat positive doses, values below 0={np.sum(y<0)}, "
          f"above 120={np.sum(y>120)}, range {y.min():.5f} to {y.max():.5f}")


def translation(book, r_lines):
    print("1C. Normalized to negative control. Compare each exposure with control.")
    for label, rng, printed in [('CD4', 'B5:F8', ['.0428', '.0729', '.2843']),
                                ('CD8', 'I5:M8', ['.0774', '.0891', '.2613'])]:
        x = read_block(book, 'sFig-1C', rng)
        assert np.all(x[:, -1] == 1.)
        print(label, "means high to low", vec(np.nanmean(x[:, 1:4], axis=0)))
        for i, dose in enumerate(['10', '5', '2.5'], start=1):
            n = np.isfinite(x[:, i]).sum()
            # Empirical unequal-N adjustment for three measured donors vs four
            # normalized controls, one of which has no paired measurement.
            adjustment = np.sqrt(8/(n+4))
            p = paired(f'1C-{label}-{dose}', x[:, i]-x[:, -1], 5,
                       printed[i-1], r_lines, adjustment)
            assert round(p, 4) == float(printed[i-1])
    print("1E,F. Stimulated mass means, untreated then treated, and paired "
          "95% t interval for the difference in normalized units.")
    for label, rng in [('24h-CD4', 'F3:G5'), ('24h-CD8', 'F8:G10'),
                       ('7d-CD4', 'E14:F16'), ('7d-CD8', 'E19:F21')]:
        x = read_block(book, 'sFig-1E+F', rng)
        d = x[:, 1]-x[:, 0]
        print(label, vec(x.mean(0)), "CI", vec(stats.t.interval(
            .95, len(d)-1, loc=d.mean(), scale=stats.sem(d))))


def respiration(book, r_lines):
    print("1G. Main Fig-1E D6:O17 columns grouped in fours. "
          "Assume the same donor order within each group.")
    x = read_block(book, 'Fig-1E', 'D6:O17').reshape(12, 3, 4).transpose(0, 2, 1)
    start = x[:3].mean(0)
    # Numeric reconstruction, using worksheet row numbers 6:8, 11, 12 and 17.
    reconstructed = np.array([start-x[11], start-x[5], x[6]-x[11], x[6]-start])
    intervals = ['C3:E6', 'C9:E12', 'C15:E18', 'C21:E24']
    observed = np.array([read_block(book, 'sFig-1G+H', c) for c in intervals])
    bad = abs(observed-reconstructed) >= 1e-9
    assert bad.sum() == 3 and bad[3, 0].all()
    assert np.array_equal(observed[3, 0], observed[2, 3])
    assert np.allclose(observed[2, 1:]-observed[0, 1:], observed[3, 1:],
                       atol=1e-12, rtol=0)
    print("45/48 within 1e-9. C21:E21 equals C18:E18", vec(observed[3, 0]))
    corrected = observed[3].copy()
    corrected[0] = observed[2, 0]-observed[0, 0]
    print("Inferred spare from C15:E15 minus C3:E3", vec(corrected[0]))
    labels = ['basal', 'ATP', 'max', 'spare', 'spare-reconstructed']
    ps = [('.0466', '-'), ('.0099', '.0360'), ('.0032', '.0008'),
          ('.0494', '.0231'), ('-', '-')]
    for name, data, printed in zip(labels, [*observed, corrected], ps):
        print(name, "means control, 5, 10", vec(data.mean(0)))
        for i in [1, 2]:
            paired(f'1G-{name}-{5*i}', data[:, 0]-data[:, i], 3,
                   printed[i-1], r_lines)
    x = read_block(book, 'sFig-1G+H', 'C28:F35')
    print("1H. ECAR means unstimulated, stimulated, 5, 10", vec(x.mean(0)))
    for a, b, pv in [(0, 1, '.0577'), (1, 2, '.3905'), (2, 3, '.0405'),
                     (1, 3, '.3430')]:
        p = paired(f'1H-{a}-{b}', x[:, a]-x[:, b], 4, pv, r_lines)
        assert round(p, 4) == float(pv)


def proliferation(book, r_lines):
    print("2A,B. Order unstimulated, stimulated control, 72h, 24h, 0h.")
    sheet = 'sFig-2A+B'
    aa = [read_block(book, sheet, r) for r in ['B6:F8', 'H6:L8']]
    bb = [read_block(book, sheet, r).reshape(8, 5, 3)
          for r in ['C15:Q22', 'C27:Q34']]
    a = np.array([x.mean(0) for x in aa])
    b = np.array([x[4:].sum(0).mean(1) for x in bb])
    for i, name in enumerate(['CD4', 'CD8']):
        print(name, 'panel A means', vec(a[i]))
        print(name, 'panel B division 4-7 means', vec(b[i]))
        print(name, '72h panel B sums within each column', vec(bb[i][4:, 2].sum(0)))
    print("Mean absolute gaps in percentage points using same and crossed labels",
          vec([abs(a-b).mean(), abs(a-b[::-1]).mean()]))
    print("Max gap for crossed means", vec(abs(a-b[::-1]).max()))
    printed = [['.0425', '.0001', '.0002'], ['-', '.0005', '<.0001']]
    for idx, name in enumerate(['CD4', 'CD8']):
        data = aa[idx]
        for i, time in enumerate(['72h', '24h', '0h'], start=2):
            paired(f'2A-{name}-{time}', data[:, 1]-data[:, i], 5,
                   printed[idx][i-2], r_lines)
        # Sensitivity to using a common error term across conditions.
        n, k = data.shape
        residual = data-data.mean(0)-data.mean(1, keepdims=True)+data.mean()
        df = (n-1)*(k-1)
        mse = (residual**2).sum()/df
        q = abs(data[:, 1].mean()-data[:, 2].mean())/np.sqrt(mse/n)
        print(name, "72h pooled RM Tukey sensitivity", f"{tail(q, k, df):.8g}")
    print("2E. Columns C:J match Fig-1J columns D:E, M:N, R:S and AA:AB.")
    division = read_block(book, 'sFig-2E', 'C5:N12')
    main = np.hstack([read_block(book, 'Fig-1J', r)
                      for r in ['D4:E11', 'M4:N11', 'R4:S11', 'AA4:AB11']])
    assert np.array_equal(division[:, :8], main)
    print("Exact matching entries", main.size)
    print("Division 4+ percentages in source order", vec(division[4:].sum(0)))
    print("Sum over divisions 0-7 by column", vec(division.sum(0)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('xlsx', type=Path)
    parser.add_argument('--r', action='store_true',
                        help='emit R code to check the same q statistics with ptukey')
    args = parser.parse_args()
    r_lines = ['print(R.version.string)']
    # Suppress descriptive output when generating the optional R input.
    import contextlib
    import io
    mode = contextlib.redirect_stdout(io.StringIO()) if args.r else contextlib.nullcontext()
    with mode:
        print('Source SHA256', sha256(args.xlsx.read_bytes()).hexdigest())
        book = openpyxl.load_workbook(args.xlsx, data_only=True, read_only=True)
        try:
            viability(book)
            print("Paired Tukey values checked against independent 96 and 160 "
                  "point quadrature in each dimension. A dash means no label.")
            translation(book, r_lines)
            respiration(book, r_lines)
            proliferation(book, r_lines)
        finally:
            book.close()
    if args.r:
        print('\n'.join(r_lines))


if __name__ == '__main__':
    main()
