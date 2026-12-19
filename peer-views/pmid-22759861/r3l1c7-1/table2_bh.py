"""Benjamini-Hochberg family-size fit for Dees et al. Table 2, 'without TP53' columns (check 6.17 context).
Written without reading the report's code. Values transcribed from Table 2 (p. 1591) of the supplied PDF.
For a hypothetical number of tested pathways m, BH-adjusted q_i = min_{j>=i} p_j * m / j over the 25 visible ranks.
Usage: python table2_bh.py
"""
rows = [('hsa04000', 4.36e-90, 6.15e-88), ('hsa03000', 3.15e-41, 2.22e-39), ('hsa04740', 2.61e-32, 1.23e-30),
        ('hsa04510', 3.03e-29, 1.07e-27), ('hsa04080', 1.11e-23, 3.13e-22), ('hsa04512', 1.40e-23, 3.29e-22),
        ('hsa04516', 5.78e-23, 1.16e-21), ('hsa04090', 1.85e-19, 3.26e-18), ('hsa01001', 1.76e-16, 2.76e-15),
        ('hsa01002', 2.05e-15, 2.89e-14), ('hsa04812', 1.36e-14, 1.74e-13), ('hsa04121', 1.60e-14, 1.88e-13),
        ('hsa04020', 4.24e-14, 4.60e-13), ('hsa05200', 8.81e-14, 8.87e-13), ('hsa04514', 2.02e-11, 1.90e-10),
        ('hsa04052', 4.58e-11, 4.04e-10), ('hsa03036', 6.16e-11, 5.11e-10), ('hsa04060', 8.46e-11, 6.26e-10),
        ('hsa04810', 8.79e-11, 6.26e-10), ('hsa04031', 8.88e-11, 6.26e-10), ('hsa04515', 1.25e-10, 8.39e-10),
        ('hsa04530', 4.26e-09, 2.73e-08), ('hsa01003', 1.63e-08, 9.99e-08), ('hsa04062', 2.38e-08, 1.40e-07),
        ('hsa04612', 9.47e-08, 5.29e-07)]
assert all(rows[i][1] <= rows[i + 1][1] for i in range(len(rows) - 1))


def bh(m):
    q = [p * m / (i + 1) for i, (_, p, _) in enumerate(rows)]
    for i in range(len(q) - 2, -1, -1):
        q[i] = min(q[i], q[i + 1])
    return q


best = None
for m in range(25, 501):
    err = max(abs(q - f) / f for q, (_, _, f) in zip(bh(m), rows))
    if best is None or err < best[1]:
        best = (m, err)
m = best[0]
print('best family size m = %d, max relative error over 25 rows = %.4f' % best)
for mm in (m - 1, m, m + 1):
    print('  m=%d max rel err %.4f' % (mm, max(abs(q - f) / f for q, (_, _, f) in zip(bh(mm), rows))))
q = bh(m)
print('rows with relative error > 0.5%:', [(r[0], r[2], round(x, 3 - 0) if False else '%.3g' % x) for r, x in zip(rows, q)
                                           if abs(x - r[2]) / r[2] > 0.005])
