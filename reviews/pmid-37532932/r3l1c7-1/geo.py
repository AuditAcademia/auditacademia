"""Count GEO barcodes, check filtering totals and compare aggregate IFN-list shares per mouse.
Reads local archive members without extracting files. No clustering or population assignments.
"""
from pathlib import Path
import itertools as it
import sys, gzip, tarfile
import numpy as np
import openpyxl
from scipy.io import mmread

root = Path(sys.argv[1])
book = openpyxl.load_workbook(next(root.glob('*MOESM8_*')), read_only=True)
terms = {x[0] for x in book['IFN genes'].values if x[0]}
assert len(terms) == 28


def test(values, n):
    a = np.array(values)
    observed = a[:n].mean() - a[n:].mean()
    all_diffs = []
    for subset in it.combinations(range(len(a)), n):
        idx = list(subset)
        all_diffs.append(a[idx].mean() - np.delete(a, idx).mean())
    count = sum(abs(d) >= abs(observed) - 1e-10 for d in all_diffs)
    print('IFN-list CPM difference, labelled mutant minus WT', round(observed, 2),
          'two-sided absolute permutation tail', count, '/', len(all_diffs))


with tarfile.open(root/'GSE234422_RAW.tar') as arc:
    keys = arc.getnames()
    def load(tag, name):
        member, = [key for key in keys if tag in key and key.endswith(name)]
        return gzip.GzipFile(fileobj=arc.extractfile(member))

    for series, samples, n, limits in [
        ('GSE234419', range(232, 237), 2, (4500, 10000)),
        ('GSE234421', range(268, 276), 4, (8000, 45000))
    ]:
        print(series, 'in GEO order. Columns are captured, QC per sample, QC with shared gene screen, and all-barcode IFN-list counts per million')
        barcodes, passed, shared, signals = [], [], [], []
        pool = []
        for code in samples:
            tag = 'GSM7467'+str(code)
            with load(tag, 'matrix.mtx.gz') as f:
                mat = mmread(f).tocsc()
            with load(tag, 'barcodes.tsv.gz') as f:
                nc = len(f.readlines())
            with load(tag, 'features.tsv.gz') as f:
                genes = [line.decode().split('\t')[1] for line in f]
            assert mat.shape == (len(genes), nc)
            if not pool:
                ref = genes
            assert genes == ref
            pool.append(mat)
            barcodes.append(nc)
        common = sum(m.getnnz(axis=1) for m in pool) >= 3
        mt = np.array([g.startswith('mt-') for g in ref])
        target = np.array([g in terms for g in ref])
        print('Exact list matches', target.sum(), 'of', len(terms), 'genes detected in at least three barcodes pooled', common.sum())
        for code, m in zip(samples, pool):
            def qc(keep):
                umis = np.asarray(m[keep].sum(axis=0)).ravel()
                detected = m[keep].getnnz(axis=0)
                mito = np.asarray(m[keep & mt].sum(axis=0)).ravel()
                return int(np.count_nonzero((detected >= 200) & (detected < limits[0]) &
                                            (umis < limits[1]) & (20*mito < umis)))
            passed.append(qc(m.getnnz(axis=1) >= 3))
            shared.append(qc(common))
            signals.append(float(m[target].sum()) * 1e6 / m.sum())
            print('GSM7467'+str(code), m.shape[1], passed[-1], shared[-1], round(signals[-1], 2))
        print('Totals', sum(barcodes), sum(passed), sum(shared))
        test(signals, n)
        del pool
