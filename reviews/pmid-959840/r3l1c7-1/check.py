"""Python 3.10+ standard library. See README.md for the two optional input files."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path
import json
import sys
from zipfile import ZipFile


def require(test, message):
    if not test:
        raise ValueError(message)


def fibroids():
    # Linder and Gartler (1965), p. 68 Table 1, in printed order.
    # case, normal A B AB, fibroid A B AB, min and max fibroid volume (10^3 mm^3)
    table = [
        (3,  0, 0,  7, 2, 3, 0, '0.100', '92.0'),
        (4,  0, 1,  6, 4, 1, 0, '0.004', '269.0'),
        (5,  0, 0, 14, 5, 2, 0, '3.300', '180.0'),
        (6,  0, 0, 18, 3, 1, 0, '0.003', '14.2'),
        (11, 0, 0, 40, 3, 3, 0, '0.036', '150.0'),
    ]
    totals = [sum(col) for col in list(zip(*table))[1:7]]
    n = sum(totals[3:])
    print('Normal / tumor (A, B, AB):', totals[:3], totals[3:])
    print('Tumors per woman:', [sum(row[4:7]) for row in table])
    print('Women with both A-only and B-only tumors:', sum(min(r[4:6]) > 0 for r in table))
    print('Minima in mm^3:', [int(1000 * Decimal(r[7])) for r in table])
    print('Largest in mm^3:', max(int(1000 * Decimal(r[8])) for r in table))
    require(totals == [0, 1, 85, 17, 10, 0], 'Check transcription')
    for q in (F(1, 2), F(96, 100), F(1)):
        print(f'q={float(q):.2f}  P(all {n} show one form)={float(q**n):.10g}')
    print(f'q for 5%={.05**(1/n):.6f}, ideal one vs stipulated pair event ratio={.96**(-n):.5f}')
    # Independent fair labels per cube. Condition on k intersected cubes.
    shapes = {'pair': [(0, 0, 0), (1, 0, 0)],
              'line7': [(i, 0, 0) for i in range(7)],
              'compact7': list(product(range(2), repeat=3))[:-1]}
    print('Side shape placements_by_k uniform_q uniform_all27 touch_q touch_all27')
    for side in (21, 22):
        for name, offsets in shapes.items():
            counts = Counter()
            for start in product(range(side), repeat=3):
                cubes = {tuple((s + d) // side for s, d in zip(start, shift))
                         for shift in offsets}
                counts[len(cubes)] += 1
            vals = []
            for weight in (lambda k: 1, lambda k: k):
                den = sum(weight(k)*v for k, v in counts.items())
                q = sum(F(weight(k)*v, 2**(k-1)) for k, v in counts.items()) / den
                vals.extend([f'{float(q):.6f}', f'{float(q**n):.6f}'])
                if name == 'pair' and weight(2) == 1:
                    require(q == 1-F(1, 2*side), 'Boundary count')
            print(side, name, dict(sorted(counts.items())), *vals)


def logic_checks():
    # Nowell Figure 1, follow arrows only. T3 (48) is a side branch.
    path = [46, 47, 49, 98, 97]
    print('Fig 1 changes', [b-a for a, b in zip(path, path[1:])])
    for a, b, both, neither in [(15, 0, 40, 45), (55, 40, 0, 5)]:
        require(a+b+both+neither == 100, 'Group total')
        print('A only, B only, both, neither -> A, B:', a, b, both, neither, '->', a+both, b+both)
    for w in (1, 8, 9):
        print(f'Illustrative 10% group, relative visibility {w}: {100*w/(w+9):.3f}%')
    print('Equal expected counts:', 1000*.01, 10000*.001)
    print('CGL, two overlap possibilities:', [(x, round(100*x/23, 2)) for x in (21, 22)])


def downstream(counts_path, metadata_path):
    manifest = {m['id']: m for m in json.loads(Path(__file__).with_name('review.json')
                                              .read_text(encoding='utf8'))['materials']}

    def checked(key, b):
        require(sha256(b).hexdigest() == manifest[key]['sha256'], 'Different source: ' + key)
        return b

    def indexed(data):
        records = list(csv.DictReader(StringIO(data.decode('utf-8-sig'))))
        index = {r['Tumor_Sample_Barcode']: r for r in records}
        require(len(records) == len(index) == 123 and '' not in index, 'Duplicates or missing')
        return index

    if counts_path.suffix.lower() == '.zip':
        checked('archive', counts_path.read_bytes())
        with ZipFile(counts_path) as z:
            suffix = '/bulk_analyses/data/clonal_count_estimation/clonal_SNVs_WES_WGS.csv'
            name, = [x for x in z.namelist() if x.endswith(suffix)]
            data = z.read(name)
    else:
        data = counts_path.read_bytes()
    counts = indexed(checked('counts', data))
    meta = indexed(checked('metadata', metadata_path.read_bytes()))
    require(counts.keys() == meta.keys(), 'Sample mismatch')
    polyps = {'WGS': {}, 'WES': {}}
    for assay, caption, archive in [('WGS', '63', '63'), ('WES', '0.63', '1.26')]:
        # Number assayed, archived positives, caption positives
        groups = defaultdict(Counter)
        donors = Counter()
        for key in sorted(counts):
            r, m = counts[key], meta[key]
            stage = m['Stage']
            require(r['patient'] == m['Patient'] and r['stage'] == stage, key)
            available = {'Yes': True, 'No': False}[m['Has_' + assay]]
            require(str(available) == r['has_' + assay], key)
            if not available:
                continue
            x = Decimal(r['final_clonal_' + assay])
            require(x >= 0 and x == int(x), key)
            saved, printed = x <= Decimal(archive), x < Decimal(caption)
            require(str(saved) == r['is_poly_' + assay], key)
            is_polyp = stage in ('Benign', 'Dysplasia')
            if is_polyp:
                polyps[assay][key] = saved
                donors[m['Patient']] += 1
            for group in [stage, 'all'] + (['polyps'] if is_polyp else []):
                groups[group].update(n=1, saved=int(saved), printed=int(printed))
            if saved != printed:
                print(assay, 'different', key, stage, x, saved, '->', printed)
        for group, c in sorted(groups.items()):
            print(f"{assay} {group}: n={c['n']} archived={c['saved']} caption={c['printed']}")
        print(assay, 'polyp counts per donor, sorted:', sorted(donors.values(), reverse=True))
    a, b = polyps.values()
    overlap = a.keys() & b.keys()
    print('Unique polyps:', len(a.keys() | b.keys()), 'in both:', len(overlap))
    print('Archived (WGS, WES):', sorted(Counter((a[k], b[k]) for k in overlap).items()))


if __name__ == '__main__':
    fibroids()
    logic_checks()
    if len(sys.argv) == 3:
        downstream(*map(Path, sys.argv[1:]))
    elif len(sys.argv) != 1:
        raise SystemExit('Usage: python check.py [counts.csv_OR_archive.zip meta.csv]')
