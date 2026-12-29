"""Check public aggregate RNA evidence for ZDB564. Standard library, offline."""
from collections import Counter
import csv
from math import prod
from pathlib import Path

base = Path(__file__).resolve().parents[2] / 'src/static'


def load(name):
    with (base / f'blount-2012-zdb564-{name}.csv').open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


archive = {v['sample'] + '_r' + v['replicate']: v for v in load('rna')}
pairs = load('pairs')
regions = {v['library']: v for v in load('region')}
z = ['ZDB564_r' + str(i) for i in (1, 2, 3)]
c = ['CZB154_r' + str(i) for i in (1, 2, 3)]
assert set(z + c) == set(regions) and len(archive) == 15
assert len(pairs) == len({(v['run'], v['spot']) for v in pairs}) == 56
for v in pairs:
    r = archive[v['library']]
    assert r['run'] == v['run'] and 1 <= int(v['spot']) <= int(r['pairs'])
    assert v['assigned_group_matches'] == '1'
    assert v['comparison'] in {'J', '43', '359', 'D'}
    assert (v['comparison'] == 'J') == (v['state'] == 'shared')
    assert (v['ends'] == '2') == bool(v['other_window_min_q'])


def marker_counts(lib, q=0):
    return Counter(v['state'] for v in pairs if v['library'] == lib
                   and v['comparison'] != 'J' and int(v['best_window_min_q']) >= q)


def junction(lib, q=0):
    return [v for v in pairs if v['library'] == lib and v['comparison'] == 'J'
            and int(v['best_window_min_q']) >= q]


for k in z + c:
    obs = junction(k)
    r = archive[k]
    assert sorted(int(v['spot']) for v in obs) == list(map(int, r['spots_24'].split()))
    for field, name in [('ends', 'ends_24'), ('span50', 'pairs_50'), ('full_end', 'pairs_full')]:
        assert sum(int(v[field]) for v in obs) == int(r[name])
    print(k, 'junction pairs', len(obs), 'both ends', sum(v['ends'] == '2' for v in obs),
          'Q20', len(junction(k, 20)), 'markers', dict(marker_counts(k)))

assert [len(junction(k, 20)) for k in z] == [1, 4, 2]
assert sum(len(junction(k, 30)) for k in z) == 4
assert [marker_counts(k) for k in z + c] == [
    {}, {'CZB154-like': 2}, {'ZDB564-like': 5}, {}, {'ZDB564-like': 7}, {'CZB154-like': 4}]
for k in [z[1], c[1]]:
    assert marker_counts(k, 20) == marker_counts(k)
    assert {v['comparison'] for v in pairs if v['library'] == k} == {'J', 'D', '359'}
assert [sum(marker_counts(k, 30).values()) for k in z + c] == [0, 1, 3, 0, 5, 3]
for k in z + c:
    vals = marker_counts(k)
    assert len(vals) <= 1

# The two controls are equal-length intervals immediately outside the published larger interval.
patterns = {}
for k in z + c:
    r = regions[k]
    assert r['run'] == archive[k]['run'] and int(r['all_ends']) == 2 * int(archive[k]['pairs'])
    x, y = int(r['region_left']), int(r['region_right'])
    a, b = int(r['outer_left']), int(r['outer_right'])
    patterns[k] = ((x + y) / (a + b), (x + y) * 1e6 / int(r['all_ends']), x / a, y / b)
    print(k, 'relative totals and separate sides', [round(t, 4) for t in patterns[k]])

swapped_z = [z[0], c[1], z[2]]
swapped_c = [c[0], z[1], c[2]]
for j in range(4):
    assert max(patterns[k][j] for k in swapped_z) < min(patterns[k][j] for k in swapped_c)


def total(libs):
    return sum(len(junction(k)) for k in libs), sum(int(archive[k]['pairs']) for k in libs)


for scenario, zz, cc, expect in [
        ('as labeled', z, c, (9, 29)),
        ('exchange second labels', swapped_z, swapped_c, (7, 31)),
        ('omit second libraries', z[::2], c[::2], (3, 25))]:
    a, m = total(zz)
    b, n = total(cc)
    assert (a, b) == expect
    print(scenario, a, m, b, n, 'rates per million', a * 1e6 / m, b * 1e6 / n,
          'ratio', (a / m) / (b / n))
assert total(z)[0] / (total(c)[0] + total(z)[0]) == 9 / 38

# Illustrative diffuse misassignment model, conditional on the observed number per replicate.
# This excludes preferential transfers between particular libraries by construction.
for keep in [z, z[::2]]:
    terms = []
    for k in keep:
        selected = [v for t, v in archive.items() if t not in c and t[-1] == k[-1]]
        assert len(selected) == 4 and sum(int(v['pairs_24']) for v in selected) == len(junction(k))
        share = int(archive[k]['pairs']) / sum(int(v['pairs']) for v in selected)
        terms.append(share ** len(junction(k)))
    print('Uniform within replicate, given counts', keep, prod(terms))
