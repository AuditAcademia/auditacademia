"""Check the supplied, aggregate Blount read audit. Standard library only.

This verifies the comparisons on the site. It does not read raw sequences.
"""
from collections import Counter
import csv
from pathlib import Path
from statistics import mean

table = Path(__file__).resolve().parents[2] / 'src/static/blount-2012-reads.csv'
with table.open(encoding='utf-8', newline='') as f:
    rows = list(csv.DictReader(f))

assert len(set(r['run'] for r in rows)) == len(rows) == 37
assert sum(int(r['reads']) for r in rows) == 490599933
assert sum(int(r['bases']) for r in rows) == 17274712062
assert sum(int(r['sra_bytes']) for r in rows) == 10918837246
assert Counter(r['group'] for r in rows) == {
    'replay': 6, 'Table 9': 9, 'other Table 1': 20, 'second library': 2
}
samples = {r['sample']:r for r in rows if r['group'] in ('Table 9','other Table 1')}
assert len(samples) == 29
assert all(r['layout']=='SINGLE' for r in samples.values())
assert sum(int(r['reads']) for r in samples.values()) == 364272106
assert {r['sample'] for r in rows if r['layout']=='PAIRED'} == {'ZDB30','ZDB172'}
assert not any(int(r['exact_8']) for r in rows if r['group']=='replay')

for r in rows:
    assert int(r['exact_8']) == int(r['orientation_A_8']) + int(r['orientation_B_8'])
    assert 0 <= int(r['exact_12']) <= int(r['exact_8'])
    assert int(r['distinct_offsets_8']) <= int(r['exact_8'])
    base = mean(float(r[k]) for k in ('left_outer','left_inner','right_inner','right_outer'))
    assert abs(float(r['focal'])/base - float(r['local_ratio'])) < 0.00001
    if r['remote_mean']:
        assert int(r['remote_count']) == 954
        assert abs(float(r['focal'])/float(r['remote_mean']) - float(r['remote_ratio'])) < 0.00001

def compare(data):
    a = [r for r in data if r['group']=='Table 9']
    b = [r for r in data if r['group']=='other Table 1']
    print('Historical isolates in Table 9 and other Table 1 isolates',len(a),len(b))
    for key in ('exact_8','exact_12','local_ratio','remote_ratio'):
        x, y = ([float(r[key]) for r in group] for group in (a,b))
        print(key, (min(x),max(x)),(min(y),max(y)))
        assert min(x) > max(y)

compare(samples.values())
compare([r for k,r in samples.items() if k not in ('CZB152','ZDB172','ZDB83','ZDB87')])
other = [r for r in samples.values() if r['group']=='other Table 1']
assert {r['sample']:int(r['exact_8']) for r in other if int(r['exact_8'])} == {
    'ZDB16':2, 'ZDB357':2, 'ZDB87':2
}
for r in samples.values():
    if r['group']!='Table 9':
        continue
    x, y, z = (int(r[k]) for k in ('gd_nonoverlap','table9_junction','gd_total'))
    print(r['sample'], x,y,z)
    assert (x < y < z) if r['sample'] != 'ZDB172' else (y < x < z)
print('Aggregate checks passed.')
