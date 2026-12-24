"""Compare public releases by exact keys. No individual rows are exported."""
import csv
import gzip
from collections import Counter
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
from zipfile import ZipFile

import openpyxl

tables = ZipFile(Path(sys.argv[1]) / '41586_2020_1969_MOESM3_ESM.zip')
folder = Path(sys.argv[2])


def sheet(i):
    raw = tables.read(f'supplementary Tables/Supplementary Table {i}.xlsx')
    return list(openpyxl.load_workbook(BytesIO(raw), read_only=True, data_only=True).active.values)


def local(name):
    path = folder / name
    print(name, sha256(path.read_bytes()).hexdigest())
    return path


s1 = sheet(1)[3:]
s7 = sheet(7)[4:]
comp = openpyxl.load_workbook(local('41588_2019_562_MOESM3_ESM.xlsx'),
                              read_only=True, data_only=True)
print('Rodriguez-Martin et al. Tables 1, 2, 3, 5 | from row 6')
desc = [r for r in comp['suppl_table1'].iter_rows(min_row=6, values_only=True) if r[0]]
events = [r for r in comp['suppl_table2'].iter_rows(min_row=6, values_only=True) if r[0]]
freq = Counter(i.strip() for r in events for i in set(r[1].split(',')))
print("multi-ID event rows", sum(',' in r[1] for r in events))
td = [r for r in events if r[6] in ('Orphan', 'Partnered')]
print("S2 transductions, excluding DEL/DUP", len(td), sum(r[10] == 'NA' for r in td))
print("S2 non-rearranged sources", Counter(r[22] for r in td if r[10] == 'NA'))
print("S2 expanded germline-linked transductions with and without rearrangements",
      [sum(len(set(r[1].split(','))) for r in td if r[22] == 'GERMLINE' and
           (not exclude or r[10] == 'NA')) for exclude in (False, True)])
summary = [r for r in comp['suppl_table3'].iter_rows(min_row=6, values_only=True) if r[0]]
totals = {r[0]: int(r[2]) for r in summary}
print("S1 rows, donors, S2 records, expanded assignments, sample IDs", len(desc),
      len({r[0] for r in desc}), len(events), sum(freq.values()), len(freq))
print("S3 rows, distinct samples, total events, positive samples", len(summary), len(totals),
      sum(totals.values()), sum(x > 0 for x in totals.values()))
print("S2 IDs outside S3", len(freq.keys()-totals.keys()),
      "S3 count differs from S2", sum(v != freq[k] for k, v in totals.items()))
print("differences by type, S2 minus S3", Counter((r[1], freq[r[0]]-r[2]) for r in summary if freq[r[0]] != r[2]))
print("S3 category sum discrepancies", sum(r[2] != sum(r[j] for j in [3, 6, 7, 8, 9, 10, 11]) for r in summary))
print("sample IDs in S3 outside companion S1", len(totals.keys()-{i.strip() for r in desc for i in str(r[6]).split(',')}))
main = {r[3]: r[32] for r in s1}
assert len(main) == len(s1)
common = main.keys() & totals.keys()
both = [(int(main[i]), totals[i]) for i in sorted(common) if main[i] not in ('NA', None)]
print("S1 vs companion S3 | matched, sum companion in overlap, numeric pairs",
      len(common), sum(totals[i] for i in common), len(both))
print("paired totals, main higher, equal, lower", sum(x for x, y in both), sum(y for x, y in both),
      sum(x > y for x, y in both), sum(x == y for x, y in both), sum(x < y for x, y in both))
print("expanded event assignments in numeric pairs", sum(freq[i] for i in common if main[i] not in ('NA', None)))
print("paired positive", sum(x > 0 for x, y in both), sum(y > 0 for x, y in both))
prostate = {r[0] for r in summary if r[1] == "Prost-AdenoCA"}
other = [i for i in common-prostate if main[i] not in ('NA', None)]
print("excl. prostate n, S1, S3", len(other), sum(int(main[i]) for i in other), sum(totals[i] for i in other))
print("S3 nb_TD", sum(int(r[5]) for r in summary))
s5 = list(comp['suppl_table5'].iter_rows(min_row=5, values_only=True))
cols = [i for i, v in enumerate(s5[0]) if v in totals]
sources = {r[0]: sum(int(r[i] or 0) for i in cols) for r in s5[1:] if r[0]}
print("S5 columns, rows, keys, sum", len(cols), len(s5)-1, len(sources), sum(sources.values()))
contrib = {r[3]: round(float(r[4])*35.41) for r in s7}
shared = sources.keys() & contrib.keys()
print("cytoband labels in common, counts equal", len(shared), sum(sources[k] == contrib[k] for k in shared))
print("S5 only", len(sources.keys()-shared), sum(sources[k] for k in sources.keys()-shared),
      "S7 only", len(contrib.keys()-shared), sum(contrib[k] for k in contrib.keys()-shared))
print("hot elements matching by name and count",
      sum(sources.get(r[3]) == contrib[r[3]] for r in s7 if r[12] != 'no-hot'))

print("Open driver catalogue only | no-hit does not imply no biological event")
file = local("TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz")
with gzip.open(file, 'rt', encoding='utf-8') as f:
    drivers = list(csv.DictReader(f, delimiter='\t'))
icgc = {r[0]: r[10] for r in s1 if not r[6].endswith('-US')}
hits = {r['sample_id'] for r in drivers}
print("non-US S1 aliquots, positive IDs, IDs outside frame, rows", len(icgc), len(hits),
      len(hits-icgc.keys()), len(drivers))
for name in ['coding', 'noncoding', 'CNA', 'SV', 'germline']:
    sub = [r for r in drivers if name in (r['category'], r['top_category'])]
    k = len({r['sample_id'] for r in sub})
    print(name, "rows, distinct positive, per positive, per candidate", len(sub), k,
          round(len(sub)/k, 5), round(len(sub)/len(icgc), 5))
print("biallelic tag other than no", sum(r['biallelic'] != 'no' for r in drivers))
for name in ['CNS-Medullo', 'Panc-Endocrine', 'Myeloid-MPN', 'Lymph-CLL']:
    print(name, "non-US, all, no catalogue row", list(icgc.values()).count(name),
          sum(r[10] == name for r in s1), sum(v == name and k not in hits for k, v in icgc.items()))

with local("TiN_donor.TiNsorted.tsv").open(encoding='utf-8') as f:
    qc = {r['tumor_wgs_aliquot_id']: r['TiN_donor'] for r in csv.DictReader(f, delimiter='\t')}
joined = [r for r in s1 if qc.get(r[0])]
high = [r for r in joined if float(qc[r[0]]) > .05]
print("all S1 with TiN, above .05, bone above .05", len(joined), len(high),
      sum(r[10].startswith('Bone-') for r in high))
