"""Read public GSE29074 SOFT sample metadata and audit separate Scott 2011 counts.
Python 3.10+ with requests and scipy. First execution downloads the GEO SOFT file if absent.
"""
import gzip
import hashlib
from collections import Counter
from pathlib import Path
import re

import requests
from scipy.stats import binomtest, fisher_exact

BASE = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29074/soft/'
LOCAL = Path(__file__).resolve().parent / 'tmp' / 'GSE29074_family.soft.gz'
if not LOCAL.is_file():
    req = requests.get(BASE + LOCAL.name, timeout=90)
    req.raise_for_status()
    gzip.decompress(req.content)  # check format before caching
    LOCAL.parent.mkdir(exist_ok=True)
    LOCAL.write_bytes(req.content)
raw = gzip.decompress(LOCAL.read_bytes())
print(BASE + LOCAL.name, 'uncompressed SHA256', hashlib.sha256(raw).hexdigest())
rows = raw.decode('latin1').splitlines()
meta = [s for s in rows if s.startswith('!Sample_') and not s.startswith('!Sample_contact_')]
print('Sample metadata fields (excluding contact info):')
print(', '.join(sorted({s.split(' = ', 1)[0][8:] for s in meta})))
for key in ['geo_accession', 'title', 'source_name_ch1', 'characteristics_ch1', 'description',
            'data_row_count', 'platform_id']:
    print(key, dict(Counter(s.split(' = ', 1)[1] for s in meta if s.startswith('!Sample_' + key + ' = '))))
print('Hits within sample metadata (manual review required):')
for term in ['wound', 'biops', 'injur', 'histolog', 'metastas', 'BC014', r'\bT[1-6]\b', 'inflamm']:
    print(term, sum(bool(re.search(term, s, re.I)) for s in meta))
print('Clopper-Pearson intervals for counts in separate settings:')
for name, a, n in [('iMet biopsy, S1 table', 6, 8), ('iMet spontaneous, S1 table', 2, 30),
                   ('advanced surveyed, text p8', 3, 4), ('tail vein iMet, Fig S1C', 3, 4),
                   ('tail vein iHRAS, Fig S1C', 0, 4)]:
    print(name, a, n, a / n, binomtest(a, n).proportion_ci(.95, method='exact'))
print('Assuming distinct biopsy and spontaneous groups, no adjustment for time or competing mortality:')
print('Cohort size:', 8+30+5+10+4+6, 'doxycycline yes:', 8+30+5+10, 'no:', 4+6)
print('Crude ratio:', (6/8)/(2/30), 'difference:', 6/8-2/30)
print('Biopsy vs spontaneous, Fisher two-sided:', fisher_exact([[6,2],[2,28]], alternative='two-sided'))
print('Tail vein, Fisher two-sided:', fisher_exact([[3,1],[0,4]], alternative='two-sided'))
print('Six advanced mice, possible positives assuming four examined correctly:', 3, 'through', 3+(6-4))
