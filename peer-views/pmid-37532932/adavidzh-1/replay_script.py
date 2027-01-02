"""Run all source checks from local files, with no network access."""
from pathlib import Path
import hashlib
import json
import sys
import runpy
import openpyxl
import fitz

root = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent
article = root / "article.pdf"
manifest = json.loads((here/"review.json").read_text(encoding="utf-8"))
by_id = {m["id"]: m for m in manifest["materials"]}


def check(path, source):
    with path.open('rb') as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1048576), b''):
            digest.update(block)
        assert digest.hexdigest() == by_id[source]['sha256'], path.name


check(article, 'pdf')
for i in range(1, 22):
    filename, = root.glob(f"*6373_MOESM{i}_ESM.*")
    check(filename, f"supp-{i}")
    if i <= 2:
        with fitz.open(filename) as pdf:
            print('MOESM', i, len(pdf), 'pages')
        continue
    wb = openpyxl.load_workbook(filename, read_only=True, data_only=True)
    n, rows = 0, 0
    for tab in wb:
        tab.reset_dimensions()
        for row in tab.values:
            values = [x for x in row if x is not None]
            rows += bool(values)
            n += len(values)
    print('MOESM', i, len(wb.sheetnames), 'sheets', rows, 'nonempty rows', n, 'nonempty cells')
    wb.close()
with fitz.open(article) as pdf:
    methods = ' '.join(pdf[12].get_text().split())
    summary = ' '.join(pdf[25].get_text().split())
    assert 'no randomization was performed' in methods
    assert 'mice were randomly assigned' in summary
    assert '11 out of total 18' in summary
    print('Randomization conflict on PDF pages 13, 26. Donors excluded', 7, 'of', 18, round(700/18, 2), '%')
for name, args in [
    ('duplicates', [root]), ('maze', [root]), ('early', [root]), ('bars', [article]),
    ('late_panels', [root, article]), ('trajectory', [root]), ('omissions', [root]),
    ('rounding', [root]), ('check_tables', [root]), ('geo', [root])
]:
    if name == 'geo':
        check(root/'GSE234422_RAW.tar', 'counts')
    print('\n====', name, '====')
    sys.argv = [name+'.py', *map(str, args)]
    runpy.run_path(str(here/(name+'.py')), run_name='__main__')
