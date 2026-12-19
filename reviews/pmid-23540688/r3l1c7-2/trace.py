"""Verify the citation sample. Python 3.10+, standard library, no network.
Pass a directory containing the public article files listed in citations.csv.
With no directory, verify only the saved counts and search membership.
"""
import csv
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
PHRASE = re.compile(r"\bchronic\s+myelogenous\s+leukemia\s*\(\s*CLL\s*\)", re.I)


class Article(HTMLParser):
    """Read the main PMC article section, excluding navigation."""
    def __init__(self):
        super().__init__()
        self.depth = 0
        self.parts = []

    def handle_starttag(self, tag, attrs):
        if tag == 'section':
            if self.depth or 'main-article-body' in dict(attrs).get('class', '').split():
                self.depth += 1

    def handle_endtag(self, tag):
        if tag == 'section' and self.depth:
            self.depth -= 1

    def handle_data(self, data):
        if self.depth:
            self.parts.append(data)


def clean(element):
    return ' '.join(''.join(element.itertext()).split())


def verify_kong(root):
    refs = {r.get('id'): clean(r) for r in root.findall('.//ref')}
    assert '23540688' in refs['R1'] and '22158541' in refs['R8']
    assert 'chronic lymphocytic leukemia' in refs['R8'].lower()
    intro = root.find('.//sec[@id="S1"]/p')
    assert PHRASE.search(clean(intro)) and intro.find('.//xref[@rid="R1"]') is not None
    assert any('CLL' in clean(p) and p.find('.//xref[@rid="R8"]') is not None
               for p in root.findall('.//sec[@id="S7"]/p'))


def check_file(folder, row):
    raw = (folder / row['file']).read_bytes()
    if hashlib.sha256(raw).hexdigest() != row['sha256']:
        print('Source bytes changed. Inspect the version for', row['file'])
    assert b'23540688' in raw or b'10.1016/j.cell.2013.03.002' in raw
    if row['file'].endswith('.xml'):
        doc = ET.fromstring(raw)
        text = clean(doc.find('.//body'))
        if row['pmcid'] == 'PMC4101881':
            verify_kong(doc)
    else:
        article = Article()
        article.feed(raw.decode('utf-8'))
        article.close()
        text = ' '.join(''.join(article.parts).split())
    assert len(text) > 1000, row['file']
    assert len(PHRASE.findall(text)) == int(row['phrase_hits']), row['file']


def main():
    rows = list(csv.DictReader((HERE/'citations.csv').read_text(encoding='utf8').splitlines()))
    searches = json.loads((HERE/'searches.json').read_text(encoding='utf8'))
    assert len(rows) == len({r['pmcid'] for r in rows}) == 25
    for name, q in searches.items():
        actual = {r['pmcid'] for r in rows if name in r['searches'].split('|')}
        assert sorted(actual) == q['pmcids']
    hits = [r['pmcid'] for r in rows if int(r['phrase_hits'])]
    assert hits == ['PMC4101881']
    print(len(searches), 'searches,', len(rows), 'unique articles. Saved matches:', hits)
    if len(sys.argv) == 2:
        for row in rows:
            check_file(Path(sys.argv[1]), row)
        print('Checked all article bodies and the two citation contexts in Kong et al.')
    else:
        print('Index only. Pass the directory of article files to repeat the text check.')


if __name__ == '__main__':
    main()
