"""Check the stated exclusions against Table S2 and Table S3.
python exclusions.py PMC5720395.1.pdf mmc1.pdf [dndscv-2017/data]
Tested with PyMuPDF 1.25.1. Optional reference check uses rdata 0.11.2.
Use data from https://github.com/im3sanger/dndscv/tree/de674159d6422c672794b2304d06564806ae1549/data
"""
import gzip
import hashlib
import re
import sys
import unicodedata
from pathlib import Path
import fitz

article, supplement = map(Path, sys.argv[1:3])
for path in (article, supplement):
    print(path.name, hashlib.sha256(path.read_bytes()).hexdigest())
with fitz.open(article) as doc:
    p = ' '.join(unicodedata.normalize('NFKC', doc[19].get_text()).split())
    assert 'excluded from any significant hits in the positive selection screen' in p
    raw = p.split('The 49 genes heavily-affected by artifacts are: ')[1].split('. Negative selection analyses')[0]
    excluded = set(re.split(', | and ', raw))
    assert len(excluded) == 49
    # Figure 2A is vector graphics. For visual verification use this clip on p. 1032.
    # doc[4].get_pixmap(matrix=fitz.Matrix(9,9),clip=fitz.Rect(330,100,366,267)).save("head-neck.png")
with fitz.open(supplement) as doc:
    header = doc[2].get_text().split('gene\nCGCv73\nCancer5000-S\n')[1].split('Combined')[0].split()
    assert len(header) == 30 and header[-1] == 'PANCANCER'
    s2 = {}
    for page in list(doc)[2:5]:
        words = page.get_text("words")
        for x, y, _, _, v, *_ in words:
            if 81 < x < 100 and v in ("TRUE", "FALSE"):
                r = [a[4] for a in sorted(words) if abs(a[1]-y) < 1.6]
                assert len(r) == 34 and r[0] not in s2
                s2[r[0]] = dict(zip(["CGCv73", "Cancer5000-S", *header, "Combined"], r[1:]))
    s3 = set(doc[5].get_text().splitlines()[1:])
assert len(s2) == 221 and len(s3) == 369
selected = {g for g in s2 if float(s2[g]['Combined']) < .05}
v73 = {g for g in s2 if s2[g]['CGCv73'] == 'TRUE'}
print("S2 intersections with excluded genes", sorted(s2.keys() & excluded))
print("S3 intersections with excluded genes", sorted(s3 & excluded))
for g in sorted(excluded & selected):
    print(g, {k:v for k,v in s2[g].items() if k not in header or float(v)<.05 or k=="PANCANCER"})
print("Printed calls, after applying 49-name exclusion AFTER adjustment", len(selected), len(selected-excluded))
print("CGCv73 counts", len(selected & v73), len((selected-excluded) & v73))
# This is a post-adjustment filter on printed rows only. There is no regression refit here.
if len(sys.argv) > 3:
    import rdata
    d = Path(sys.argv[3])
    bg = rdata.read_rda(d/"cancergenes_cgc81.rda")["known_cancergenes"]
    cov = rdata.read_rda(d/"covariates_hg19.rda")["covs"]
    with gzip.open(d/"refcds_hg19.rda", "rb") as f:
        block = f.read(64)
    # The first serialized object is the XDR list RefCDS. Read its big-endian length.
    sig = b'RefCDS\x00\x00\x02\x13'
    assert block.startswith(b'RDX2\nX\n') and sig in block
    n = int.from_bytes(block.split(sig)[1][:4], "big")
    assert n == len(cov) == len(set(cov.index)) == 20090
    assert s2.keys() | s3 | excluded | set(bg) <= set(cov.index)
    print("Reference length, covariate dimensions, CGCv81 distinct genes", n, cov.shape, len(set(bg)))
    print("v73 flag vs stock v81 among S2", len(v73), len(s2.keys() & set(bg)))
    print("v73 flag vs stock v81 among 179", len(v73 & selected), len(selected & set(bg)))
    print("v81 only within S2", sorted((s2.keys() & set(bg)) - v73))
    print("v73 only within S2", sorted(v73 - set(bg)))
