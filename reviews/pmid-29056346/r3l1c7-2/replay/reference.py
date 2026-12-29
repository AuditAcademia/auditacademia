"""Build score.R inputs from the preprint table and Cell paper."""
from pathlib import Path
import re, sys, hashlib, unicodedata
import fitz
import pandas as pd
book, article = map(Path,sys.argv[1:])
assert hashlib.sha256(book.read_bytes()).hexdigest()=="dd3d00f08e13457a1af54ee6cee06c7cc24307bafadcf0b46d54e0891de91dae"
w = pd.read_excel(book).set_index("gene")
v = w.iloc[:,2:-1].astype(float)
assert v.shape==(221,30) and v.columns[-1]=="PANCANCER"
v.assign(Combined=w.Combined).to_csv("table.tsv",sep="\t",lineterminator="\n")
with fitz.open(article) as doc:
    p = ' '.join(unicodedata.normalize('NFKC',doc[19].get_text()).split())
    raw = p.split('The 49 genes heavily-affected by artifacts are: ')[1].split('. Negative selection analyses')[0]
    excluded = set(re.split(', | and ', raw))
    assert len(excluded) == 49
Path("excluded.txt").write_text("\n".join(sorted(excluded))+"\n",encoding="ascii",newline="\n")
