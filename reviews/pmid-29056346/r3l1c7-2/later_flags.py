"""Count 2017 artifact flags in eLife 74010 Supplementary file 8.
python later_flags.py elife-74010-supp8.zip
https://pmc-oa-opendata.s3.amazonaws.com/PMC9159755.1/elife-74010-supp8.zip
"""
import collections
import hashlib
import io
import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

f=Path(sys.argv[1])
assert hashlib.sha256(f.read_bytes()).hexdigest()=="e6877dcd1c8b88efafaa3f309ea12efed2a58761e2b478f68a603bc011a8099a"
total=collections.Counter()
flags=collections.defaultdict(collections.Counter)
with zipfile.ZipFile(f) as docs:
    for name in docs.namelist():
        with zipfile.ZipFile(io.BytesIO(docs.read(name))) as w:
            strings=[''.join(k.itertext()) for k in ET.fromstring(w.read('xl/sharedStrings.xml'))]
            sheet=w.read('xl/worksheets/sheet1.xml')
            def get(col):
                return {int(i):strings[int(v)] for i,v in re.findall(b'<c r="'+col+rb'(\d+)"[^>]* t="s"><v>(\d+)</v></c>',sheet)}
            genes, marks = get(b"A"),get(b"O")
            assert genes.pop(1)=="Gene" and marks.pop(1)=="Artifact_by_Martincorena2017"
            num={int(i):int(v) for i,v in re.findall(rb'<c r="A(\d+)" s="\d+"><v>(\d+)</v></c>',sheet)}
            if num:
                print("Non-string gene cells",len(num),collections.Counter(num.values()))
            assert len(genes)+len(num)==len(re.findall(rb'<c r="A\d+"[^>]*><v>',sheet))-1
            assert len(marks)==len(re.findall(rb'<c r="O\d+"[^>]*><v>',sheet))-1
            assert min(genes)==2 and max(genes)==1+len(genes)+len(num)
            total.update(genes.values())
            for row,v in marks.items():
                flags[genes[row]][v]+=1
            print(name.split('.')[0], len(genes), [(k,sum(v==k for v in genes.values()),sum(genes[j]==k for j in marks)) for k in ("KRT5","GNAQ","CDC27")])
print("Total rows with text labels",sum(total.values()),"distinct marked genes",len(flags))
print("Distinct marks",sorted(set(v for marks in flags.values() for v in marks)))
for k in ("KRT5","GNAQ","CDC27"):
    print(k, total[k], dict(flags[k]))
print("Marked genes", *sorted(flags))
