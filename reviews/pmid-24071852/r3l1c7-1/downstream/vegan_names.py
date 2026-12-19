"""Compare published identifiers with 2013 CRAN interfaces, without importing or unpacking R code."""
import argparse
import csv
from hashlib import sha256
import re
import tarfile
from pathlib import Path

def examine(file):
    with tarfile.open(file,mode='r:gz') as archive:
        source={m.name:archive.extractfile(m).read() for m in archive
                if m.isfile() and (m.name.startswith('vegan/R/') or m.name=='vegan/NAMESPACE')}
        license_line=next(line for line in archive.extractfile('vegan/DESCRIPTION')
                          if line.startswith(b'License:')).decode().strip()
    content=b'\n'.join(source.values())
    implementation=source['vegan/R/permatswap.R'].decode()
    lines=implementation.splitlines()
    choices=[i for i,line in enumerate(lines,1) if 'method <- match.arg' in line]
    assert len(choices)==2 and all('"quasiswap"' in lines[i-1] for i in choices)
    assert re.search(r'.permatswap. <-\s*function\(m, method="quasiswap"',implementation)
    assert b'permmatswap' not in content and b'quasifit' not in content
    return [file.name,sha256(file.read_bytes()).hexdigest(),license_line[9:],len(source),
            content.count(b'permmatswap'),content.count(b'quasifit'),'permatswap','quasiswap',*choices]

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('dir',type=Path)
    parser.add_argument('csv',type=Path)
    args=parser.parse_args()
    with args.csv.open('w',encoding='utf-8',newline='') as out:
        wr=csv.writer(out,lineterminator='\n')
        wr.writerow(['archive','sha256','license','files','permmatswap_hits','quasifit_hits',
                     'function','default_method','count_match_line','presence_absence_match_line'])
        for k in range(6,11):
            wr.writerow(examine(args.dir/f'vegan_2.0-{k}.tar.gz'))
