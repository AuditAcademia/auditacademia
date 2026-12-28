"""Prepare pinned sources in a new folder. No downloaded code is executed here."""
import hashlib
import re
from pathlib import Path
from urllib.request import urlopen

base = Path(__file__).resolve().parent
work = Path('maven-check')
work.mkdir(exist_ok=False)
for name in ['compare.sh', 'input.txt', 'test.cpp.txt', 'hashes.txt']:
    src = base / name
    (work / name).write_bytes(src.read_bytes().replace(b'\r\n', b'\n'))
seen = set()
for line in (work / 'hashes.txt').read_text().splitlines():
    sha, rel = line.split()
    assert re.fullmatch(r'[0-9a-f]{40}/(SavGolSmoother\.(h|cpp)|savgol\.cpp)', rel)
    rev, name = rel.split('/')
    url = f'https://raw.githubusercontent.com/eugenemel/maven_core/{rev}/libmaven/{name}'
    with urlopen(url, timeout=45) as f:
        data = f.read()
    if hashlib.sha256(data).hexdigest() != sha:
        raise ValueError(f'Unexpected bytes for {rel}')
    dest = work / rev
    dest.mkdir(exist_ok=True)
    (dest / name).write_bytes(data)
    seen.add(rel)
assert len(seen) == 9
print('Verified all nine source files. Inspect them before running the isolated test.')
