"""Stage the two statistical source files without running them. Use the repository
sandbox to run snapshot.R. Start in a scratch copy with figure3.csv from extract.py.
"""
import hashlib,shutil,difflib,urllib.request
from pathlib import Path
sha='b44b6c7d2eaabbf0ce5a47b61341a5b3130e7b92'
url='https://raw.githubusercontent.com/genome/genome/'+sha+'/lib/perl/Genome/Model/Tools/Music/'
hashes={'MutationRelation.pm.R':'c0880e6217d547a599c710d27b8a0aaa5b69b8221193c360be50d0fb5c18af4f',
        'Smg.pm.R':'ef26e46435a4668cb05e52efe4911456c4d8fbdf6489bbf66b581cbfbdc1dfac'}
d=Path('probe')
d.mkdir(exist_ok=True)
assert not set(f.name for f in d.iterdir()).difference(
    ['figure3.csv','snapshot.R']+[p+k for k in hashes for p in ['orig','test']])
diff=''
for k,h in hashes.items():
    f=Path('orig'+k)
    b=f.read_bytes() if f.is_file() else urllib.request.urlopen(url+k,timeout=30).read()
    assert hashlib.sha256(b).hexdigest()==h
    (d/f.name).write_bytes(b)
    s=b.decode()
    if k=='MutationRelation.pm.R':
        # A nonbinary sentinel is rejected by the existing outer retry loop.
        src='            if (length(pooli)>1)'
        t=s.replace(src,'            if (!length(pooli)) return(matrix(2L,1L,1L))\n'+src)
    else:
        # Tiny exhaustive check only. No histogram compression on the 3^7
        # support, with a tolerance for log ties checked against rationals.
        t=s.replace('    bs = as.integer( x / bin );','    return(x) # tiny support only\n    bs = as.integer( x / bin );')
        t=t.replace('hist0>=bx','hist0>=bx-1e-12')
    assert s!=t
    (d/('test'+k)).write_bytes(t.encode())
    diff+=''.join(difflib.unified_diff(s.splitlines(True),t.splitlines(True),'a/'+k,'b/'+k,n=1))
Path('probe.diff').write_bytes(diff.encode())
for k in ('figure3.csv','snapshot.R'):shutil.copyfile(k,d/k)
for k in sorted(d.iterdir()):print(hashlib.sha256(k.read_bytes()).hexdigest(),k.name)
