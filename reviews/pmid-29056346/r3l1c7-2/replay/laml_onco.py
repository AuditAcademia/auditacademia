"""Check LAML remapping against the Broad Firehose hg19 Oncotated calls.
Run python laml_onco.py ARCHIVES OUTPUT --download after lift_fire.py.
"""
import argparse
import hashlib
from pathlib import Path
import urllib.request
from prepare_fire import BASE,ARCHIVE,readmaf,write

SHA="b8587a2a101a130b71d3cdf173b683e73fa686c29992f4cd33332cfade90c837"
URL=(BASE+ARCHIVE).format(d="2015_11_01",c="LAML",stamp="20151101",kind="Oncotated_Calls")
def extract(folder,out,download):
    local=folder/"LAML_onc_2015_11_01.tar.gz"
    if not local.exists() and download:
        with urllib.request.urlopen(URL,timeout=120) as f:
            data=f.read()
        assert hashlib.sha256(data).hexdigest()==SHA
        local.write_bytes(data)
    assert hashlib.sha256(local.read_bytes()).hexdigest()==SHA
    rows=[row for typ,row in readmaf(local) if typ=="03"]
    clean=[row for row in rows if row[1]!="Unknown"]
    print("Unknown coordinates",len(rows)-len(clean))
    for suffix in ["","_wxs"]:
        base="LAML"+suffix
        lifted={tuple(r.split("\t")) for r in (out/(base+"_hg19.tsv")).read_text().splitlines()[1:]}
        patients={r[0] for r in lifted}
        candidate=[r for r in clean if r[0] in patients]
        compare=set(tuple(map(str,r)) for r in candidate)
        print("same, lifted only, Broad only",len(lifted&compare),len(lifted-compare),len(compare-lifted))
        write(base+"_broad",out,candidate)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archives",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--download",action="store_true")
    args=p.parse_args()
    extract(args.archives,args.out,args.download)
