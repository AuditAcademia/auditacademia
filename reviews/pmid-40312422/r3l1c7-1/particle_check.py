"""Reconcile manually transcribed particle counts. Optional --archives DIR reads
EMDB and RCSB metadata, using only local files at that location.
No packages outside the Python standard library are required.
"""
import argparse
import collections
import gzip
import json
from pathlib import Path


# MOESM1 p. 6 (Fig. S3), p. 14 (Table S1), article p. 11 and MOESM3 pp. 5-6.
processed, excluded, parent, right = 266250, 11757, 254293, 124050
classes = (130443, 87076, 36974)
print("Corrected processed - excluded:", processed - excluded)
print("Three final classes:", sum(classes))
print("Two immediate branches:", classes[0] + right)
print("Their sum minus printed parent:", classes[0] + right - parent)
print("Difference as %% of summed branches: %.4f" % ((sum(classes)-parent)*100/sum(classes)))
print("P-site branch minus final two classes:", right - sum(classes[1:]))
assert processed - excluded == sum(classes) == classes[0] + right

def get(folder, name, url):
    path = folder / name
    if not path.is_file(): raise FileNotFoundError(path)
    return path.read_bytes()

def archives(folder):
    assert folder.is_dir()
    groups = [(19544,19545,19546),(19493,19490,19491),(19526,19539,19542),(19460,)]
    for k, ids in enumerate(groups):
        for key in ids:
            url = f"https://www.ebi.ac.uk/emdb/api/entry/EMD-{key}"
            rec = json.loads(get(folder, f"{key}.json", url))
            final = rec["structure_determination_list"]["structure_determination"][0]["image_processing"][0]["final_reconstruction"]
            n = final["number_images_used"]
            print("EMD-%s  %s images  %.1f A  difference vs %s: %+d" %
                  (key,n,float(final["resolution"]["valueOf_"]),"class total" if k<3 else "reported processed",n-(classes[k] if k<3 else processed)))
    url = "https://data.rcsb.org/rest/v1/core/entry/8RRI"
    record = json.loads(get(folder, "8rri.json", url))
    n = record["em_3d_reconstruction"][0]["num_particles"]
    print("RCSB 8RRI particles:",n,"minus reported processed:",n-processed)
    url = "https://files.rcsb.org/download/8RRI.cif.gz"
    lines = gzip.decompress(get(folder,"8rri.cif.gz",url)).decode().splitlines()
    # Columns checked on this mmCIF. Fail loudly if the archive changes format.
    keys = [s.strip()[11:] for s in lines if s.startswith("_atom_site.")]
    assert [keys[i] for i in (2,5,6)] == ["type_symbol","label_comp_id","label_asym_id"]
    counts, ligands = collections.Counter(), collections.defaultdict(set)
    for line in lines:
        if not line.startswith(("ATOM ", "HETATM ")):
            continue
        fields = line.split()
        assert len(fields)==len(keys)
        counts[fields[2]] += 1
        ligands[fields[5]].add(fields[6])
    print("Atom rows, non-H, hydrogen, water oxygen:",sum(counts.values()),sum(counts.values())-counts["H"],counts["H"],len([l for l in lines if l.startswith("HETATM ") and l.split()[5]=="HOH" and l.split()[2]=="O"]))
    print("Table S1 labels non-H / hydrogen:",323256,147806,"water:",974)
    print("T1C ligand instances:",len(ligands["T1C"]),"Mg:",counts["MG"],"K:",counts["K"])
    assert counts["H"] == record["rcsb_entry_info"]["deposited_hydrogen_atom_count"]
    assert sum(counts.values())-counts["H"] == record["rcsb_entry_info"]["deposited_atom_count"]

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archives", type=Path)
    opts=p.parse_args()
    if opts.archives:
        archives(opts.archives)
