"""Recounts the platform agreement in Picornell et al., BMC Genomics 2019;20:452,
from the authors' own Additional file 1, and reads the confidence formula out of
their own Additional file 6.

Both files are open access under CC BY. Download them and pass them in:

  https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-019-5849-0/MediaObjects/12864_2019_5849_MOESM1_ESM.xlsx
  https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-019-5849-0/MediaObjects/12864_2019_5849_MOESM6_ESM.zip

    python recount.py 12864_2019_5849_MOESM1_ESM.xlsx [12864_2019_5849_MOESM6_ESM.zip]

Standard library only. The zip is read as an archive; no code inside it is executed.
The sha256 of each file read is printed so you can confirm it is the one I read.
"""
import hashlib
import re
import sys
import zipfile

CENTROIDS = ("Basal", "Her2", "LumA", "LumB")


def sheets(path):
    """The two worksheets of Table S1, as dictionaries keyed by patient code."""
    z = zipfile.ZipFile(path)
    shared = [re.sub(r"<[^>]+>", "", m) for m in
              re.findall(r"<si>(.*?)</si>", z.read("xl/sharedStrings.xml").decode("utf-8", "replace"), re.S)]
    book = z.read("xl/workbook.xml").decode("utf-8", "replace")
    names = re.findall(r'<sheet name="([^"]+)"[^>]*r:id="(rId\d+)"', book)
    rels = dict(re.findall(r'Id="(rId\d+)"[^>]*Target="([^"]+)"',
                           z.read("xl/_rels/workbook.xml.rels").decode()))
    out = {}
    for name, rid in names:
        xml = z.read("xl/" + rels[rid].lstrip("/")).decode("utf-8", "replace")
        rows = []
        for rm in re.finditer(r"<row[^>]*>(.*?)</row>", xml, re.S):
            cells = {}
            for cm in re.finditer(r"<c r=\"([A-Z]+)\d+\"([^>]*)>(.*?)</c>", rm.group(1), re.S):
                v = re.search(r"<v>(.*?)</v>", cm.group(3), re.S)
                if not v:
                    continue
                val = v.group(1)
                if 't="s"' in cm.group(2):
                    val = shared[int(val)]
                cells[cm.group(1)] = val
            rows.append(cells)
        col = {v: k for k, v in rows[0].items()}
        out[name] = {r[col["patient_code"]]: {f: r.get(col[f]) for f in
                     ("Call", "Confidence") + CENTROIDS} for r in rows[1:] if col["patient_code"] in r}
    return out


def ranked(rec):
    v = sorted(((k, float(rec[k])) for k in CENTROIDS), key=lambda kv: -kv[1])
    return v[0][0], v[1][0], v[0][1] - v[1][1]


path = sys.argv[1]
print("Additional file 1, sha256", hashlib.sha256(open(path, "rb").read()).hexdigest())
tab = sheets(path)
a, b = tab["RNA-Seq"], tab["NanoString nCounter"]
ids = sorted(set(a) & set(b))
print(f"\n1. The two worksheets")
print(f"   RNA-Seq {len(a)} patients, nCounter {len(b)}, matched on patient code {len(ids)}")
print(f"   every code appears once on each side: {len(a) == len(b) == len(ids) == 96}")
print(f"   centroid columns present: {CENTROIDS}")
print("   The fifth PAM50 centroid, Normal-like, is not in the file, although the Methods")
print("   say classification used the nearest of five centroids. No call can be checked")
print("   against all five from what is published.")

agree = [i for i in ids if a[i]["Call"] == b[i]["Call"]]
diff = [i for i in ids if a[i]["Call"] != b[i]["Call"]]
print(f"\n2. Agreement on the top label, counted straight")
print(f"   same call on both platforms : {len(agree)}/96 = {100*len(agree)/96:.2f}%")
print(f"   different call              : {len(diff)}/96 = {100*len(diff)/96:.2f}%")
print(f"   The Results say 7 discordant (7.3%). The abstract says four, and 96%.")

print(f"\n3. The seven, from the file")
print(f"   {'patient':11s} {'RNA-Seq 1st/2nd':22s} {'gap':>7s}  {'nCounter 1st/2nd':22s} {'gap':>7s}  conf")
for i in diff:
    f1, s1, g1 = ranked(a[i])
    f2, s2, g2 = ranked(b[i])
    print(f"   {i:11s} {f1+'/'+s1:22s} {g1:7.4f}  {f2+'/'+s2:22s} {g2:7.4f}  "
          f"{a[i]['Confidence']}/{b[i]['Confidence']}")

close = [i for i in diff if min(ranked(a[i])[2], ranked(b[i])[2]) <= 0.10]
rule = [i for i in diff if (ranked(a[i])[2] <= 0.10 and ranked(a[i])[1] == b[i]["Call"])
        or (ranked(b[i])[2] <= 0.10 and ranked(b[i])[1] == a[i]["Call"])]
print(f"\n4. The rule the Results state, applied to the file")
print(f"   'the second centroid has a value close to the highest one (difference less or")
print(f"   equal to 0.1)' holds for {len(close)} of the 7, not 3.")
print(f"   Of those, the close second is the other platform's call in {len(rule)}: {', '.join(rule)}.")
print(f"   The Results say 3 had a close second and 'one of them concordant with the call")
print(f"   offered by the other technique'. Neither number matches the file: the looser")
print(f"   reading gives {len(close)}, the stricter gives {len(rule)}, and {len(rule)} is what moves.")
print(f"   {len(agree)} + {len(rule)} = {len(agree)+len(rule)} of 96 = {100*(len(agree)+len(rule))/96:.2f}%, which rounds to the published 96%.")

print(f"\n5. What the Confidence column tracks")
both1 = [i for i in diff if a[i]["Confidence"] in ("1", "1.0") and b[i]["Confidence"] in ("1", "1.0")]
print(f"   discordant pairs where BOTH platforms report Confidence 1.00: {len(both1)} ({', '.join(both1)})")
for i in both1:
    print(f"     {i}: gaps {ranked(a[i])[2]:.4f} and {ranked(b[i])[2]:.4f}, different winners, both 1.00")
if len(sys.argv) > 2:
    zp = sys.argv[2]
    print(f"\n   Additional file 6, sha256 {hashlib.sha256(open(zp,'rb').read()).hexdigest()}")
    z = zipfile.ZipFile(zp)
    name = "Code/R_code_rnaseq/subtypePrediction_distributed.R"
    src = z.read(name).decode("utf-8", "replace").split("\n")
    print(f"   {name}, sha256 {hashlib.sha256(z.read(name)).hexdigest()[:32]}")
    for n in range(92, 98):
        print(f"     {n+1:3d} | {src[n].strip()[:120]}")
    print("   Confidence is 1 minus the p-value of the winning centroid's own correlation")
    print("   against zero, rounded to two places. The runner-up is never an input, so the")
    print("   column cannot register how close the second call was.")
else:
    print("   (pass Additional file 6 as a second argument to read the formula)")
